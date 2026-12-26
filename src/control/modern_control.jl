# Modern Control & Advanced Guidance (M7)
# - LQR & LQG (wrapping ControlSystemsBase.lqr / kalman)
# - Nonlinear Dynamic Inversion (NDI) for 3-axis angular rate control
# - Boundary-Layer Sliding Mode Control (SMC)
# - Singularity-Free SO(3) Geometric Attitude Control
# - Augmented Proportional Navigation (APN) & Zero-Effort-Miss (ZEM) Optimal Guidance

# ---------------------------------------------------------------------------
# 1. LQR & LQG Optimal Control
# ---------------------------------------------------------------------------

"""
    lqr_gain(A::AbstractMatrix, B::AbstractMatrix, Q::AbstractMatrix, R::AbstractMatrix) -> Matrix
    lqr_gain(sys::StateSpace, Q::AbstractMatrix, R::AbstractMatrix) -> Matrix

Compute continuous-time infinite-horizon LQR state-feedback gain `K` minimizing
``\\int_0^\\infty (x^T Q x + u^T R u)\\,dt`` for ``u = -K x``.
"""
function lqr_gain(A::AbstractMatrix, B::AbstractMatrix, Q::AbstractMatrix, R::AbstractMatrix)
    return ControlSystemsBase.lqr(ControlSystemsBase.Continuous, A, B, Q, R)
end

function lqr_gain(sys::ControlSystemsBase.AbstractStateSpace, Q::AbstractMatrix, R::AbstractMatrix)
    return ControlSystemsBase.lqr(sys, Q, R)
end

"""
    LQGController{T<:Real}

Continuous-time LQG regulator/tracker combining LQR feedback gain `K` and steady-state
Kalman observer gain `L` for plant `(A, B, C)`.
"""
struct LQGController{T<:Real}
    A::Matrix{T}
    B::Matrix{T}
    C::Matrix{T}
    K::Matrix{T}
    L::Matrix{T}
end

"""
    lqg_controller(A, B, C, Q, R, W, V) -> LQGController

Synthesize a steady-state LQG controller:
- LQR state-feedback gain `K = lqr(A, B, Q, R)`
- Kalman observer gain `L = kalman(A, C, W, V)` where `W` is process noise covariance
  and `V` is measurement noise covariance.
"""
function lqg_controller(
    A::AbstractMatrix,
    B::AbstractMatrix,
    C::AbstractMatrix,
    Q::AbstractMatrix,
    R::AbstractMatrix,
    W::AbstractMatrix,
    V::AbstractMatrix,
)
    T = float(promote_type(eltype(A), eltype(B), eltype(C), eltype(Q), eltype(R), eltype(W), eltype(V)))
    Af, Bf, Cf = Matrix{T}(A), Matrix{T}(B), Matrix{T}(C)
    K = Matrix{T}(ControlSystemsBase.lqr(ControlSystemsBase.Continuous, Af, Bf, Matrix{T}(Q), Matrix{T}(R)))
    L = Matrix{T}(ControlSystemsBase.kalman(ControlSystemsBase.Continuous, Af, Cf, Matrix{T}(W), Matrix{T}(V)))
    return LQGController{T}(Af, Bf, Cf, K, L)
end

"""
    lqg_observer_rhs(ctrl::LQGController, x_hat, u, y) -> Vector

Evaluate continuous-time Kalman observer derivative ``\\dot{\\hat{x}} = A\\hat{x} + Bu + L(y - C\\hat{x})``.
"""
function lqg_observer_rhs(ctrl::LQGController, x_hat::AbstractVector, u::AbstractVector, y::AbstractVector)
    return ctrl.A * x_hat + ctrl.B * u + ctrl.L * (y - ctrl.C * x_hat)
end

"""
    step_lqg(ctrl::LQGController, x_hat, y, dt; x_ref=nothing, u_ref=nothing) -> (u, x_hat_next)

Execute one discrete RK4 observer update and LQR feedback step `u = u_ref - K * (x_hat - x_ref)`
(with `x_ref = 0` and `u_ref = 0` when omitted).
"""
function step_lqg(
    ctrl::LQGController{T},
    x_hat::AbstractVector,
    y::AbstractVector,
    dt::Real;
    x_ref::Union{Nothing,AbstractVector}=nothing,
    u_ref::Union{Nothing,AbstractVector}=nothing,
) where {T}
    nx = size(ctrl.A, 1)
    nu = size(ctrl.B, 2)
    ny = size(ctrl.C, 1)
    length(x_hat) == nx || throw(DimensionMismatch("x_hat length $(length(x_hat)) != $nx"))
    length(y) == ny || throw(DimensionMismatch("y length $(length(y)) != $ny"))
    x_ref === nothing || length(x_ref) == nx || throw(DimensionMismatch("x_ref length $(length(x_ref)) != $nx"))
    u_ref === nothing || length(u_ref) == nu || throw(DimensionMismatch("u_ref length $(length(u_ref)) != $nu"))
    dt >= 0 || throw(ArgumentError("dt must be non-negative, got $dt"))

    FT = float(promote_type(
        T, eltype(x_hat), eltype(y), typeof(dt),
        x_ref === nothing ? Bool : eltype(x_ref),
        u_ref === nothing ? Bool : eltype(u_ref),
    ))
    xh = Vector{FT}(x_hat)
    yv = Vector{FT}(y)
    err = x_ref === nothing ? xh : (xh .- Vector{FT}(x_ref))
    u = u_ref === nothing ? -(ctrl.K * err) : (Vector{FT}(u_ref) .- (ctrl.K * err))
    h = FT(dt)
    k1 = lqg_observer_rhs(ctrl, xh, u, yv)
    k2 = lqg_observer_rhs(ctrl, xh .+ (h / 2) .* k1, u, yv)
    k3 = lqg_observer_rhs(ctrl, xh .+ (h / 2) .* k2, u, yv)
    k4 = lqg_observer_rhs(ctrl, xh .+ h .* k3, u, yv)
    x_hat_next = xh .+ (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    return (u=u, x_hat=x_hat_next)
end

# ---------------------------------------------------------------------------
# 2. Nonlinear Dynamic Inversion (NDI) — 3-Axis Angular Rate Control
# ---------------------------------------------------------------------------

"""
    NDIController{T<:Real}

3-axis angular-rate Nonlinear Dynamic Inversion (NDI) controller:
- `k_omega`: diagonal bandwidth gains `[kp, kq, kr]` [rad/s]
- `u_min`, `u_max`: control surface deflection limits `[δa, δe, δr]` [rad]
- `reg`: Tikhonov regularization for control effectiveness inversion at low dynamic pressure
"""
struct NDIController{T<:Real}
    k_omega::Vec3{T}
    u_min::Vec3{T}
    u_max::Vec3{T}
    reg::T
end

function NDIController(;
    k_omega::AbstractVector=Vec3(6.0, 5.0, 4.0),
    u_min::AbstractVector=Vec3(-0.45, -0.45, -0.45),
    u_max::AbstractVector=Vec3(0.45, 0.45, 0.45),
    reg::Real=1e-6,
)
    length(k_omega) == 3 || throw(DimensionMismatch("k_omega must have length 3, got $(length(k_omega))"))
    length(u_min) == 3 || throw(DimensionMismatch("u_min must have length 3, got $(length(u_min))"))
    length(u_max) == 3 || throw(DimensionMismatch("u_max must have length 3, got $(length(u_max))"))
    all(>(0), k_omega) || throw(ArgumentError("k_omega gains must be positive, got $k_omega"))
    all(i -> u_min[i] <= u_max[i], 1:3) || throw(ArgumentError("u_min must be <= u_max elementwise"))
    reg >= 0 || throw(ArgumentError("reg must be non-negative, got $reg"))
    T = float(promote_type(eltype(k_omega), eltype(u_min), eltype(u_max), typeof(reg)))
    return NDIController{T}(
        Vec3{T}(k_omega[1], k_omega[2], k_omega[3]),
        Vec3{T}(u_min[1], u_min[2], u_min[3]),
        Vec3{T}(u_max[1], u_max[2], u_max[3]),
        T(reg),
    )
end

"""
    ndi_rate_control(ndi::NDIController, model::AircraftModel, s::RigidBodyState,
                     omega_cmd::AbstractVector;
                     omega_dot_ff=Vec3(0.0, 0.0, 0.0), throttle=0.0,
                     flaps=0.0, speedbrake=0.0, wind_n=Vec3(0.0, 0.0, 0.0),
                     delta_T=0.0, agl=Inf, t=0.0) -> ControlDeflections

Compute 3-axis control deflections `[δa, δe, δr]` via exact Nonlinear Dynamic Inversion:
1. Desired angular acceleration: ``\\dot{\\omega}_d = K_\\omega (\\omega_{\\text{cmd}} - \\omega) + \\dot{\\omega}_{\\text{ff}}``
2. Required aerodynamic control moment: ``M_{\\text{req}} = J\\dot{\\omega}_d + \\omega \\times (J\\omega) - M_{\\text{aero},0} - M_{\\text{prop}}``
3. Invert control effectiveness ``B_\\delta = \\partial M / \\partial [\\delta_a, \\delta_e, \\delta_r]``
   computed via `ForwardDiff.jacobian` (works for any `AbstractAeroModel`).
"""
function ndi_rate_control(
    ndi::NDIController,
    model::AircraftModel,
    s::RigidBodyState,
    omega_cmd::AbstractVector;
    omega_dot_ff::AbstractVector=Vec3(0.0, 0.0, 0.0),
    throttle::Real=0.0,
    flaps::Real=0.0,
    speedbrake::Real=0.0,
    wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    delta_T::Real=0.0,
    agl::Real=Inf,
    t::Real=0.0,
    ctrl_0::ControlDeflections=ControlDeflections(),
)
    FT = float(promote_type(
        eltype(s.pos_n), eltype(s.vel_b), eltype(s.quat), eltype(s.omega_b),
        eltype(omega_cmd), eltype(omega_dot_ff),
        typeof(throttle), typeof(flaps), typeof(speedbrake),
        eltype(wind_n), typeof(delta_T), typeof(agl), typeof(t),
        typeof(ndi.reg), eltype(ndi.k_omega), typeof(model.mass.mass),
        typeof(ctrl_0.aileron),
    ))
    alt = -FT(s.pos_n[3])
    atm = isa_atmosphere(alt; delta_T=FT(delta_T))
    C_bn = transpose(_dcm_n_from_b_quat(SVector{4,FT}(s.quat)))
    v_air_b = Vec3{FT}(s.vel_b) - C_bn * Vec3{FT}(wind_n[1], wind_n[2], wind_n[3])
    air = air_data(v_air_b, atm)

    ω = Vec3{FT}(s.omega_b)
    ω_cmd = Vec3{FT}(omega_cmd[1], omega_cmd[2], omega_cmd[3])
    ω_ff = Vec3{FT}(omega_dot_ff[1], omega_dot_ff[2], omega_dot_ff[3])
    kω = Vec3{FT}(ndi.k_omega)

    ω_dot_des = Vec3{FT}(
        kω[1] * (ω_cmd[1] - ω[1]) + ω_ff[1],
        kω[2] * (ω_cmd[2] - ω[2]) + ω_ff[2],
        kω[3] * (ω_cmd[3] - ω[3]) + ω_ff[3],
    )

    J = Mat3{FT}(model.mass.inertia)
    M_dyn = J * ω_dot_des + cross(ω, J * ω)

    # Linearization-point aerodynamic moment + propulsion moment
    δ0 = SVector{3,FT}(FT(ctrl_0.aileron), FT(ctrl_0.elevator), FT(ctrl_0.rudder))
    lin_ctrl = ControlDeflections{FT}(δ0[1], δ0[2], δ0[3], FT(flaps), FT(speedbrake))
    M_aero0 = aero_wrench(model.aero, air, ω, lin_ctrl; cg=model.mass.cg, agl=FT(agl)).moment_b
    M_prop = propulsion_wrench(model.propulsion, FT(throttle), air, atm, alt; cg=model.mass.cg, t=FT(t)).moment_b
    M_req = M_dyn - M_aero0 - M_prop

    # Exact control effectiveness matrix B_δ = ∂M_aero / ∂[δa, δe, δr] at δ0
    B_delta = ForwardDiff.jacobian(
        d -> aero_wrench(
            model.aero, air, ω,
            ControlDeflections(aileron=d[1], elevator=d[2], rudder=d[3], flaps=FT(flaps), speedbrake=FT(speedbrake));
            cg=model.mass.cg, agl=FT(agl),
        ).moment_b,
        δ0,
    )

    # Dimensionally consistent equilibrium-scaled Tikhonov solve in angular-acceleration space:
    # G_delta = J_inv * B_delta [s^-2], omega_dot_req = J_inv * M_req [rad/s^2].
    # Exact (G'G + reg*I)\(G'ω̇_req) equivalence with unit diagonal conditioning across
    # anisotropic, dead (reg=0), and ultra-low-qbar regimes (no pegging at low dynamic pressure).
    J_inv = Mat3{FT}(model.mass.inv_inertia)
    G_delta = J_inv * B_delta
    ω_dot_req = J_inv * M_req
    g1_sq = G_delta[1, 1]^2 + G_delta[2, 1]^2 + G_delta[3, 1]^2
    g2_sq = G_delta[1, 2]^2 + G_delta[2, 2]^2 + G_delta[3, 2]^2
    g3_sq = G_delta[1, 3]^2 + G_delta[2, 3]^2 + G_delta[3, 3]^2
    g_max_sq = max(g1_sq, g2_sq, g3_sq)
    reg_f = FT(ndi.reg)
    Δδ = if g_max_sq <= eps(FT)^2
        Vec3{FT}(zero(FT), zero(FT), zero(FT))
    else
        tol_sq = max(FT(1e-24) * g_max_sq, eps(FT)^2)
        a1 = g1_sq > tol_sq
        a2 = g2_sq > tol_sq
        a3 = g3_sq > tol_sq
        s1 = a1 ? inv(sqrt(g1_sq + reg_f)) : zero(FT)
        s2 = a2 ? inv(sqrt(g2_sq + reg_f)) : zero(FT)
        s3 = a3 ? inv(sqrt(g3_sq + reg_f)) : zero(FT)
        S_col = Mat3{FT}(
            s1, zero(FT), zero(FT),
            zero(FT), s2, zero(FT),
            zero(FT), zero(FT), s3,
        )
        G_sc = G_delta * S_col
        d1 = a1 ? (reg_f * s1 * s1) : one(FT)
        d2 = a2 ? (reg_f * s2 * s2) : one(FT)
        d3 = a3 ? (reg_f * s3 * s3) : one(FT)
        D_reg = Mat3{FT}(
            d1, zero(FT), zero(FT),
            zero(FT), d2, zero(FT),
            zero(FT), zero(FT), d3,
        )
        A_sys = transpose(G_sc) * G_sc + D_reg
        if abs(det(A_sys)) <= FT(1e-24)
            A_sys = A_sys + FT(1e-12) * Mat3{FT}(I)
        end
        z_sol = A_sys \ (transpose(G_sc) * ω_dot_req)
        Vec3{FT}(s1 * z_sol[1], s2 * z_sol[2], s3 * z_sol[3])
    end
    δ_raw = δ0 + Δδ
    δ = Vec3{FT}(
        clamp(δ_raw[1], FT(ndi.u_min[1]), FT(ndi.u_max[1])),
        clamp(δ_raw[2], FT(ndi.u_min[2]), FT(ndi.u_max[2])),
        clamp(δ_raw[3], FT(ndi.u_min[3]), FT(ndi.u_max[3])),
    )
    return ControlDeflections{FT}(δ[1], δ[2], δ[3], FT(flaps), FT(speedbrake))
end

# ---------------------------------------------------------------------------
# 3. Boundary-Layer Sliding Mode Control (SMC)
# ---------------------------------------------------------------------------

"""
    SlidingModeController{T<:Real}

Smooth boundary-layer Sliding Mode Controller:
- Sliding surface: ``s = \\dot{e} + \\lambda e`` (where ``e = x - x_{\\text{ref}}``)
- Control law: ``u = \\text{clamp}(u_{\\text{eq}} - K_{\\text{sw}} \\tanh(s / \\phi) - K_p s,\\; u_{\\min},\\; u_{\\max})``
"""
struct SlidingModeController{T<:Real}
    lambda::T
    k_sw::T
    k_p::T
    phi::T
    u_min::T
    u_max::T
end

function SlidingModeController(;
    lambda::Real=2.0,
    k_sw::Real=1.0,
    k_p::Real=0.5,
    phi::Real=0.1,
    u_min::Real=-Inf,
    u_max::Real=Inf,
)
    lambda >= 0 || throw(ArgumentError("lambda must be >= 0"))
    k_sw >= 0 || throw(ArgumentError("k_sw must be >= 0"))
    k_p >= 0 || throw(ArgumentError("k_p must be >= 0"))
    phi > 0 || throw(ArgumentError("boundary layer thickness phi must be > 0"))
    u_min <= u_max || throw(ArgumentError("u_min must be <= u_max"))
    T = float(promote_type(typeof(lambda), typeof(k_sw), typeof(k_p), typeof(phi), typeof(u_min), typeof(u_max)))
    return SlidingModeController{T}(T(lambda), T(k_sw), T(k_p), T(phi), T(u_min), T(u_max))
end

"""
    sliding_mode_control(smc::SlidingModeController, err::Real, err_dot::Real=0.0; u_eq::Real=0.0) -> Real

Evaluate scalar boundary-layer SMC law (zero-allocation, AD-friendly).
"""
@inline function sliding_mode_control(
    smc::SlidingModeController,
    err::Real,
    err_dot::Real=0.0;
    u_eq::Real=0.0,
)
    FT = float(promote_type(typeof(smc.lambda), typeof(err), typeof(err_dot), typeof(u_eq)))
    s = FT(err_dot) + FT(smc.lambda) * FT(err)
    u = FT(u_eq) - FT(smc.k_sw) * tanh(s / FT(smc.phi)) - FT(smc.k_p) * s
    return clamp(u, FT(smc.u_min), FT(smc.u_max))
end

# ---------------------------------------------------------------------------
# 4. Singularity-Free SO(3) Geometric Attitude Control
# ---------------------------------------------------------------------------

"""
    hat_so3(v::AbstractVector) -> Mat3

Skew-symmetric hat map ``\\hat{v} \\in \\mathfrak{so}(3)`` such that ``\\hat{v} w = v \\times w``.
"""
@inline function hat_so3(v::AbstractVector)
    T = float(eltype(v))
    x, y, z = T(v[1]), T(v[2]), T(v[3])
    o = zero(T)
    return Mat3{T}(
         o,  z, -y,
        -z,  o,  x,
         y, -x,  o,
    )
end

"""
    vee_so3(S::AbstractMatrix) -> Vec3

Inverse vee map ``S^\\vee \\in \\mathbb{R}^3`` extracting a vector from a skew-symmetric 3×3 matrix.
"""
@inline function vee_so3(S::AbstractMatrix)
    T = float(eltype(S))
    half = T(0.5)
    return Vec3{T}(
        half * (S[3, 2] - S[2, 3]),
        half * (S[1, 3] - S[3, 1]),
        half * (S[2, 1] - S[1, 2]),
    )
end

"""
    GeometricAttitudeController{T<:Real}

Singularity-free ``SO(3)`` geometric attitude tracking controller (Lee, Leok & McClamroch):
- `k_R`: attitude error gains `[kRx, kRy, kRz]` [N·m]
- `k_omega`: angular-rate damping gains `[kωx, kωy, kωz]` [N·m·s/rad]
"""
struct GeometricAttitudeController{T<:Real}
    k_R::Vec3{T}
    k_omega::Vec3{T}
end

function GeometricAttitudeController(;
    k_R::Union{Real,AbstractVector}=Vec3(12.0, 12.0, 12.0),
    k_omega::Union{Real,AbstractVector}=Vec3(6.0, 6.0, 6.0),
)
    kRv = k_R isa Real ? Vec3(k_R, k_R, k_R) : Vec3(k_R[1], k_R[2], k_R[3])
    kωv = k_omega isa Real ? Vec3(k_omega, k_omega, k_omega) : Vec3(k_omega[1], k_omega[2], k_omega[3])
    all(>(0), kRv) || throw(ArgumentError("k_R gains must be strictly positive, got $kRv"))
    all(>(0), kωv) || throw(ArgumentError("k_omega gains must be strictly positive, got $kωv"))
    T = float(promote_type(eltype(kRv), eltype(kωv)))
    return GeometricAttitudeController{T}(Vec3{T}(kRv), Vec3{T}(kωv))
end

"""
    geometric_attitude_control(ctrl::GeometricAttitudeController, R_nb::AbstractMatrix,
                               omega_b::AbstractVector, R_d::AbstractMatrix,
                               mass_props::MassProperties;
                               omega_d=Vec3(0.0, 0.0, 0.0),
                               omega_d_dot=Vec3(0.0, 0.0, 0.0))
        -> NamedTuple{(:moment_b, :e_R, :e_omega, :psi_error)}

Compute singularity-free ``SO(3)`` geometric tracking torque in body frame using
the conservative anisotropic configuration potential ``\\Psi_G = \\frac{1}{2}\\text{tr}(G(I - R_d^T R))``
with ``G = \\mathrm{diag}(-k_1+k_2+k_3,\\; k_1-k_2+k_3,\\; k_1+k_2-k_3)`` (which guarantees
``\\Psi_G(R_e) = 2(k_1 q_x^2 + k_2 q_y^2 + k_3 q_z^2) \\ge 0`` globally for all ``k_i > 0``):
- ``e_R = \\frac{1}{2}(G R_e - R_e^T G)^\\vee``, ``R_e = R_d^T R``
- ``e_\\omega = \\omega - R^T R_d \\omega_d``
- ``M_b = -e_R - K_\\omega e_\\omega + \\omega \\times (J\\omega) - J(\\hat{\\omega} R^T R_d \\omega_d - R^T R_d \\dot{\\omega}_d)``
- ``\\Psi_G = \\frac{1}{2} \\text{tr}(G(I - R_e))`` (reduces to ``k \\cdot \\frac{1}{2}\\text{tr}(I - R_e)`` when ``k_1 = k_2 = k_3 = k``)
"""
function geometric_attitude_control(
    ctrl::GeometricAttitudeController,
    R_nb::AbstractMatrix,
    omega_b::AbstractVector,
    R_d::AbstractMatrix,
    mass_props::MassProperties;
    omega_d::AbstractVector=Vec3(0.0, 0.0, 0.0),
    omega_d_dot::AbstractVector=Vec3(0.0, 0.0, 0.0),
)
    FT = float(promote_type(
        eltype(R_nb), eltype(omega_b), eltype(R_d),
        eltype(omega_d), eltype(omega_d_dot), typeof(mass_props.mass), typeof(ctrl.k_R[1]),
    ))
    R = Mat3{FT}(R_nb)
    Rd = Mat3{FT}(R_d)
    ω = Vec3{FT}(omega_b[1], omega_b[2], omega_b[3])
    ωd = Vec3{FT}(omega_d[1], omega_d[2], omega_d[3])
    ωd_dot = Vec3{FT}(omega_d_dot[1], omega_d_dot[2], omega_d_dot[3])

    R_err = transpose(Rd) * R
    R_b_from_d = transpose(R) * Rd
    ωd_in_b = R_b_from_d * ωd
    e_ω = ω - ωd_in_b

    J = Mat3{FT}(mass_props.inertia)
    kR = Vec3{FT}(ctrl.k_R)
    kω = Vec3{FT}(ctrl.k_omega)

    # Conservative anisotropic configuration potential matrix G = diag(g1, g2, g3)
    g1 = -kR[1] + kR[2] + kR[3]
    g2 =  kR[1] - kR[2] + kR[3]
    g3 =  kR[1] + kR[2] - kR[3]
    half = FT(0.5)
    e_R = Vec3{FT}(
        half * (g3 * R_err[3, 2] - g2 * R_err[2, 3]),
        half * (g1 * R_err[1, 3] - g3 * R_err[3, 1]),
        half * (g2 * R_err[2, 1] - g1 * R_err[1, 2]),
    )

    fb = Vec3{FT}(
        -e_R[1] - kω[1] * e_ω[1],
        -e_R[2] - kω[2] * e_ω[2],
        -e_R[3] - kω[3] * e_ω[3],
    )
    ff = cross(ω, J * ω) - J * (cross(ω, ωd_in_b) - R_b_from_d * ωd_dot)
    M_b = fb + ff
    psi_err = half * (
        g1 * (one(FT) - R_err[1, 1]) +
        g2 * (one(FT) - R_err[2, 2]) +
        g3 * (one(FT) - R_err[3, 3])
    )
    return (moment_b=M_b, e_R=e_R, e_omega=e_ω, psi_error=psi_err)
end

# ---------------------------------------------------------------------------
# 5. Advanced Guidance Laws (Vector PN, Augmented PN & Optimal ZEM Guidance)
# ---------------------------------------------------------------------------

"""
    proportional_navigation_accel(r_rel::AbstractVector, v_rel::AbstractVector; N::Real=4.0) -> Vec3

Pure vector 3D True Proportional Navigation (TPN) commanded acceleration [m/s²] in NED frame,
given relative position `r_rel = r_target - r_pursuer` and relative velocity `v_rel = v_target - v_pursuer`.
Note: this vector overload defaults to `N = 4.0` without gravity compensation; the
`RigidBodyState` overload in `multi_entity.jl` defaults to `N = 3.5` with `g_comp = G0`.
"""
function proportional_navigation_accel(
    r_rel::AbstractVector,
    v_rel::AbstractVector;
    N::Real=4.0,
)
    N > 0 || throw(ArgumentError("navigation constant N must be positive, got $N"))
    FT = float(promote_type(eltype(r_rel), eltype(v_rel), typeof(N)))
    r = Vec3{FT}(r_rel[1], r_rel[2], r_rel[3])
    v = Vec3{FT}(v_rel[1], v_rel[2], v_rel[3])
    r2 = dot(r, r)
    if r2 <= FT(1e-12)
        return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    end
    rng = sqrt(r2)
    los = r / rng
    v_c = -dot(v, los)
    omega_los = cross(r, v) / r2
    return FT(N) * max(v_c, zero(FT)) * cross(omega_los, los)
end

"""
    augmented_pn_accel(r_rel::AbstractVector, v_rel::AbstractVector,
                       a_target::AbstractVector; N::Real=4.0) -> Vec3

Augmented Proportional Navigation (APN) commanded acceleration [m/s²] in NED frame,
compensating for target maneuver acceleration `a_target` normal to the line of sight:
``a_{\\text{cmd}} = a_{\\text{PN}} + \\frac{N}{2} a_{t,\\perp}``.
"""
function augmented_pn_accel(
    r_rel::AbstractVector,
    v_rel::AbstractVector,
    a_target::AbstractVector;
    N::Real=4.0,
)
    N > 0 || throw(ArgumentError("navigation constant N must be positive, got $N"))
    FT = float(promote_type(eltype(r_rel), eltype(v_rel), eltype(a_target), typeof(N)))
    r = Vec3{FT}(r_rel[1], r_rel[2], r_rel[3])
    v = Vec3{FT}(v_rel[1], v_rel[2], v_rel[3])
    at = Vec3{FT}(a_target[1], a_target[2], a_target[3])
    r2 = dot(r, r)
    if r2 <= FT(1e-12)
        return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    end
    rng = sqrt(r2)
    los = r / rng
    v_c = -dot(v, los)
    if v_c <= zero(FT)
        return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    end
    omega_los = cross(r, v) / r2
    a_pn = FT(N) * v_c * cross(omega_los, los)
    at_perp = at - dot(at, los) * los
    return a_pn + (FT(N) / FT(2)) * at_perp
end

"""
    zero_effort_miss_guidance(r_rel::AbstractVector, v_rel::AbstractVector, t_go::Real;
                              a_target=Vec3(0.0, 0.0, 0.0), N::Real=3.0) -> Vec3

Energy-optimal Zero-Effort-Miss (ZEM) guidance law minimizing ``\\int a_c^2\\,dt``:
``\\text{ZEM} = r_{\\text{rel}} + v_{\\text{rel}} t_{\\text{go}} + \\frac{1}{2} a_t t_{\\text{go}}^2``,
``a_{\\text{cmd}} = \\frac{N}{t_{\\text{go}}^2} \\text{ZEM}``.
"""
function zero_effort_miss_guidance(
    r_rel::AbstractVector,
    v_rel::AbstractVector,
    t_go::Real;
    a_target::AbstractVector=Vec3(0.0, 0.0, 0.0),
    N::Real=3.0,
)
    N > 0 || throw(ArgumentError("navigation constant N must be positive, got $N"))
    t_go >= 0 || throw(ArgumentError("t_go must be non-negative, got $t_go"))
    FT = float(promote_type(eltype(r_rel), eltype(v_rel), eltype(a_target), typeof(t_go), typeof(N)))
    tg = max(FT(t_go), FT(1e-3))
    r = Vec3{FT}(r_rel[1], r_rel[2], r_rel[3])
    v = Vec3{FT}(v_rel[1], v_rel[2], v_rel[3])
    at = Vec3{FT}(a_target[1], a_target[2], a_target[3])
    zem = r + v * tg + FT(0.5) * at * (tg * tg)
    return (FT(N) / (tg * tg)) * zem
end
