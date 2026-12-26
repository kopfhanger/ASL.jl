# Nonlinear Aircraft Trim Solver (Level, Climb, Coordinated Turn, Symmetric Pull-Up)
# Uses exact ForwardDiff Jacobians with damped Levenberg-Marquardt & backtracking line search.

"""
    TrimCondition{T<:Real}

Specification of a steady-flight trim operating point:
- `airspeed`: true airspeed ``V_a`` [m/s] (> 0)
- `altitude`: geometric altitude ``h`` [m]
- `gamma`: flight-path angle ``\\gamma`` [rad] (positive = climb)
- `beta`: sideslip angle ``\\beta`` [rad] (default `0.0`)
- `turn_rate`: steady yaw/heading rate ``\\dot{\\psi}`` [rad/s] (positive = right turn)
- `bank_angle`: optional fixed bank angle ``\\phi`` [rad] for a coordinated turn (solves for ``\\dot{\\psi}``)
- `load_factor`: optional normal load factor ``n_z`` [g] for a symmetric vertical pull-up (`turn_rate == 0`)
- `heading`: initial heading ``\\psi`` [rad] (default `0.0`)
- `flaps`, `speedbrake`: fixed secondary surface settings (default `0.0`)
"""
struct TrimCondition{T<:Real}
    airspeed::T
    altitude::T
    gamma::T
    beta::T
    turn_rate::T
    bank_angle::Union{Nothing,T}
    load_factor::Union{Nothing,T}
    heading::T
    flaps::T
    speedbrake::T
end

function TrimCondition(;
    airspeed::Real,
    altitude::Real=0.0,
    gamma::Real=0.0,
    beta::Real=0.0,
    turn_rate::Real=0.0,
    bank_angle::Union{Nothing,Real}=nothing,
    load_factor::Union{Nothing,Real}=nothing,
    heading::Real=0.0,
    flaps::Real=0.0,
    speedbrake::Real=0.0,
)
    airspeed > 0 || throw(ArgumentError("airspeed must be positive, got $airspeed"))
    abs(gamma) < π / 2 || throw(ArgumentError("abs(gamma) must be < π/2, got $gamma"))
    abs(beta) < π / 2 || throw(ArgumentError("abs(beta) must be < π/2, got $beta"))
    if bank_angle !== nothing && abs(bank_angle) >= π / 2
        throw(ArgumentError("abs(bank_angle) must be < π/2, got $bank_angle"))
    end
    n_modes = Int(!iszero(turn_rate)) + Int(bank_angle !== nothing) + Int(load_factor !== nothing)
    n_modes <= 1 || throw(ArgumentError("Specify at most one of turn_rate, bank_angle, or load_factor"))

    T = float(promote_type(
        typeof(airspeed), typeof(altitude), typeof(gamma), typeof(beta),
        typeof(turn_rate),
        bank_angle === nothing ? Float64 : typeof(bank_angle),
        load_factor === nothing ? Float64 : typeof(load_factor),
        typeof(heading), typeof(flaps), typeof(speedbrake),
    ))
    return TrimCondition{T}(
        T(airspeed),
        T(altitude),
        T(gamma),
        T(beta),
        T(turn_rate),
        bank_angle === nothing ? nothing : T(bank_angle),
        load_factor === nothing ? nothing : T(load_factor),
        T(heading),
        T(flaps),
        T(speedbrake),
    )
end

"""
    TrimResult{T<:Real}

Result of `trim_aircraft`, containing the trimmed 6-DOF state, controls, attitude,
aerodynamic angles, realized load factor, and solver convergence diagnostics.
"""
struct TrimResult{T<:Real}
    state::RigidBodyState{T}
    u::SVector{13,T}
    controls::ControlDeflections{T}
    throttle::T
    euler::EulerAngles{T}
    alpha::T
    beta::T
    airspeed::T
    altitude::T
    gamma::T
    turn_rate::T
    load_factor::T
    residual::SVector{6,T}
    residual_norm::T
    iterations::Int
    converged::Bool
end

# Exact pitch angle theta satisfying flight-path angle gamma given (alpha, beta, phi)
@inline function _pitch_for_flight_path(alpha::Real, beta::Real, phi::Real, gamma::Real)
    FT = float(promote_type(typeof(alpha), typeof(beta), typeof(phi), typeof(gamma)))
    sα, cα = sincos(FT(alpha))
    sβ, cβ = sincos(FT(beta))
    sϕ, cϕ = sincos(FT(phi))
    a = cα * cβ
    b = sϕ * sβ + cϕ * sα * cβ
    R = hypot(a, b)
    ratio = sin(FT(gamma)) / max(R, eps(FT))
    if abs(ratio) > one(FT) + FT(1e-9)
        @warn "Requested flight-path angle gamma=$(gamma) rad is geometrically unreachable for (alpha=$(alpha), beta=$(beta), phi=$(phi)); clamping asin argument." maxlog=3
    end
    arg = clamp(ratio, -one(FT), one(FT))
    return atan(b, a) + asin(arg)
end

function _build_trim_config(z::SVector{6}, cond::TrimCondition, wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0))
    FT = float(promote_type(eltype(z), typeof(cond.airspeed), eltype(wind_n)))
    α = FT(z[1])
    δa = FT(z[3])
    δe = FT(z[4])
    δr = FT(z[5])
    δt = FT(z[6])

    if cond.bank_angle !== nothing
        ϕ = FT(cond.bank_angle)
        ψ̇ = FT(z[2])
    else
        ϕ = FT(z[2])
        ψ̇ = FT(cond.turn_rate)
    end

    β = FT(cond.beta)
    γ = FT(cond.gamma)
    V = FT(cond.airspeed)
    θ = _pitch_for_flight_path(α, β, ϕ, γ)
    e = EulerAngles{FT}(ϕ, θ, FT(cond.heading))
    # Inertial body velocity = air-relative velocity + body-frame wind
    v_air_b = velocity_from_air_angles(V, α, β)
    w_n = Vec3{FT}(wind_n[1], wind_n[2], wind_n[3])
    v_b = v_air_b + dcm_b_from_n(e) * w_n

    sϕ, cϕ = sincos(ϕ)
    sθ, cθ = sincos(θ)
    ω_b = if cond.load_factor !== nothing
        # Symmetric pull-up (valid for wings-level ϕ≈0, β≈0)
        q_pull = FT(G0) * (FT(cond.load_factor) - cos(γ)) / V
        Vec3{FT}(zero(FT), q_pull, zero(FT))
    else
        Vec3{FT}(-ψ̇ * sθ, ψ̇ * sϕ * cθ, ψ̇ * cϕ * cθ)
    end

    q_rot = quat_n_from_b(e)
    quat = SVector{4,FT}(q_rot.q.s, q_rot.q.v1, q_rot.q.v2, q_rot.q.v3)
    pos_n = Vec3{FT}(zero(FT), zero(FT), -FT(cond.altitude))
    s = RigidBodyState{FT}(pos_n, v_b, quat, ω_b)
    ctrl = ControlDeflections{FT}(δa, δe, δr, FT(cond.flaps), FT(cond.speedbrake))
    return (state=s, controls=ctrl, throttle=δt, euler=e, alpha=α, turn_rate=ψ̇)
end

@inline function _clamp_trim_vector(
    z::SVector{6,T},
    cond::TrimCondition,
    alpha_bounds::Tuple{Real,Real},
    control_bounds::Tuple{Real,Real},
    throttle_bounds::Tuple{Real,Real},
) where {T<:Real}
    z1 = clamp(z[1], T(alpha_bounds[1]), T(alpha_bounds[2]))
    z2 = if cond.bank_angle !== nothing
        clamp(z[2], T(-3.0), T(3.0))
    else
        clamp(z[2], T(-1.45), T(1.45))
    end
    z3 = clamp(z[3], T(control_bounds[1]), T(control_bounds[2]))
    z4 = clamp(z[4], T(control_bounds[1]), T(control_bounds[2]))
    z5 = clamp(z[5], T(control_bounds[1]), T(control_bounds[2]))
    z6 = clamp(z[6], T(throttle_bounds[1]), T(throttle_bounds[2]))
    return SVector{6,T}(z1, z2, z3, z4, z5, z6)
end

function _default_trim_guess(cond::TrimCondition{T}) where {T}
    α0 = T(0.05)
    z2_0 = if cond.bank_angle !== nothing
        T(G0) * tan(cond.bank_angle) / cond.airspeed
    elseif !iszero(cond.turn_rate)
        atan(cond.turn_rate * cond.airspeed / T(G0))
    else
        zero(T)
    end
    return SVector{6,T}(α0, z2_0, zero(T), T(-0.05), zero(T), T(0.35))
end

"""
    trim_aircraft(model::AircraftModel, cond::TrimCondition;
                  initial_guess=nothing, tol=1e-10, max_iters=60,
                  alpha_bounds=(-0.55, 0.55), control_bounds=(-0.7, 0.7),
                  throttle_bounds=(1e-5, 1.0 - 1e-5),
                  wind_n=Vec3(0.0, 0.0, 0.0), delta_T=0.0,
                  ground_elevation=-1e6, t=0.0) -> TrimResult

Compute a steady-flight nonlinear trim solution for `model` at `cond` by driving
``[\\dot{u}, \\dot{v}, \\dot{w}, \\dot{p}, \\dot{q}, \\dot{r}] = 0`` using
damped Levenberg-Marquardt with exact `ForwardDiff` Jacobians.

Supports level cruise, steady climb/descent (`gamma`), coordinated turns
(`turn_rate` or `bank_angle`), and symmetric vertical pull-ups (`load_factor`).
"""
function trim_aircraft(
    model::AircraftModel,
    cond::TrimCondition{T};
    initial_guess::Union{Nothing,AbstractVector}=nothing,
    tol::Real=1e-10,
    max_iters::Int=60,
    alpha_bounds::Tuple{Real,Real}=(-0.55, 0.55),
    control_bounds::Tuple{Real,Real}=(-0.7, 0.7),
    throttle_bounds::Tuple{Real,Real}=(1e-5, 1.0 - 1e-5),
    wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    delta_T::Real=0.0,
    ground_elevation::Real=-1e6,
    t::Real=0.0,
) where {T<:Real}
    gctrl = GearControls(deployed=false)
    has_wind = any(!iszero, wind_n)
    if has_wind && (cond.bank_angle !== nothing || !iszero(cond.turn_rate) || cond.load_factor !== nothing)
        throw(ArgumentError("Steady turning or pull-up trim is not supported with non-zero constant NED wind_n"))
    end

    function residual_fn(z::SVector{6})
        cfg_r = _build_trim_config(z, cond, wind_n)
        du = aircraft_rhs(
            pack_state(cfg_r.state), model, cfg_r.controls, cfg_r.throttle, t;
            gear_ctrl=gctrl, ground_elevation=ground_elevation,
            wind_n=wind_n, delta_T=delta_T,
        )
        return SVector{6}(du[4], du[5], du[6], du[11], du[12], du[13])
    end

    z = if initial_guess === nothing
        _default_trim_guess(cond)
    else
        length(initial_guess) == 6 || throw(ArgumentError("initial_guess must have length 6"))
        SVector{6,T}(ntuple(i -> T(initial_guess[i]), 6))
    end
    z = _clamp_trim_vector(z, cond, alpha_bounds, control_bounds, throttle_bounds)

    r = residual_fn(z)
    r_norm = norm(r)
    λ = T(1e-6)
    iters = 0
    I6 = SMatrix{6,6,T}(I)

    while r_norm > T(tol) && iters < max_iters
        iters += 1
        J = ForwardDiff.jacobian(residual_fn, z)
        JtJ = transpose(J) * J
        g = transpose(J) * r

        accepted = false
        for _ in 1:12
            # Damped normal equations: (J^T J + λ I) Δz = -J^T r
            H = JtJ + λ * I6
            Δz = -(H \ g)

            # Backtracking line search with box projection
            step_scale = one(T)
            for _ in 1:6
                z_try = _clamp_trim_vector(z + step_scale * Δz, cond, alpha_bounds, control_bounds, throttle_bounds)
                r_try = residual_fn(z_try)
                r_try_norm = norm(r_try)
                if r_try_norm < r_norm
                    z = z_try
                    r = r_try
                    r_norm = r_try_norm
                    λ = max(λ * T(0.25), T(1e-12))
                    accepted = true
                    break
                end
                step_scale *= T(0.5)
            end
            accepted && break
            λ = min(λ * T(10.0), T(1e8))
        end

        accepted || break
    end

    cfg = _build_trim_config(z, cond, wind_n)
    u13 = pack_state(cfg.state)

    # Realized normal load factor n_z in wind frame from specific force F_b / m = ω × v - C_bn * g_n
    C_bn = dcm_b_from_n(cfg.euler)
    RT = float(promote_type(T, eltype(r), eltype(cfg.state.pos_n), typeof(cfg.throttle), typeof(cfg.alpha)))
    g_n = Vec3{RT}(zero(RT), zero(RT), RT(G0))
    f_spec_b = cross(Vec3{RT}(cfg.state.omega_b), Vec3{RT}(cfg.state.vel_b)) - C_bn * g_n
    f_spec_w = dcm_w_from_b(RT(cfg.alpha), RT(cond.beta)) * f_spec_b
    n_z = -f_spec_w[3] / RT(G0)
    st_rt = RigidBodyState{RT}(
        Vec3{RT}(cfg.state.pos_n), Vec3{RT}(cfg.state.vel_b),
        SVector{4,RT}(cfg.state.quat), Vec3{RT}(cfg.state.omega_b),
    )
    ctrl_rt = ControlDeflections{RT}(
        RT(cfg.controls.aileron), RT(cfg.controls.elevator), RT(cfg.controls.rudder),
        RT(cfg.controls.flaps), RT(cfg.controls.speedbrake),
    )
    eul_rt = EulerAngles{RT}(RT(cfg.euler.phi), RT(cfg.euler.theta), RT(cfg.euler.psi))

    return TrimResult{RT}(
        st_rt,
        SVector{13,RT}(u13),
        ctrl_rt,
        RT(cfg.throttle),
        eul_rt,
        RT(cfg.alpha),
        RT(cond.beta),
        RT(cond.airspeed),
        RT(cond.altitude),
        RT(cond.gamma),
        RT(cfg.turn_rate),
        RT(n_z),
        SVector{6,RT}(r),
        RT(r_norm),
        iters,
        r_norm <= RT(tol),
    )
end

# Keyword-argument convenience wrapper
function trim_aircraft(
    model::AircraftModel;
    airspeed::Real,
    altitude::Real=0.0,
    gamma::Real=0.0,
    beta::Real=0.0,
    turn_rate::Real=0.0,
    bank_angle::Union{Nothing,Real}=nothing,
    load_factor::Union{Nothing,Real}=nothing,
    heading::Real=0.0,
    flaps::Real=0.0,
    speedbrake::Real=0.0,
    kwargs...,
)
    cond = TrimCondition(;
        airspeed=airspeed, altitude=altitude, gamma=gamma, beta=beta,
        turn_rate=turn_rate, bank_angle=bank_angle, load_factor=load_factor,
        heading=heading, flaps=flaps, speedbrake=speedbrake,
    )
    return trim_aircraft(model, cond; kwargs...)
end
