# L1 Adaptive Control & Model Reference Adaptive Control (MRAC)

"""
    L1AdaptiveController

SISO/MIMO ``L_1`` adaptive controller with exact ZOH state predictor (`A_s = A_m - K_sp`),
piecewise-constant disturbance estimation with projection bound `sigma_max`, and first-order
low-pass filter ``C(s) = \\omega_c / (s + \\omega_c)``.
"""
mutable struct L1AdaptiveController
    A_m::Matrix{Float64}
    B_m::Matrix{Float64}
    B_pinv::Matrix{Float64}
    C::Matrix{Float64}
    K_sp::Matrix{Float64}
    A_s::Matrix{Float64}
    K_g::Matrix{Float64}
    omega_c::Float64
    sigma_max::Float64
    x_hat::Vector{Float64}
    sigma_hat::Vector{Float64}
    u_lpf::Vector{Float64}
    x_tilde_prev::Vector{Float64}
    Phi_prev::Matrix{Float64}
    Gamma_prev::Matrix{Float64}
    has_prev::Bool
end

function L1AdaptiveController(
    A_m::AbstractMatrix,
    B_m::AbstractMatrix;
    C::AbstractMatrix=Matrix{Float64}(I, size(A_m, 1), size(A_m, 1)),
    K_sp::AbstractMatrix=Matrix{Float64}(10.0 * I, size(A_m, 1), size(A_m, 1)),
    omega_c::Real=25.0,
    sigma_max::Real=Inf,
    x0::AbstractVector=zeros(size(A_m, 1)),
)
    nx = size(A_m, 1)
    nu = size(B_m, 2)
    ny = size(C, 1)
    size(A_m) == (nx, nx) || throw(DimensionMismatch("A_m must be square"))
    size(B_m, 1) == nx || throw(DimensionMismatch("B_m row count must match A_m"))
    size(C, 2) == nx || throw(DimensionMismatch("C column count must match A_m"))
    size(K_sp) == (nx, nx) || throw(DimensionMismatch("K_sp must be $(nx)×$(nx)"))
    length(x0) == nx || throw(DimensionMismatch("x0 must have length $nx"))
    omega_c > 0 || throw(ArgumentError("omega_c must be positive"))
    sigma_max > 0 || throw(ArgumentError("sigma_max must be positive"))

    Am = Matrix{Float64}(A_m)
    Bm = Matrix{Float64}(B_m)
    Cm = Matrix{Float64}(C)
    Ksp = Matrix{Float64}(K_sp)
    A_s = Am - Ksp
    B_pinv = pinv(Bm)

    # Feedforward gain K_g = -(C * A_m^-1 * B_m)^+ of size (nu, ny)
    # Use pinv fallback when A_m is singular (e.g. pure integrator systems).
    svals = svdvals(Am)
    Am_inv_B = (isempty(svals) || svals[end] <= 1e-10 * max(svals[1], 1.0)) ? (pinv(Am) * Bm) : (Am \ Bm)
    K_g = -pinv(Cm * Am_inv_B)

    return L1AdaptiveController(
        Am, Bm, B_pinv, Cm, Ksp, A_s, K_g, Float64(omega_c), Float64(sigma_max),
        Float64.(x0), zeros(nu), zeros(nu),
        zeros(nx), Matrix{Float64}(I, nx, nx), Matrix{Float64}(I, nx, nx), false,
    )
end

function _l1_zoh_matrices(A_s::Matrix{Float64}, dt::Float64)
    nx = size(A_s, 1)
    M = zeros(2 * nx, 2 * nx)
    M[1:nx, 1:nx] .= A_s .* dt
    for i in 1:nx
        M[i, nx + i] = dt
    end
    E = exp(M)
    return E[1:nx, 1:nx], E[1:nx, (nx + 1):(2 * nx)]
end

"""
    step_l1_adaptive!(ctrl::L1AdaptiveController, x::AbstractVector, r::AbstractVector, dt::Real)
        -> NamedTuple{(:u, :u_ad, :sigma_hat, :x_hat)}

Advance the ``L_1`` state predictor using exact zero-order hold discretization of
``A_s = A_m - K_{sp}``, update disturbance estimate ``\\hat{\\sigma}``, filter through
``C(s)``, and return total control `u = u_nom + u_ad`.
"""
function step_l1_adaptive!(
    ctrl::L1AdaptiveController,
    x::AbstractVector,
    r::AbstractVector,
    dt::Real,
)
    dt_f = Float64(dt)
    dt_f > 0 || throw(ArgumentError("dt must be positive"))
    xv = Float64.(x)
    rv = Float64.(r)
    length(xv) == size(ctrl.A_m, 1) || throw(DimensionMismatch("x length must match state dimension"))
    length(rv) == size(ctrl.K_g, 2) || throw(DimensionMismatch("r length $(length(rv)) must match output dimension $(size(ctrl.K_g, 2))"))

    # Exact ZOH matrices for both plant A_m and predictor A_s = A_m - K_sp
    Φ_m, Γ_m = _l1_zoh_matrices(ctrl.A_m, dt_f)
    Φ_s, _ = _l1_zoh_matrices(ctrl.A_s, dt_f)

    # Prediction error x_tilde = x_hat - x
    x_tilde = ctrl.x_hat - xv
    # Exact deadbeat-innovation piecewise-constant update:
    # Under x_tilde_k = Φ_s * x_tilde_{k-1} + Γ_m * B_m * (σ̂_{k-1} - σ),
    # subtracting Φ_s * x_tilde_{k-1} isolates the matched disturbance error and yields
    # closed-loop error dynamics e_σ(k) = 0 for any Hurwitz A_s, any K_sp, and any dt > 0.
    if ctrl.has_prev
        innov = x_tilde - ctrl.Phi_prev * ctrl.x_tilde_prev
        if norm(innov) > 0.0
            M_prev = ctrl.Gamma_prev * ctrl.B_m
            dsigma = -pinv(M_prev) * innov
            ctrl.sigma_hat .= ctrl.sigma_hat .+ dsigma
            if isfinite(ctrl.sigma_max)
                ctrl.sigma_hat .= clamp.(ctrl.sigma_hat, -ctrl.sigma_max, ctrl.sigma_max)
            end
        end
    end

    # Low-pass filter u_ad = -C(s) * sigma_hat
    alpha_f = 1.0 - exp(-ctrl.omega_c * dt_f)
    ctrl.u_lpf .= (1.0 - alpha_f) .* ctrl.u_lpf .+ alpha_f .* (-ctrl.sigma_hat)
    u_ad = copy(ctrl.u_lpf)
    u_nom = ctrl.K_g * rv
    u_tot = u_nom + u_ad

    # Exact discrete propagation of state predictor (matches continuous predictor as dt -> 0
    # and gives exact error recursion x_tilde_{k+1} = Φ_s * x_tilde_k + Γ_m * B_m * (σ̂_k - σ_k)):
    ctrl.x_hat .= Φ_m * xv .+ Φ_s * (ctrl.x_hat .- xv) .+ Γ_m * (ctrl.B_m * (u_tot + ctrl.sigma_hat))
    ctrl.x_tilde_prev .= x_tilde
    ctrl.Phi_prev .= Φ_s
    ctrl.Gamma_prev .= Γ_m
    ctrl.has_prev = true

    return (u=u_tot, u_ad=u_ad, sigma_hat=copy(ctrl.sigma_hat), x_hat=copy(ctrl.x_hat))
end

"""
    MRACController

Direct Model Reference Adaptive Control (MRAC) with Lyapunov-based weight update
and optional ``\\sigma``-modification leakage to prevent drift under measurement noise:
``u = K_x^T x + K_r^T r``,
``\\dot{K}_x = -\\Gamma_x (x e^T P B_m + \\sigma_{\\text{mod}} K_x)``,
``\\dot{K}_r = -\\Gamma_r (r e^T P B_m + \\sigma_{\\text{mod}} K_r)``.
"""
mutable struct MRACController
    A_m::Matrix{Float64}
    B_m::Matrix{Float64}
    P::Matrix{Float64}
    gamma_x::Float64
    gamma_r::Float64
    sigma_mod::Float64
    x_m::Vector{Float64}
    K_x::Matrix{Float64}  # (nx, nu)
    K_r::Matrix{Float64}  # (nu, nu)
end

function MRACController(
    A_m::AbstractMatrix,
    B_m::AbstractMatrix;
    Q::AbstractMatrix=Matrix{Float64}(I, size(A_m, 1), size(A_m, 1)),
    gamma_x::Real=10.0,
    gamma_r::Real=10.0,
    sigma_mod::Real=0.0,
    nr::Int=size(B_m, 2),
    x0::AbstractVector=zeros(size(A_m, 1)),
)
    nx = size(A_m, 1)
    nu = size(B_m, 2)
    size(A_m) == (nx, nx) || throw(DimensionMismatch("A_m must be square, got $(size(A_m))"))
    size(B_m, 1) == nx || throw(DimensionMismatch("B_m row count ($(size(B_m, 1))) must match A_m ($nx)"))
    size(Q) == (nx, nx) || throw(DimensionMismatch("Q must be $(nx)×$(nx), got $(size(Q))"))
    length(x0) == nx || throw(DimensionMismatch("x0 must have length $nx, got $(length(x0))"))
    nr == nu || throw(ArgumentError("nr ($nr) must equal nu ($nu) for direct MRAC reference input"))
    gamma_x >= 0 || throw(ArgumentError("gamma_x must be non-negative"))
    gamma_r >= 0 || throw(ArgumentError("gamma_r must be non-negative"))
    sigma_mod >= 0 || throw(ArgumentError("sigma_mod must be non-negative"))
    Am = Matrix{Float64}(A_m)
    Qm = Matrix{Float64}(Q)
    all(λ -> real(λ) < 0.0, eigvals(Am)) || throw(ArgumentError("A_m must be Hurwitz (all eigenvalues strictly in left half-plane)"))
    Qsym = Symmetric(0.5 .* (Qm .+ transpose(Qm)))
    isposdef(Qsym) || throw(ArgumentError("Q must be symmetric positive definite"))
    # Solve A_m' P + P A_m = -Q
    P = lyap(Matrix(Am'), Matrix(Qsym))
    P = 0.5 .* (P .+ transpose(P))
    isposdef(Symmetric(P)) || throw(ArgumentError("Lyapunov solution P is not positive definite"))
    return MRACController(
        Am, Matrix{Float64}(B_m), P,
        Float64(gamma_x), Float64(gamma_r), Float64(sigma_mod),
        Float64.(x0), zeros(nx, nu), Matrix{Float64}(I, nu, nu),
    )
end

"""
    step_mrac!(ctrl::MRACController, x::AbstractVector, r::AbstractVector, dt::Real)
        -> NamedTuple{(:u, :x_m, :tracking_error)}

Advance reference model `x_m`, update adaptive gains `K_x, K_r`, and return `u`.
"""
function step_mrac!(
    ctrl::MRACController,
    x::AbstractVector,
    r::AbstractVector,
    dt::Real,
)
    dt_f = Float64(dt)
    dt_f > 0 || throw(ArgumentError("dt must be positive"))
    xv = Float64.(x)
    rv = Float64.(r)

    e = xv - ctrl.x_m
    u = transpose(ctrl.K_x) * xv + transpose(ctrl.K_r) * rv

    # Lyapunov weight updates with optional sigma-modification leakage
    ePB = transpose(e) * ctrl.P * ctrl.B_m  # (1, nu)
    ctrl.K_x .-= dt_f * ctrl.gamma_x * (xv * ePB .+ ctrl.sigma_mod .* ctrl.K_x)
    ctrl.K_r .-= dt_f * ctrl.gamma_r * (rv * ePB .+ ctrl.sigma_mod .* ctrl.K_r)

    # Propagate reference model via exact ZOH (stable for all dt > 0)
    Φ_m, Γ_m = _l1_zoh_matrices(ctrl.A_m, dt_f)
    ctrl.x_m .= Φ_m * ctrl.x_m .+ Γ_m * (ctrl.B_m * rv)

    return (u=u, x_m=copy(ctrl.x_m), tracking_error=e)
end
