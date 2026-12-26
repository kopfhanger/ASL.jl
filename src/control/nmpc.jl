# Online Constrained Nonlinear Model Predictive Control (NMPC)
# Uses ForwardDiff successive linearization (RTI-SQP) + condensed box-constrained QP
# solved via Nesterov-accelerated projected gradient (zero external solver dependencies).

"""
    NMPCController

Online constrained Nonlinear MPC controller using successive `ForwardDiff` linearization
and a condensed box-constrained QP solver:
- `dynamics`: `(x, u) -> x_dot` (when `continuous=true`, integrated via RK4) or `(x, u) -> x_next`
- `nx`, `nu`: state and control dimensions
- `horizon`: prediction horizon `N` steps
- `dt`: sample period [s]
- `Q`, `R`, `Qf`, `R_du`: stage state, control, terminal state, and control-rate weights
- `u_min`, `u_max`: hard control box bounds
- `x_min`, `x_max`: optional soft state box bounds (enforced via quadratic penalty)
- `state_penalty`: penalty weight for soft state bound violations
- `sqp_iters`: number of SQP/RTI linearization passes per control step
- `qp_iters`: max projected-gradient iterations per QP solve
"""
mutable struct NMPCController{F}
    dynamics::F
    nx::Int
    nu::Int
    horizon::Int
    dt::Float64
    continuous::Bool
    Q::Matrix{Float64}
    R::Matrix{Float64}
    Qf::Matrix{Float64}
    R_du::Matrix{Float64}
    u_min::Vector{Float64}
    u_max::Vector{Float64}
    x_min::Vector{Float64}
    x_max::Vector{Float64}
    state_penalty::Float64
    sqp_iters::Int
    qp_iters::Int
    U_warm::Vector{Float64}
    # Pre-cached horizon block matrices (B5-P2-05)
    lb_stk::Vector{Float64}
    ub_stk::Vector{Float64}
    x_min_stk::Vector{Float64}
    x_max_stk::Vector{Float64}
    Q_blk::Matrix{Float64}
    R_blk::Matrix{Float64}
    has_rdu::Bool
    DtR_du_first::Matrix{Float64}
    H_rdu::Matrix{Float64}
    has_soft_state::Bool
end

function NMPCController(
    dynamics,
    nx::Int,
    nu::Int;
    horizon::Int=12,
    dt::Real=0.05,
    continuous::Bool=true,
    Q::Union{AbstractMatrix,UniformScaling}=Matrix{Float64}(I, nx, nx),
    R::Union{AbstractMatrix,UniformScaling}=0.01 * Matrix{Float64}(I, nu, nu),
    Qf::Union{AbstractMatrix,UniformScaling}=Q,
    R_du::Union{AbstractMatrix,UniformScaling}=zeros(nu, nu),
    u_min::AbstractVector=fill(-Inf, nu),
    u_max::AbstractVector=fill(Inf, nu),
    x_min::AbstractVector=fill(-Inf, nx),
    x_max::AbstractVector=fill(Inf, nx),
    state_penalty::Real=1e3,
    sqp_iters::Int=2,
    qp_iters::Int=80,
)
    nx >= 1 || throw(ArgumentError("nx must be >= 1"))
    nu >= 1 || throw(ArgumentError("nu must be >= 1"))
    sqp_iters >= 1 || throw(ArgumentError("sqp_iters must be >= 1"))
    qp_iters >= 1 || throw(ArgumentError("qp_iters must be >= 1"))
    horizon >= 2 || throw(ArgumentError("horizon must be >= 2"))
    dt > 0 || throw(ArgumentError("dt must be positive"))
    state_penalty >= 0 || throw(ArgumentError("state_penalty must be non-negative"))
    length(u_min) == nu && length(u_max) == nu || throw(DimensionMismatch("u_min/u_max must have length $nu"))
    length(x_min) == nx && length(x_max) == nx || throw(DimensionMismatch("x_min/x_max must have length $nx"))
    all(i -> u_min[i] <= u_max[i], 1:nu) || throw(ArgumentError("u_min must be <= u_max elementwise"))
    all(i -> x_min[i] <= x_max[i], 1:nx) || throw(ArgumentError("x_min must be <= x_max elementwise"))

    to_mat(M, n) = M isa UniformScaling ? Matrix{Float64}(M, n, n) : Matrix{Float64}(M)
    Qm, Rm, Qfm, Rdum = to_mat(Q, nx), to_mat(R, nu), to_mat(Qf, nx), to_mat(R_du, nu)
    size(Qm) == (nx, nx) || throw(DimensionMismatch("Q must be $(nx)×$(nx)"))
    size(Qfm) == (nx, nx) || throw(DimensionMismatch("Qf must be $(nx)×$(nx)"))
    size(Rm) == (nu, nu) || throw(DimensionMismatch("R must be $(nu)×$(nu)"))
    size(Rdum) == (nu, nu) || throw(DimensionMismatch("R_du must be $(nu)×$(nu)"))
    u_min_f = Float64.(u_min)
    u_max_f = Float64.(u_max)
    x_min_f = Float64.(x_min)
    x_max_f = Float64.(x_max)
    sp_f = Float64(state_penalty)

    N = horizon
    lb_stk = repeat(u_min_f, N)
    ub_stk = repeat(u_max_f, N)
    x_min_stk = repeat(x_min_f, N)
    x_max_stk = repeat(x_max_f, N)
    Q_blk = zeros(N * nx, N * nx)
    R_blk = zeros(N * nu, N * nu)
    for k in 1:N
        Q_k = (k == N) ? Qfm : Qm
        Q_blk[(k - 1) * nx + 1:k * nx, (k - 1) * nx + 1:k * nx] .= Q_k
        R_blk[(k - 1) * nu + 1:k * nu, (k - 1) * nu + 1:k * nu] .= Rm
    end
    has_rdu = any(!iszero, Rdum)
    DtR_du_first = zeros(N * nu, nu)
    H_rdu = zeros(N * nu, N * nu)
    if has_rdu
        D_du = zeros(N * nu, N * nu)
        R_du_blk = zeros(N * nu, N * nu)
        Inu = Matrix{Float64}(I, nu, nu)
        for k in 1:N
            r_rng = (k - 1) * nu + 1:k * nu
            D_du[r_rng, r_rng] .= Inu
            if k > 1
                D_du[r_rng, (k - 2) * nu + 1:(k - 1) * nu] .= -Inu
            end
            R_du_blk[r_rng, r_rng] .= Rdum
        end
        DtR = transpose(D_du) * R_du_blk
        DtR_du_first .= DtR[:, 1:nu]
        H_rdu .= DtR * D_du
    end
    has_soft_state = sp_f > 0.0 && (any(isfinite, x_min_stk) || any(isfinite, x_max_stk))
    U_warm0 = [clamp(0.0, u_min_f[(i - 1) % nu + 1], u_max_f[(i - 1) % nu + 1]) for i in 1:(N * nu)]

    return NMPCController{typeof(dynamics)}(
        dynamics, nx, nu, horizon, Float64(dt), continuous,
        Qm, Rm, Qfm, Rdum,
        u_min_f, u_max_f, x_min_f, x_max_f,
        sp_f, sqp_iters, qp_iters,
        U_warm0,
        lb_stk, ub_stk, x_min_stk, x_max_stk,
        Q_blk, R_blk, has_rdu, DtR_du_first, H_rdu, has_soft_state,
    )
end

"""
    NMPCResult

Output of `step_nmpc!`:
- `u`: optimal first control action `u_0`
- `X_pred`: predicted state trajectory (`nx × (N+1)`)
- `U_pred`: optimal control sequence (`nu × N`)
- `cost`: predicted objective value
- `sqp_iters`: SQP iterations executed
"""
struct NMPCResult
    u::Vector{Float64}
    X_pred::Matrix{Float64}
    U_pred::Matrix{Float64}
    cost::Float64
    sqp_iters::Int
end

function _nmpc_step_dyn(ctrl::NMPCController, x, u)
    if ctrl.continuous
        h = ctrl.dt
        f = ctrl.dynamics
        k1 = f(x, u)
        k2 = f(x .+ 0.5 * h .* k1, u)
        k3 = f(x .+ 0.5 * h .* k2, u)
        k4 = f(x .+ h .* k3, u)
        return x .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
    else
        return ctrl.dynamics(x, u)
    end
end

@inline function _box_kkt_converged(
    z::Vector{Float64},
    g::Vector{Float64},
    lb::Vector{Float64},
    ub::Vector{Float64},
    scale::Vector{Float64};
    tol::Float64=1e-8,
)
    @inbounds for i in eachindex(z)
        lbi = lb[i]
        ubi = ub[i]
        lbi == ubi && continue
        zi = z[i]
        gi = g[i]
        w = ubi - lbi
        bd_tol = isfinite(w) ?
            min(1e-12 * max(1.0, abs(lbi), abs(ubi)), 1e-6 * w) :
            1e-12 * max(1.0, abs(zi))
        if (zi <= lbi + bd_tol && gi >= 0.0) || (zi >= ubi - bd_tol && gi <= 0.0)
            continue
        end
        si = scale[i]
        step_est = abs(gi) / (si * si)
        ref_i = isfinite(w) ?
            min(max(1.0, abs(zi)), max(w, 1e-12)) :
            max(1.0, abs(zi))
        if step_est > tol * ref_i
            return false
        end
    end
    return true
end

function _solve_box_qp(
    H::Matrix{Float64},
    g::Vector{Float64},
    lb::Vector{Float64},
    ub::Vector{Float64},
    z0::Vector{Float64};
    max_iters::Int=80,
)
    n = length(g)
    H_sym = 0.5 .* (H .+ transpose(H))
    # Diagonal Jacobi preconditioning preserves box constraints and fixes ill-conditioned Hessians
    diag_max = 0.0
    @inbounds for i in 1:n
        diag_max = max(diag_max, abs(H_sym[i, i]))
    end
    d_floor = max(1e-12 * diag_max, 1e-12)
    scale = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        scale[i] = sqrt(max(H_sym[i, i], d_floor))
    end
    H_s = similar(H_sym)
    g_s = Vector{Float64}(undef, n)
    lb_s = Vector{Float64}(undef, n)
    ub_s = Vector{Float64}(undef, n)
    z = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        si = scale[i]
        g_s[i] = g[i] / si
        lb_s[i] = lb[i] * si
        ub_s[i] = ub[i] * si
        z[i] = clamp(z0[i] * si, lb_s[i], ub_s[i])
        for j in 1:n
            H_s[i, j] = H_sym[i, j] / (si * scale[j])
        end
    end

    # Gershgorin upper bound on λ_max(H_s) for guaranteed Lipschitz step size
    L = 1e-8
    @inbounds for i in 1:n
        row_sum = 0.0
        for j in 1:n
            row_sum += abs(H_s[i, j])
        end
        if row_sum > L
            L = row_sum
        end
    end
    alpha = 1.0 / L

    y = copy(z)
    z_next = similar(z)
    grad = Vector{Float64}(undef, n)
    grad_z = Vector{Float64}(undef, n)
    z_orig = Vector{Float64}(undef, n)
    g_orig = Vector{Float64}(undef, n)
    t_nes = 1.0

    for _ in 1:max_iters
        mul!(grad, H_s, y)
        grad .+= g_s
        @inbounds for i in 1:n
            z_next[i] = clamp(y[i] - alpha * grad[i], lb_s[i], ub_s[i])
        end
        # Check box-width-independent, per-coordinate-scaled KKT residual in original coordinates
        mul!(grad_z, H_s, z_next)
        @inbounds for i in 1:n
            z_orig[i] = clamp(z_next[i] / scale[i], lb[i], ub[i])
            g_orig[i] = (grad_z[i] + g_s[i]) * scale[i]
        end
        if _box_kkt_converged(z_orig, g_orig, lb, ub, scale)
            z .= z_next
            break
        end
        # O'Donoghue-Candes adaptive gradient restart for fast convergence
        restart = 0.0
        @inbounds for i in 1:n
            restart += (y[i] - z_next[i]) * (z_next[i] - z[i])
        end
        if restart > 0.0
            t_nes = 1.0
            y .= z_next
        else
            t_next = 0.5 * (1.0 + sqrt(1.0 + 4.0 * t_nes * t_nes))
            beta = (t_nes - 1.0) / t_next
            @inbounds for i in 1:n
                y[i] = z_next[i] + beta * (z_next[i] - z[i])
            end
            t_nes = t_next
        end
        z .= z_next
    end
    @inbounds for i in 1:n
        z_orig[i] = clamp(z[i] / scale[i], lb[i], ub[i])
    end
    return z_orig
end

function _solve_box_qp_soft(
    H0::Matrix{Float64},
    g0::Vector{Float64},
    S::Matrix{Float64},
    c_vec::Vector{Float64},
    x_min_stk::Vector{Float64},
    x_max_stk::Vector{Float64},
    w::Float64,
    lb::Vector{Float64},
    ub::Vector{Float64},
    z0::Vector{Float64};
    max_iters::Int=80,
)
    # Spectral Projected Gradient (Barzilai-Borwein + Armijo) with diagonal Jacobi
    # preconditioning on exact convex one-sided soft-constrained QP:
    #   J(z) = 0.5 z' H0 z + g0' z + 0.5 w sum_i (max(0, X_i - xmax_i)^2 + max(0, xmin_i - X_i)^2)
    # where X = S z + c_vec.
    H_sym = 0.5 .* (H0 .+ transpose(H0))
    n = length(g0)
    m = length(c_vec)
    z0_c = clamp.(copy(z0), lb, ub)

    # Diagonal Jacobi preconditioning using Hessian diagonal + soft-state curvature
    # on all rows carrying finite state bounds (avoids active-set blindness at z0)
    h_diag = Vector{Float64}(undef, n)
    h_max = 0.0
    @inbounds for i in 1:n
        di = H_sym[i, i]
        for k in 1:m
            if isfinite(x_min_stk[k]) || isfinite(x_max_stk[k])
                di += w * abs2(S[k, i])
            end
        end
        h_diag[i] = di
        h_max = max(h_max, abs(di))
    end
    d_floor = max(1e-12 * h_max, 1e-12)
    scale = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        scale[i] = sqrt(max(h_diag[i], d_floor))
    end

    H_s = Matrix{Float64}(undef, n, n)
    g0_s = Vector{Float64}(undef, n)
    S_s = Matrix{Float64}(undef, m, n)
    lb_s = Vector{Float64}(undef, n)
    ub_s = Vector{Float64}(undef, n)
    z_s = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        si = scale[i]
        g0_s[i] = g0[i] / si
        lb_s[i] = lb[i] * si
        ub_s[i] = ub[i] * si
        z_s[i] = clamp(z0_c[i] * si, lb_s[i], ub_s[i])
        for j in 1:n
            H_s[i, j] = H_sym[i, j] / (si * scale[j])
        end
        for k in 1:m
            S_s[k, i] = S[k, i] / si
        end
    end

    Hz = Vector{Float64}(undef, n)
    X = Vector{Float64}(undef, m)
    viol = Vector{Float64}(undef, m)
    g_s = Vector{Float64}(undef, n)
    g_new_s = Vector{Float64}(undef, n)
    z_try_s = Vector{Float64}(undef, n)
    d_s = Vector{Float64}(undef, n)
    z_orig = Vector{Float64}(undef, n)
    g_orig = Vector{Float64}(undef, n)

    function eval_fg_s!(out_g_s::Vector{Float64}, zv_s::Vector{Float64})
        mul!(Hz, H_s, zv_s)
        obj = 0.5 * dot(zv_s, Hz) + dot(g0_s, zv_s)
        mul!(X, S_s, zv_s)
        X .+= c_vec
        @inbounds for i in 1:m
            xi = X[i]
            if xi < x_min_stk[i]
                vi = xi - x_min_stk[i]
                viol[i] = vi
                obj += 0.5 * w * vi * vi
            elseif xi > x_max_stk[i]
                vi = xi - x_max_stk[i]
                viol[i] = vi
                obj += 0.5 * w * vi * vi
            else
                viol[i] = 0.0
            end
        end
        mul!(out_g_s, transpose(S_s), viol)
        @inbounds for i in 1:n
            out_g_s[i] = Hz[i] + g0_s[i] + w * out_g_s[i]
        end
        return obj
    end

    fval = eval_fg_s!(g_s, z_s)
    @inbounds for i in 1:n
        z_orig[i] = clamp(z_s[i] / scale[i], lb[i], ub[i])
        g_orig[i] = g_s[i] * scale[i]
    end
    _box_kkt_converged(z_orig, g_orig, lb, ub, scale) && return z_orig

    # Estimate initial spectral step from Gershgorin bound of H_s + w * S_s' * S_s (bounded rows only)
    L = 1e-8
    @inbounds for i in 1:n
        rs = 0.0
        for j in 1:n
            rs += abs(H_s[i, j])
        end
        col_norm_sq = 0.0
        for k in 1:m
            if isfinite(x_min_stk[k]) || isfinite(x_max_stk[k])
                col_norm_sq += abs2(S_s[k, i])
            end
        end
        L = max(L, rs + w * col_norm_sq)
    end
    alpha = clamp(1.0 / L, 1e-12, 1e6)

    for _ in 1:max_iters
        @inbounds for i in 1:n
            d_s[i] = clamp(z_s[i] - alpha * g_s[i], lb_s[i], ub_s[i]) - z_s[i]
        end
        gtd = dot(g_s, d_s)
        if gtd >= 0.0
            break
        end
        step = 1.0
        accepted = false
        f_new = fval
        for _ in 1:25
            @inbounds for i in 1:n
                z_try_s[i] = clamp(z_s[i] + step * d_s[i], lb_s[i], ub_s[i])
            end
            f_new = eval_fg_s!(g_new_s, z_try_s)
            if isfinite(f_new) && f_new <= fval + 1e-4 * step * gtd
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || break

        sz = 0.0
        sy = 0.0
        @inbounds for i in 1:n
            si = z_try_s[i] - z_s[i]
            yi = g_new_s[i] - g_s[i]
            sz += si * si
            sy += si * yi
        end
        z_s .= z_try_s
        g_s .= g_new_s
        fval = f_new

        @inbounds for i in 1:n
            z_orig[i] = clamp(z_s[i] / scale[i], lb[i], ub[i])
            g_orig[i] = g_s[i] * scale[i]
        end
        if _box_kkt_converged(z_orig, g_orig, lb, ub, scale)
            break
        end
        if sy > 1e-16
            alpha = clamp(sz / sy, 1e-12, 1e6)
        else
            alpha = clamp(1.0 / max(L, 1e-8), 1e-12, 1e6)
        end
    end
    @inbounds for i in 1:n
        z_orig[i] = clamp(z_s[i] / scale[i], lb[i], ub[i])
    end
    return z_orig
end

function _nmpc_eval_cost(
    ctrl::NMPCController,
    X::AbstractMatrix{Float64},
    U_seq::AbstractVector{Float64},
    X_ref::AbstractMatrix{Float64},
    u_prev::AbstractVector{Float64},
)
    nx, nu, N = ctrl.nx, ctrl.nu, ctrl.horizon
    has_rdu = any(!iszero, ctrl.R_du)
    cost = 0.0
    dx = Vector{Float64}(undef, nx)
    du = Vector{Float64}(undef, nu)
    for k in 1:N
        u_k = @view U_seq[(k - 1) * nu + 1:k * nu]
        @inbounds for i in 1:nx
            dx[i] = X[i, k + 1] - X_ref[i, k + 1]
        end
        Q_k = (k == N) ? ctrl.Qf : ctrl.Q
        cost += 0.5 * (dot(dx, Q_k * dx) + dot(u_k, ctrl.R * u_k))
        if has_rdu
            u_p = (k == 1) ? u_prev : @view(U_seq[(k - 2) * nu + 1:(k - 1) * nu])
            @inbounds for i in 1:nu
                du[i] = u_k[i] - u_p[i]
            end
            cost += 0.5 * dot(du, ctrl.R_du * du)
        end
        if ctrl.state_penalty > 0.0
            @inbounds for i in 1:nx
                xv = X[i, k + 1]
                if xv < ctrl.x_min[i]
                    viol = xv - ctrl.x_min[i]
                    cost += 0.5 * ctrl.state_penalty * viol * viol
                elseif xv > ctrl.x_max[i]
                    viol = xv - ctrl.x_max[i]
                    cost += 0.5 * ctrl.state_penalty * viol * viol
                end
            end
        end
    end
    return cost
end

function _nmpc_rollout!(
    ctrl::NMPCController,
    X::Matrix{Float64},
    x0::AbstractVector{Float64},
    U_seq::AbstractVector{Float64},
)
    nu, N = ctrl.nu, ctrl.horizon
    X[:, 1] .= x0
    for k in 1:N
        u_k = @view U_seq[(k - 1) * nu + 1:k * nu]
        X[:, k + 1] .= _nmpc_step_dyn(ctrl, @view(X[:, k]), u_k)
    end
    return X
end

"""
    step_nmpc!(ctrl::NMPCController, x_curr::AbstractVector, x_ref::AbstractVector;
               u_prev=zeros(ctrl.nu), x_ref_seq=nothing) -> NMPCResult

Compute the constrained NMPC control input `u_0` at current state `x_curr` tracking
target `x_ref` (or horizon reference matrix `x_ref_seq` of size `nx × (N+1)`).
Updates `ctrl.U_warm` in place for real-time warm-starting on the next step.
"""
function step_nmpc!(
    ctrl::NMPCController,
    x_curr::AbstractVector{<:Real},
    x_ref::AbstractVector{<:Real};
    u_prev::AbstractVector{<:Real}=zeros(ctrl.nu),
    x_ref_seq::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
)
    nx, nu, N = ctrl.nx, ctrl.nu, ctrl.horizon
    length(x_curr) == nx || throw(DimensionMismatch("x_curr length must be $nx"))
    length(x_ref) == nx || throw(DimensionMismatch("x_ref length must be $nx"))
    length(u_prev) == nu || throw(DimensionMismatch("u_prev length must be $nu"))
    if x_ref_seq !== nothing
        size(x_ref_seq) == (nx, N + 1) || throw(DimensionMismatch("x_ref_seq size must be ($nx, $(N + 1))"))
    end

    x0 = Float64.(x_curr)
    u_p = Float64.(u_prev)
    X_ref = if x_ref_seq !== nothing
        Matrix{Float64}(x_ref_seq)
    else
        repeat(Float64.(x_ref), 1, N + 1)
    end

    lb = ctrl.lb_stk
    ub = ctrl.ub_stk
    x_min_stk = ctrl.x_min_stk
    x_max_stk = ctrl.x_max_stk
    Q_blk = ctrl.Q_blk
    R_blk = ctrl.R_blk
    has_rdu = ctrl.has_rdu
    has_soft_state = ctrl.has_soft_state

    U_reset = [clamp(0.0, ctrl.u_min[(i - 1) % nu + 1], ctrl.u_max[(i - 1) % nu + 1]) for i in 1:(N * nu)]
    U_seq = copy(ctrl.U_warm)
    if !all(isfinite, U_seq)
        U_seq .= U_reset
        ctrl.U_warm .= U_reset
    else
        U_seq .= clamp.(U_seq, lb, ub)
    end

    X_nom = Matrix{Float64}(undef, nx, N + 1)
    X_try = Matrix{Float64}(undef, nx, N + 1)
    A_list = Vector{Matrix{Float64}}(undef, N)
    B_list = Vector{Matrix{Float64}}(undef, N)
    S = zeros(N * nx, N * nu)
    c_vec = Vector{Float64}(undef, N * nx)
    x_ref_stk = Vector{Float64}(undef, N * nx)

    for k in 1:N
        x_ref_stk[(k - 1) * nx + 1:k * nx] .= @view X_ref[:, k + 1]
    end

    # Self-heal U_warm if the warm-start trajectory already produces Inf/NaN
    _nmpc_rollout!(ctrl, X_nom, x0, U_seq)
    c_init = _nmpc_eval_cost(ctrl, X_nom, U_seq, X_ref, u_p)
    if !all(isfinite, X_nom) || !isfinite(c_init)
        U_seq .= U_reset
        ctrl.U_warm .= U_reset
    end

    # Pre-allocated Jacobian buffer for single-pass value + Jacobian evaluation
    z_buf = Vector{Float64}(undef, nx + nu)
    y_buf = Vector{Float64}(undef, nx)
    jres = ForwardDiff.DiffResults.JacobianResult(y_buf, z_buf)
    dyn_z = z -> _nmpc_step_dyn(ctrl, @view(z[1:nx]), @view(z[nx + 1:end]))

    sqp_executed = 0
    for _ in 1:ctrl.sqp_iters
        sqp_executed += 1
        X_nom[:, 1] .= x0
        for k in 1:N
            u_k = @view U_seq[(k - 1) * nu + 1:k * nu]
            x_k = @view X_nom[:, k]
            z_buf[1:nx] .= x_k
            z_buf[nx + 1:end] .= u_k
            ForwardDiff.jacobian!(jres, dyn_z, z_buf)
            X_nom[:, k + 1] .= ForwardDiff.DiffResults.value(jres)
            J_xu = ForwardDiff.DiffResults.jacobian(jres)
            A_list[k] = J_xu[:, 1:nx]
            B_list[k] = J_xu[:, nx + 1:end]
        end

        if !all(isfinite, X_nom)
            U_seq .= U_reset
            ctrl.U_warm .= U_reset
            break
        end

        # Condensed sensitivity matrix S: X_stk(U) = S * U + c_vec
        fill!(S, 0.0)
        for j in 1:N
            Phi = B_list[j]
            S[(j - 1) * nx + 1:j * nx, (j - 1) * nu + 1:j * nu] .= Phi
            for i in (j + 1):N
                Phi = A_list[i] * Phi
                S[(i - 1) * nx + 1:i * nx, (j - 1) * nu + 1:j * nu] .= Phi
            end
        end

        X_nom_stk = vec(@view X_nom[:, 2:N + 1])
        c_vec .= X_nom_stk .- S * U_seq

        err_c = c_vec .- x_ref_stk
        StQ = transpose(S) * Q_blk
        H = StQ * S + R_blk
        g = StQ * err_c
        if has_rdu
            H .+= ctrl.H_rdu
            g .-= ctrl.DtR_du_first * u_p
        end

        if !all(isfinite, H) || !all(isfinite, g)
            U_seq .= U_reset
            ctrl.U_warm .= U_reset
            break
        end

        # Solve exact one-sided soft-constrained box QP when state bounds are active
        U_cand = if has_soft_state
            _solve_box_qp_soft(H, g, S, c_vec, x_min_stk, x_max_stk, ctrl.state_penalty, lb, ub, U_seq; max_iters=ctrl.qp_iters)
        else
            _solve_box_qp(H, g, lb, ub, U_seq; max_iters=ctrl.qp_iters)
        end

        # Backtracking line search on true nonlinear objective; never overwrite U_seq on rejection
        cost_curr = _nmpc_eval_cost(ctrl, X_nom, U_seq, X_ref, u_p)
        accepted = false
        step_ls = 1.0
        for _ in 1:10
            U_try = U_seq .+ step_ls .* (U_cand .- U_seq)
            _nmpc_rollout!(ctrl, X_try, x0, U_try)
            cost_try = _nmpc_eval_cost(ctrl, X_try, U_try, X_ref, u_p)
            if isfinite(cost_try) && (!isfinite(cost_curr) || cost_try <= cost_curr + 1e-9 * max(cost_curr, 1.0))
                U_seq = U_try
                accepted = true
                break
            end
            step_ls *= 0.5
        end
        if !accepted
            break
        end
    end

    # Final rollout & exact objective evaluation at optimal U_seq (self-heal if invalid)
    _nmpc_rollout!(ctrl, X_nom, x0, U_seq)
    cost = _nmpc_eval_cost(ctrl, X_nom, U_seq, X_ref, u_p)
    if !isfinite(cost) || !all(isfinite, X_nom) || !all(isfinite, U_seq)
        U_seq .= U_reset
        ctrl.U_warm .= U_reset
        _nmpc_rollout!(ctrl, X_nom, x0, U_seq)
        cost = _nmpc_eval_cost(ctrl, X_nom, U_seq, X_ref, u_p)
    else
        # Shift warm start for next step
        if N > 1
            ctrl.U_warm[1:(N - 1) * nu] .= U_seq[nu + 1:end]
        end
        ctrl.U_warm[(N - 1) * nu + 1:end] .= U_seq[(N - 1) * nu + 1:end]
    end

    return NMPCResult(copy(U_seq[1:nu]), X_nom, reshape(U_seq, nu, N), cost, sqp_executed)
end
