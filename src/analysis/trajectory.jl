# Direct-Collocation Trajectory Optimization Interface (Fuel-Optimal, Time-Optimal & Obstacle Avoidance)
# Uses trapezoidal collocation, exact ForwardDiff gradients, Augmented Lagrangian penalties,
# and projected L-BFGS with Armijo backtracking (zero heavy external solver dependencies).

"""
    SphericalObstacle{T<:Real}

3D (or 2D with `z = 0`) spherical keep-out zone for trajectory optimization:
- `center`: obstacle center `[N, E, D]` [m]
- `radius`: physical obstacle radius [m]
- `margin`: additional safety clearance [m] (default `0.0`)
"""
struct SphericalObstacle{T<:Real}
    center::Vec3{T}
    radius::T
    margin::T
end

function SphericalObstacle(center::AbstractVector, radius::Real; margin::Real=0.0)
    radius > 0 || throw(ArgumentError("radius must be positive"))
    margin >= 0 || throw(ArgumentError("margin must be >= 0"))
    T = float(promote_type(eltype(center), typeof(radius), typeof(margin)))
    c = length(center) == 2 ? Vec3{T}(center[1], center[2], zero(T)) : Vec3{T}(center[1], center[2], center[3])
    return SphericalObstacle{T}(c, T(radius), T(margin))
end

"""
    TrajectoryOptProblem

Direct trapezoidal-collocation trajectory optimization problem:
- `dynamics`: `(x, u, t) -> x_dot` (AD-compatible)
- `x0`, `xf`: initial and target state vectors
- `n_nodes`: number of collocation nodes (`>= 4`)
- `tf_init`: initial (or fixed) terminal time [s]
- `free_final_time`: if `true`, terminal time `tf ∈ [tf_min, tf_max]` is an optimization variable
- `tf_min`, `tf_max`: terminal time bounds [s]
- `u_min`, `u_max`: control box bounds
- `running_cost`: `(x, u, t) -> Real` integrand (default quadratic control effort `0.5 * sum(abs2, u)`)
- `time_weight`: weight on terminal time `tf` (set `> 0` with `free_final_time=true` for time-optimal)
- `obstacles`: vector of `SphericalObstacle`
- `pos_indices`: indices of position coordinates in `x` (default `(1, 2, 3)`)
"""
struct TrajectoryOptProblem{F,C,T<:Real}
    dynamics::F
    running_cost::C
    x0::Vector{T}
    xf::Vector{T}
    n_nodes::Int
    tf_init::T
    free_final_time::Bool
    tf_min::T
    tf_max::T
    u_min::Vector{T}
    u_max::Vector{T}
    time_weight::T
    obstacles::Vector{SphericalObstacle{T}}
    pos_indices::Tuple{Int,Vararg{Int}}
end

function TrajectoryOptProblem(;
    dynamics,
    x0::AbstractVector{<:Real},
    xf::AbstractVector{<:Real},
    u_min::AbstractVector{<:Real},
    u_max::AbstractVector{<:Real},
    n_nodes::Int=21,
    tf::Real=10.0,
    free_final_time::Bool=false,
    tf_min::Real=0.5,
    tf_max::Real=100.0,
    running_cost=(x, u, t) -> 0.5 * sum(abs2, u),
    time_weight::Real=0.0,
    obstacles::AbstractVector{<:SphericalObstacle}=SphericalObstacle{Float64}[],
    pos_indices::Tuple{Int,Vararg{Int}}=(1, 2, 3),
)
    n_nodes >= 4 || throw(ArgumentError("n_nodes must be >= 4"))
    length(x0) == length(xf) || throw(DimensionMismatch("x0 and xf must have equal length"))
    length(u_min) == length(u_max) || throw(DimensionMismatch("u_min and u_max must have equal length"))
    tf > 0 || throw(ArgumentError("tf must be > 0"))

    T = Float64
    obs_typed = [SphericalObstacle{T}(Vec3{T}(o.center), T(o.radius), T(o.margin)) for o in obstacles]
    return TrajectoryOptProblem(
        dynamics, running_cost,
        Vector{T}(x0), Vector{T}(xf),
        n_nodes, T(tf), free_final_time, T(tf_min), T(tf_max),
        Vector{T}(u_min), Vector{T}(u_max), T(time_weight),
        obs_typed, pos_indices,
    )
end

"""
    TrajectoryOptResult{T<:Real}

Solution of `solve_trajectory_opt`:
- `times`: collocation time grid (`length == n_nodes`)
- `states`: `nx × n_nodes` state trajectory matrix
- `controls`: `nu × n_nodes` control trajectory matrix
- `tf`: terminal time [s]
- `cost`: integral running cost + time cost (excluding penalties)
- `defect_norm`: Euclidean norm of trapezoidal collocation defects
- `terminal_error`: `norm(states[:, end] - xf)`
- `min_obstacle_clearance`: minimum signed distance to all obstacle surfaces (`Inf` if none)
- `iterations`: total inner iterations
- `converged`: whether defect and terminal tolerances were satisfied
"""
struct TrajectoryOptResult{T<:Real}
    times::Vector{T}
    states::Matrix{T}
    controls::Matrix{T}
    tf::T
    cost::T
    defect_norm::T
    terminal_error::T
    min_obstacle_clearance::T
    iterations::Int
    converged::Bool
end

# Projected L-BFGS minimizer for smooth box-constrained objectives with ForwardDiff gradients
function _projected_lbfgs(
    f,
    z0::Vector{Float64},
    lb::Vector{Float64},
    ub::Vector{Float64};
    max_iters::Int=120,
    gtol::Float64=1e-6,
    m_hist::Int=10,
)
    z = clamp.(z0, lb, ub)
    n = length(z)
    fval = f(z)
    g = ForwardDiff.gradient(f, z)

    S = Vector{Vector{Float64}}()
    Y = Vector{Vector{Float64}}()
    rhos = Float64[]
    iters = 0

    for _ in 1:max_iters
        # Projected gradient norm check
        pg = z .- clamp.(z .- g, lb, ub)
        if norm(pg) <= gtol
            break
        end
        iters += 1

        # Active-set mask for box constraints
        active = [(z[i] <= lb[i] + 1e-12 && g[i] > 0.0) || (z[i] >= ub[i] - 1e-12 && g[i] < 0.0) for i in 1:n]

        # Projected two-loop L-BFGS direction on free variables
        q = [active[i] ? 0.0 : g[i] for i in 1:n]
        k = length(S)
        alphas = Vector{Float64}(undef, k)
        for i in k:-1:1
            alphas[i] = rhos[i] * dot(S[i], q)
            q .-= alphas[i] .* Y[i]
        end
        gamma_scale = k > 0 ? dot(S[end], Y[end]) / max(dot(Y[end], Y[end]), 1e-16) : 1.0
        r = gamma_scale .* q
        for i in 1:k
            beta = rhos[i] * dot(Y[i], r)
            r .+= S[i] .* (alphas[i] - beta)
        end
        d = [active[i] ? 0.0 : -r[i] for i in 1:n]

        # Fallback to projected negative gradient if not a descent direction
        if dot(d, g) >= 0.0
            d = [active[i] ? 0.0 : -g[i] for i in 1:n]
            empty!(S); empty!(Y); empty!(rhos)
        end

        # Projected Armijo backtracking
        step = 1.0
        z_new = copy(z)
        f_new = fval
        accepted = false
        for _ in 1:25
            @. z_new = clamp(z + step * d, lb, ub)
            dz = z_new .- z
            gtdz = dot(g, dz)
            f_new = f(z_new)
            if gtdz < 0.0 && isfinite(f_new) && f_new <= fval + 1e-4 * gtdz
                accepted = true
                break
            end
            step *= 0.5
        end
        if !accepted
            # Armijo backtracking along projected steepest descent
            d_sd = [active[i] ? 0.0 : -g[i] for i in 1:n]
            empty!(S); empty!(Y); empty!(rhos)
            step = 1.0 / max(norm(d_sd), 1.0)
            for _ in 1:20
                @. z_new = clamp(z + step * d_sd, lb, ub)
                dz = z_new .- z
                gtdz = dot(g, dz)
                f_new = f(z_new)
                if gtdz < 0.0 && isfinite(f_new) && f_new <= fval + 1e-4 * gtdz
                    accepted = true
                    break
                end
                step *= 0.5
            end
            if !accepted
                break
            end
        end

        g_new = ForwardDiff.gradient(f, z_new)
        s_vec = z_new .- z
        y_vec = g_new .- g
        sy = dot(s_vec, y_vec)
        if sy > 1e-12 * norm(s_vec) * norm(y_vec)
            if length(S) == m_hist
                popfirst!(S); popfirst!(Y); popfirst!(rhos)
            end
            push!(S, s_vec)
            push!(Y, y_vec)
            push!(rhos, 1.0 / sy)
        end

        z = z_new
        fval = f_new
        g = g_new
    end

    return z, fval, iters
end

"""
    solve_trajectory_opt(prob::TrajectoryOptProblem;
                         n_outer::Int=5, inner_iters::Int=100,
                         rho_init::Real=10.0, rho_scale::Real=5.0,
                         defect_tol::Real=1e-3, terminal_tol::Real=1e-2) -> TrajectoryOptResult

Solve `prob` via trapezoidal direct collocation with progressive Augmented Lagrangian
penalty tightening and exact `ForwardDiff` L-BFGS inner solves.
"""
function solve_trajectory_opt(
    prob::TrajectoryOptProblem;
    n_outer::Int=5,
    inner_iters::Int=100,
    rho_init::Real=10.0,
    rho_scale::Real=5.0,
    defect_tol::Real=1e-3,
    terminal_tol::Real=1e-2,
)
    nx = length(prob.x0)
    nu = length(prob.u_min)
    N = prob.n_nodes
    n_x_vars = nx * (N - 1) # x_2 .. x_N (x_1 = x0 fixed)
    n_u_vars = nu * N
    n_vars = n_x_vars + n_u_vars + (prob.free_final_time ? 1 : 0)

    # Linear interpolation initial guess for states, midpoint control guess
    z = Vector{Float64}(undef, n_vars)
    lb = fill(-Inf, n_vars)
    ub = fill(Inf, n_vars)

    for k in 2:N
        α = (k - 1) / (N - 1)
        idx = (k - 2) * nx
        for i in 1:nx
            z[idx + i] = (1 - α) * prob.x0[i] + α * prob.xf[i]
        end
    end
    u_mid = 0.5 .* (prob.u_min .+ prob.u_max)
    for k in 1:N
        idx = n_x_vars + (k - 1) * nu
        for i in 1:nu
            z[idx + i] = u_mid[i]
            lb[idx + i] = prob.u_min[i]
            ub[idx + i] = prob.u_max[i]
        end
    end
    if prob.free_final_time
        z[end] = prob.tf_init
        lb[end] = prob.tf_min
        ub[end] = prob.tf_max
    end

    function unpack(zv::AbstractVector{T}) where {T}
        tf_val = prob.free_final_time ? zv[end] : T(prob.tf_init)
        X = Matrix{T}(undef, nx, N)
        @inbounds for i in 1:nx
            X[i, 1] = T(prob.x0[i])
        end
        @inbounds for k in 2:N
            idx = (k - 2) * nx
            for i in 1:nx
                X[i, k] = zv[idx + i]
            end
        end
        U = Matrix{T}(undef, nu, N)
        @inbounds for k in 1:N
            idx = n_x_vars + (k - 1) * nu
            for i in 1:nu
                U[i, k] = zv[idx + i]
            end
        end
        return X, U, tf_val
    end

    n_def = nx * (N - 1)
    n_obs = length(prob.obstacles)
    n_obs_pts = 2 * N - 2  # nodes k=2..N and midpoints (k, k+1) for k=1..N-1
    n_obs_con = n_obs * n_obs_pts

    # Evaluate physical cost and constraint vectors (defects, terminal error, obstacle violations)
    function eval_constraints(zv::AbstractVector{T}) where {T}
        X, U, tf_val = unpack(zv)
        dt = tf_val / T(N - 1)

        f_prev = prob.dynamics(@view(X[:, 1]), @view(U[:, 1]), zero(T))
        L_prev = prob.running_cost(@view(X[:, 1]), @view(U[:, 1]), zero(T))

        cost = prob.time_weight * tf_val
        def_vec = Vector{T}(undef, n_def)

        for k in 1:(N - 1)
            t_next = dt * T(k)
            xk = @view X[:, k]
            xk1 = @view X[:, k + 1]
            uk1 = @view U[:, k + 1]
            f_next = prob.dynamics(xk1, uk1, t_next)
            L_next = prob.running_cost(xk1, uk1, t_next)

            cost += T(0.5) * dt * (L_prev + L_next)
            base = (k - 1) * nx
            for i in 1:nx
                def_vec[base + i] = xk1[i] - xk[i] - T(0.5) * dt * (f_prev[i] + f_next[i])
            end
            f_prev = f_next
            L_prev = L_next
        end

        term_vec = Vector{T}(undef, nx)
        for i in 1:nx
            term_vec[i] = X[i, N] - T(prob.xf[i])
        end

        obs_vec = Vector{T}(undef, n_obs_con)
        if n_obs > 0
            pidx = prob.pos_indices
            oc = 0
            for k in 2:N
                px = X[pidx[1], k]
                py = length(pidx) >= 2 ? X[pidx[2], k] : zero(T)
                pz = length(pidx) >= 3 ? X[pidx[3], k] : zero(T)
                for obs in prob.obstacles
                    oc += 1
                    dx = px - T(obs.center[1])
                    dy = py - T(obs.center[2])
                    dz = pz - T(obs.center[3])
                    dist = sqrt(dx * dx + dy * dy + dz * dz + T(1e-12))
                    obs_vec[oc] = T(obs.radius + obs.margin) - dist
                end
            end
            for k in 1:(N - 1)
                px = T(0.5) * (X[pidx[1], k] + X[pidx[1], k + 1])
                py = length(pidx) >= 2 ? T(0.5) * (X[pidx[2], k] + X[pidx[2], k + 1]) : zero(T)
                pz = length(pidx) >= 3 ? T(0.5) * (X[pidx[3], k] + X[pidx[3], k + 1]) : zero(T)
                for obs in prob.obstacles
                    oc += 1
                    dx = px - T(obs.center[1])
                    dy = py - T(obs.center[2])
                    dz = pz - T(obs.center[3])
                    dist = sqrt(dx * dx + dy * dy + dz * dz + T(1e-12))
                    obs_vec[oc] = T(obs.radius + obs.margin) - dist
                end
            end
        end

        return cost, def_vec, term_vec, obs_vec
    end

    # Augmented Lagrangian multipliers
    λ_def = zeros(Float64, n_def)
    λ_term = zeros(Float64, nx)
    λ_obs = zeros(Float64, n_obs_con)

    rho = Float64(rho_init)
    total_iters = 0
    for _ in 1:n_outer
        rho_term = 2.0 * rho
        rho_obs = 5.0 * rho
        aug_obj(zv) = begin
            c, dv, tv, ov = eval_constraints(zv)
            T = eltype(zv)
            al = c
            for i in eachindex(dv)
                al += T(λ_def[i]) * dv[i] + T(0.5 * rho) * dv[i] * dv[i]
            end
            for i in eachindex(tv)
                al += T(λ_term[i]) * tv[i] + T(0.5 * rho_term) * tv[i] * tv[i]
            end
            for i in eachindex(ov)
                shifted = T(λ_obs[i]) + T(rho_obs) * ov[i]
                if shifted > zero(T)
                    al += (shifted * shifted - T(λ_obs[i] * λ_obs[i])) / T(2.0 * rho_obs)
                else
                    al -= T(λ_obs[i] * λ_obs[i]) / T(2.0 * rho_obs)
                end
            end
            return al
        end
        z, _, it = _projected_lbfgs(aug_obj, z, lb, ub; max_iters=inner_iters, gtol=1e-6)
        total_iters += it

        _, dv, tv, ov = eval_constraints(z)
        # Dual ascent multiplier updates
        @. λ_def = λ_def + rho * dv
        @. λ_term = λ_term + rho_term * tv
        for i in eachindex(ov)
            λ_obs[i] = max(0.0, λ_obs[i] + rho_obs * ov[i])
        end

        max_obs_viol = isempty(ov) ? 0.0 : maximum(x -> max(0.0, x), ov)
        # Align early-exit obstacle check with final `conv` criterion (strictly no penetration)
        obs_ok = isempty(ov) || (max_obs_viol <= 0.0)
        if !obs_ok && n_obs > 0
            X_chk, _, _ = unpack(z)
            pidx = prob.pos_indices
            min_clr_chk = Inf
            min_margin_chk = Inf
            for k in 1:N
                px = X_chk[pidx[1], k]
                py = length(pidx) >= 2 ? X_chk[pidx[2], k] : 0.0
                pz = length(pidx) >= 3 ? X_chk[pidx[3], k] : 0.0
                for obs in prob.obstacles
                    dist = sqrt((px - obs.center[1])^2 + (py - obs.center[2])^2 + (pz - obs.center[3])^2)
                    min_clr_chk = min(min_clr_chk, dist - obs.radius)
                    min_margin_chk = min(min_margin_chk, dist - (obs.radius + obs.margin))
                end
            end
            for k in 1:(N - 1)
                px = 0.5 * (X_chk[pidx[1], k] + X_chk[pidx[1], k + 1])
                py = length(pidx) >= 2 ? 0.5 * (X_chk[pidx[2], k] + X_chk[pidx[2], k + 1]) : 0.0
                pz = length(pidx) >= 3 ? 0.5 * (X_chk[pidx[3], k] + X_chk[pidx[3], k + 1]) : 0.0
                for obs in prob.obstacles
                    dist = sqrt((px - obs.center[1])^2 + (py - obs.center[2])^2 + (pz - obs.center[3])^2)
                    min_clr_chk = min(min_clr_chk, dist - obs.radius)
                    min_margin_chk = min(min_margin_chk, dist - (obs.radius + obs.margin))
                end
            end
            obs_ok = (min_clr_chk >= 0.0 && min_margin_chk >= -1e-3)
        end
        if norm(dv) <= defect_tol && norm(tv) <= terminal_tol && obs_ok
            break
        end
        rho = min(rho * Float64(rho_scale), 1e8)
    end

    X_opt, U_opt, tf_opt = unpack(z)
    times = collect(range(0.0, tf_opt; length=N))
    cost_opt, dv_opt, tv_opt, _ = eval_constraints(z)
    defect_norm = norm(dv_opt)
    term_err = norm(tv_opt)

    min_clr = Inf
    min_margin_clr = Inf
    if n_obs > 0
        pidx = prob.pos_indices
        for k in 1:N
            px = X_opt[pidx[1], k]
            py = length(pidx) >= 2 ? X_opt[pidx[2], k] : 0.0
            pz = length(pidx) >= 3 ? X_opt[pidx[3], k] : 0.0
            for obs in prob.obstacles
                dist = sqrt((px - obs.center[1])^2 + (py - obs.center[2])^2 + (pz - obs.center[3])^2)
                min_clr = min(min_clr, dist - obs.radius)
                min_margin_clr = min(min_margin_clr, dist - (obs.radius + obs.margin))
            end
        end
        for k in 1:(N - 1)
            px = 0.5 * (X_opt[pidx[1], k] + X_opt[pidx[1], k + 1])
            py = length(pidx) >= 2 ? 0.5 * (X_opt[pidx[2], k] + X_opt[pidx[2], k + 1]) : 0.0
            pz = length(pidx) >= 3 ? 0.5 * (X_opt[pidx[3], k] + X_opt[pidx[3], k + 1]) : 0.0
            for obs in prob.obstacles
                dist = sqrt((px - obs.center[1])^2 + (py - obs.center[2])^2 + (pz - obs.center[3])^2)
                min_clr = min(min_clr, dist - obs.radius)
                min_margin_clr = min(min_margin_clr, dist - (obs.radius + obs.margin))
            end
        end
    end

    conv = (defect_norm <= defect_tol) && (term_err <= terminal_tol) &&
           (isempty(prob.obstacles) || (min_clr >= 0.0 && min_margin_clr >= -1e-3))
    return TrajectoryOptResult{Float64}(
        times, X_opt, U_opt, tf_opt, cost_opt,
        defect_norm, term_err, min_clr, total_iters, conv,
    )
end
