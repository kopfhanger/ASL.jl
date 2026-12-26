# Control Allocation & Actuator Fault Tolerance (Weighted Pinv + Bounded QP + Jam/LOE)

"""
    ControlAllocationResult

Result of control allocation `B * u ≈ v_cmd` subject to actuator bounds and faults:
- `u`: allocated actuator command vector
- `v_achieved`: achieved virtual control vector `B * u`
- `residual`: `norm(B * u - v_cmd)`
- `saturated`: indices of actuators hitting min/max bounds
"""
struct ControlAllocationResult
    u::Vector{Float64}
    v_achieved::Vector{Float64}
    residual::Float64
    saturated::Vector{Int}
end

"""
    allocate_weighted_pinv(B::AbstractMatrix, v_cmd::AbstractVector;
                           W_u=I, u_min=nothing, u_max=nothing,
                           effectiveness=nothing) -> ControlAllocationResult

Weighted Moore-Penrose pseudoinverse control allocation ``u = W_u^{-1} B^T (B W_u^{-1} B^T)^{-1} v_{\\text{cmd}}``
with optional actuator effectiveness scaling and post-clipping.
"""
function allocate_weighted_pinv(
    B::AbstractMatrix{<:Real},
    v_cmd::AbstractVector{<:Real};
    W_u=I,
    u_min::Union{Nothing,AbstractVector{<:Real}}=nothing,
    u_max::Union{Nothing,AbstractVector{<:Real}}=nothing,
    effectiveness::Union{Nothing,AbstractVector{<:Real}}=nothing,
)
    Bf = Float64.(B)
    m, n = size(Bf)
    length(v_cmd) == m || throw(DimensionMismatch("v_cmd length $(length(v_cmd)) != rows(B) $m"))
    if effectiveness !== nothing
        length(effectiveness) == n || throw(DimensionMismatch("effectiveness length $(length(effectiveness)) != cols(B) $n"))
    end
    if u_min !== nothing
        length(u_min) == n || throw(DimensionMismatch("u_min length $(length(u_min)) != cols(B) $n"))
    end
    if u_max !== nothing
        length(u_max) == n || throw(DimensionMismatch("u_max length $(length(u_max)) != cols(B) $n"))
    end
    if u_min !== nothing && u_max !== nothing
        all(i -> u_min[i] <= u_max[i], 1:n) || throw(ArgumentError("u_min must be <= u_max elementwise"))
    end

    eff = effectiveness === nothing ? ones(n) : Float64.(effectiveness)
    Beff = Bf * Diagonal(eff)

    Wu_mat = W_u isa UniformScaling ? Matrix{Float64}(W_u, n, n) : Matrix{Float64}(W_u)
    size(Wu_mat) == (n, n) || throw(DimensionMismatch("W_u must be $(n)×$(n)"))
    if W_u isa UniformScaling
        Float64(W_u.λ) > 0.0 || throw(ArgumentError("W_u must be positive definite, got $W_u"))
        inv_sqrt_λ = inv(sqrt(Float64(W_u.λ)))
        B_w = inv_sqrt_λ .* Beff
    else
        F_wu = cholesky(Symmetric(0.5 .* (Wu_mat .+ transpose(Wu_mat))); check=false)
        issuccess(F_wu) || throw(ArgumentError("W_u must be symmetric positive definite"))
        B_w = Beff / F_wu.U
    end
    # Row-equilibrate B_w so anisotropic virtual-control channels do not drown weak axes
    inv_r = Vector{Float64}(undef, m)
    @inbounds for i in 1:m
        ri = norm(@view(B_w[i, :]))
        inv_r[i] = ri > 0.0 ? inv(ri) : 0.0
    end
    B_hat = Diagonal(inv_r) * B_w
    v_hat = inv_r .* Float64.(v_cmd)
    G_hat = B_hat * transpose(B_hat)
    g_scale = opnorm(G_hat, Inf)
    reg = g_scale > 0.0 ? 1e-12 * g_scale : 1e-12
    u_tilde = transpose(B_hat) * ((G_hat + reg * Matrix{Float64}(I, m, m)) \ v_hat)
    u = W_u isa UniformScaling ? (inv_sqrt_λ .* u_tilde) : (F_wu.U \ u_tilde)

    sat = Int[]
    if u_min !== nothing || u_max !== nothing
        for i in 1:n
            hit = false
            if u_min !== nothing && u[i] <= u_min[i]
                u[i] = Float64(u_min[i])
                hit = true
            end
            if u_max !== nothing && u[i] >= u_max[i]
                u[i] = Float64(u_max[i])
                hit = true
            end
            hit && push!(sat, i)
        end
    end
    v_ach = Beff * u
    return ControlAllocationResult(u, v_ach, norm(v_ach .- Float64.(v_cmd)), sat)
end

"""
    allocate_bounded_ls(B::AbstractMatrix, v_cmd::AbstractVector;
                        u_min, u_max, W_v=I, W_u=1e-4*I, u_pref=zeros(size(B, 2)),
                        jammed_mask=falses(size(B, 2)), jammed_val=zeros(size(B, 2)),
                        effectiveness=ones(size(B, 2)), max_iters=80, tol=1e-8)
        -> ControlAllocationResult

Bounded quadratic-programming control allocation solved via exact primal active-set QP:
minimizing ``\\frac{1}{2} \\| B_{\\text{eff}} u - v_{\\text{cmd}} \\|_{W_v}^2 + \\frac{1}{2} \\| u - u_{\\text{pref}} \\|_{W_u}^2``
subject to ``u_{\\min} \\le u \\le u_{\\max}`` and jammed effector constraints ``u[j] = u_{\\text{jam}}[j]``.
Scale-invariant and insensitive to ill-conditioning (e.g. ``B \\sim 10^3, W_u = 10^{-4} I``).
"""
function allocate_bounded_ls(
    B::AbstractMatrix{<:Real},
    v_cmd::AbstractVector{<:Real};
    u_min::AbstractVector{<:Real},
    u_max::AbstractVector{<:Real},
    W_v=I,
    W_u=1e-4 * I,
    u_pref::AbstractVector{<:Real}=zeros(size(B, 2)),
    jammed_mask::AbstractVector{Bool}=falses(size(B, 2)),
    jammed_val::AbstractVector{<:Real}=zeros(size(B, 2)),
    effectiveness::AbstractVector{<:Real}=ones(size(B, 2)),
    max_iters::Int=80,
    tol::Real=1e-8,
)
    Bf = Float64.(B)
    m, n = size(Bf)
    length(v_cmd) == m || throw(DimensionMismatch("v_cmd length $(length(v_cmd)) != rows(B) $m"))
    length(u_min) == n || throw(DimensionMismatch("u_min length $(length(u_min)) != cols(B) $n"))
    length(u_max) == n || throw(DimensionMismatch("u_max length $(length(u_max)) != cols(B) $n"))
    length(u_pref) == n || throw(DimensionMismatch("u_pref length $(length(u_pref)) != cols(B) $n"))
    length(jammed_mask) == n || throw(DimensionMismatch("jammed_mask length $(length(jammed_mask)) != cols(B) $n"))
    length(jammed_val) == n || throw(DimensionMismatch("jammed_val length $(length(jammed_val)) != cols(B) $n"))
    length(effectiveness) == n || throw(DimensionMismatch("effectiveness length $(length(effectiveness)) != cols(B) $n"))
    all(i -> u_min[i] <= u_max[i], 1:n) || throw(ArgumentError("u_min must be <= u_max elementwise"))
    max_iters >= 1 || throw(ArgumentError("max_iters must be >= 1, got $max_iters"))
    tol > 0 || throw(ArgumentError("tol must be positive, got $tol"))

    Beff = Bf * Diagonal(Float64.(effectiveness))
    vc = Float64.(v_cmd)
    lb = Float64.(u_min)
    ub = Float64.(u_max)
    for i in 1:n
        if jammed_mask[i]
            lb[i] = Float64(jammed_val[i])
            ub[i] = Float64(jammed_val[i])
        end
    end

    Wv = if W_v isa UniformScaling
        Float64(W_v.λ) >= 0.0 || throw(ArgumentError("W_v must be positive semidefinite, got $W_v"))
        Matrix{Float64}(W_v, m, m)
    else
        Wm = Matrix{Float64}(W_v)
        size(Wm) == (m, m) || throw(DimensionMismatch("W_v must be $(m)×$(m)"))
        w_scale = max(1.0, opnorm(Wm, Inf))
        norm(Wm .- transpose(Wm), Inf) <= 1e-10 * w_scale || throw(ArgumentError("W_v must be symmetric"))
        Ws = 0.5 .* (Wm .+ transpose(Wm))
        eigmin(Symmetric(Ws)) >= -1e-12 * w_scale || throw(ArgumentError("W_v must be symmetric positive semidefinite"))
        Ws
    end
    Wu = if W_u isa UniformScaling
        Float64(W_u.λ) >= 0.0 || throw(ArgumentError("W_u must be positive semidefinite, got $W_u"))
        Matrix{Float64}(W_u, n, n)
    else
        Wm = Matrix{Float64}(W_u)
        size(Wm) == (n, n) || throw(DimensionMismatch("W_u must be $(n)×$(n)"))
        w_scale = max(1.0, opnorm(Wm, Inf))
        norm(Wm .- transpose(Wm), Inf) <= 1e-10 * w_scale || throw(ArgumentError("W_u must be symmetric"))
        Ws = 0.5 .* (Wm .+ transpose(Wm))
        eigmin(Symmetric(Ws)) >= -1e-12 * w_scale || throw(ArgumentError("W_u must be symmetric positive semidefinite"))
        Ws
    end
    up = Float64.(u_pref)

    H = 0.5 .* (transpose(Beff) * Wv * Beff + Wu)
    H = H .+ transpose(H)  # exact symmetry
    g0 = -(transpose(Beff) * Wv * vc + Wu * up)

    # Primal active-set solver for strictly convex box-constrained QP:
    # active[i] = -1 (at lb), 0 (free), +1 (at ub)
    u = clamp.(up, lb, ub)
    active = zeros(Int, n)
    for i in 1:n
        if jammed_mask[i] || lb[i] == ub[i]
            active[i] = -1
            u[i] = lb[i]
        elseif u[i] <= lb[i] + 1e-12
            active[i] = -1
            u[i] = lb[i]
        elseif u[i] >= ub[i] - 1e-12
            active[i] = 1
            u[i] = ub[i]
        end
    end

    tol_f = Float64(tol)
    for _ in 1:max_iters
        free_idx = [i for i in 1:n if active[i] == 0]
        fixed_idx = [i for i in 1:n if active[i] != 0]

        u_star = copy(u)
        if !isempty(free_idx)
            H_ff = H[free_idx, free_idx]
            rhs = -g0[free_idx]
            if !isempty(fixed_idx)
                rhs .-= H[free_idx, fixed_idx] * u[fixed_idx]
            end
            u_free = try
                Symmetric(H_ff) \ rhs
            catch err
                (err isa SingularException || err isa LAPACKException) ? (pinv(H_ff) * rhs) : rethrow()
            end
            if !all(isfinite, u_free)
                u_free = pinv(H_ff) * rhs
            end
            u_star[free_idx] .= u_free
        end

        p = u_star .- u
        # Check if free solution hits any bound
        alpha = 1.0
        block_idx = 0
        block_side = 0
        for i in free_idx
            if p[i] > 1e-15 && u_star[i] > ub[i]
                a = (ub[i] - u[i]) / p[i]
                if a < alpha
                    alpha = max(a, 0.0)
                    block_idx = i
                    block_side = 1
                end
            elseif p[i] < -1e-15 && u_star[i] < lb[i]
                a = (lb[i] - u[i]) / p[i]
                if a < alpha
                    alpha = max(a, 0.0)
                    block_idx = i
                    block_side = -1
                end
            end
        end

        if block_idx != 0
            u .= clamp.(u .+ alpha .* p, lb, ub)
            active[block_idx] = block_side
            u[block_idx] = block_side == 1 ? ub[block_idx] : lb[block_idx]
        else
            u .= clamp.(u_star, lb, ub)
            # Check KKT multipliers on non-jammed active bounds (scale-invariant)
            grad = H * u + g0
            grad_scale = max(norm(g0, Inf), norm(grad, Inf), eps(Float64))
            drop_idx = 0
            worst_viol = tol_f * grad_scale
            for i in 1:n
                if active[i] == 0 || jammed_mask[i] || lb[i] == ub[i]
                    continue
                end
                # At lb: KKT requires grad[i] >= 0; violation if grad[i] < 0
                # At ub: KKT requires grad[i] <= 0; violation if grad[i] > 0
                viol = (active[i] == -1) ? (-grad[i]) : grad[i]
                if viol > worst_viol
                    worst_viol = viol
                    drop_idx = i
                end
            end
            if drop_idx == 0
                break
            else
                active[drop_idx] = 0
            end
        end
    end

    sat = [i for i in 1:n if !jammed_mask[i] && (u[i] <= lb[i] + 1e-9 || u[i] >= ub[i] - 1e-9)]
    v_ach = Beff * u
    return ControlAllocationResult(u, v_ach, norm(v_ach .- vc), sat)
end
