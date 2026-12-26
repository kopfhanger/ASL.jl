# Uncertainty Quantification: EnsembleProblem Monte Carlo, CEP Statistics & Sobol Sensitivity

using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, EnsembleProblem, EnsembleThreads, EnsembleSerial, solve

"""
    CEPResult{T<:Real}

2D circular dispersion and Circular Error Probable (CEP) metrics:
- `cep50`: empirical 50% radial error (median radial miss)
- `r90`, `r95`: empirical 90% and 95% radial error bounds
- `rms`: root-mean-square radial error
- `mean_x`, `mean_y`: mean bias along x and y axes
- `std_x`, `std_y`: standard deviations along x and y axes
- `cep50_analytic`: bivariate-normal Rayleigh approximation ``0.5887(\\sigma_x + \\sigma_y)`` (zero-mean)
- `n_samples`: number of samples
"""
struct CEPResult{T<:Real}
    cep50::T
    r90::T
    r95::T
    rms::T
    mean_x::T
    mean_y::T
    std_x::T
    std_y::T
    cep50_analytic::T
    n_samples::Int
end

"""
    cep_statistics(dx::AbstractVector{<:Real}, dy::AbstractVector{<:Real};
                   target=(0.0, 0.0)) -> CEPResult

Compute empirical CEP50, R90, R95, bias, RMS radial miss, and analytical Gaussian CEP50
for 2D dispersion coordinates `(dx, dy)` relative to `target`.
"""
function cep_statistics(
    dx::AbstractVector{<:Real},
    dy::AbstractVector{<:Real};
    target::Tuple{Real,Real}=(0.0, 0.0),
)
    n = length(dx)
    n == length(dy) || throw(DimensionMismatch("dx and dy must have the same length"))
    n >= 1 || throw(ArgumentError("Need at least 1 sample"))
    T = float(promote_type(eltype(dx), eltype(dy), typeof(target[1]), typeof(target[2])))

    ex = T.(dx) .- T(target[1])
    ey = T.(dy) .- T(target[2])
    radii = hypot.(ex, ey)

    cep50 = T(quantile(radii, 0.50))
    r90 = T(quantile(radii, 0.90))
    r95 = T(quantile(radii, 0.95))
    rms = sqrt(mean(abs2, radii))
    mx = T(mean(ex))
    my = T(mean(ey))
    sx = n > 1 ? T(std(ex)) : zero(T)
    sy = n > 1 ? T(std(ey)) : zero(T)
    cep_an = T(0.5887) * (sx + sy)
    return CEPResult{T}(cep50, r90, r95, rms, mx, my, sx, sy, cep_an, n)
end

"""
    MonteCarloResult{O,E}

Result of `run_monte_carlo`, storing per-trajectory extracted outputs, the underlying
SciML `EnsembleSolution`, and trajectory count.
"""
struct MonteCarloResult{O,E}
    outputs::Vector{O}
    ensemble_sol::E
    trajectories::Int
end

struct _MCProbFunc{F}
    fn::F
    seed_base::UInt64
    use_rng::Bool
end
function (f::_MCProbFunc)(prob, i::Integer, repeat::Integer)
    if f.use_rng
        s = f.seed_base + UInt64(i) * 0x9e3779b97f4a7c15 + UInt64(repeat) * 0xbf58476d1ce4e5b9
        return f.fn(prob, i, repeat, Xoshiro(s))
    end
    return f.fn(prob, i, repeat)
end
(f::_MCProbFunc)(prob, ctx) = f(prob, ctx.sim_id, ctx.repeat)

"""
    run_monte_carlo(base_prob::ODEProblem, prob_func, output_fn;
                    trajectories::Int=100, ensemble_alg=EnsembleThreads(),
                    ode_alg=Tsit5(), reltol=1e-6, abstol=1e-8,
                    save_everystep=false, safetycopy::Bool=true,
                    seed::Union{Nothing,Int}=nothing, kwargs...) -> MonteCarloResult

Execute a parallel Monte Carlo dispersion study via SciML `EnsembleProblem`:
- `prob_func(prob, i, repeat) -> ODEProblem` (or 4-argument `prob_func(prob, i, repeat, rng)`
  when deterministic per-trajectory RNGs are desired via `seed`): returns perturbed `ODEProblem` for sample `i`
- `output_fn(sol, i) -> qoi`: extracts quantity of interest from trajectory `i`
- `safetycopy=true` by default to prevent multi-threaded data races when `prob_func` mutates `prob`
"""
function run_monte_carlo(
    base_prob::ODEProblem,
    prob_func,
    output_fn;
    trajectories::Int=100,
    ensemble_alg=EnsembleThreads(),
    ode_alg=Tsit5(),
    reltol::Real=1e-6,
    abstol::Real=1e-8,
    save_everystep::Bool=false,
    safetycopy::Bool=true,
    seed::Union{Nothing,Int}=nothing,
    kwargs...,
)
    trajectories >= 1 || throw(ArgumentError("trajectories must be >= 1"))
    has_4arg = applicable(prob_func, base_prob, 1, 1, Xoshiro(0))
    has_3arg = applicable(prob_func, base_prob, 1, 1)
    use_rng = has_4arg && (seed !== nothing || !has_3arg)
    if seed !== nothing && !has_4arg
        @warn "run_monte_carlo: seed=$seed was provided, but prob_func does not accept a 4th RNG argument (prob, i, repeat, rng); seed is ignored"
    end
    seed_base = seed === nothing ? rand(UInt64) : UInt64(reinterpret(UInt, seed))
    ens_prob = EnsembleProblem(
        base_prob;
        prob_func=_MCProbFunc(prob_func, seed_base, use_rng),
        output_func=(sol, i) -> (output_fn(sol, i), false),
        safetycopy=safetycopy,
    )
    ens_sol = solve(
        ens_prob, ode_alg, ensemble_alg;
        trajectories=trajectories,
        reltol=reltol,
        abstol=abstol,
        save_everystep=save_everystep,
        kwargs...,
    )
    outs = [ens_sol.u[i] for i in 1:trajectories]
    return MonteCarloResult(outs, ens_sol, trajectories)
end

"""
    SobolResult{T<:Real}

First-order (`S1`) and total-effect (`ST`) Sobol global sensitivity indices computed
by the Saltelli-Jansen estimator.
"""
struct SobolResult{T<:Real}
    S1::Vector{T}
    ST::Vector{T}
    param_names::Vector{Symbol}
    mean_y::T
    var_y::T
    n_base::Int
    n_evals::Int
end

"""
    sobol_sensitivity(f, bounds::AbstractVector{<:Tuple{Real,Real}};
                      n_samples::Int=1024, param_names=nothing,
                      rng=Xoshiro(42), threaded::Bool=true) -> SobolResult

Compute first-order (`S1`, Saltelli 2010) and total-effect (`ST`, Jansen 1999)
Sobol global sensitivity indices for scalar function `f(x::AbstractVector) -> Real`
over hyper-rectangular parameter `bounds = [(lb_1, ub_1), ..., (lb_d, ub_d)]`.

Uses ``N (d + 2)`` model evaluations (optionally multi-threaded across samples).
"""
function sobol_sensitivity(
    f,
    bounds::AbstractVector{<:Tuple{Real,Real}};
    n_samples::Int=1024,
    param_names::Union{Nothing,AbstractVector{Symbol}}=nothing,
    rng::AbstractRNG=Xoshiro(42),
    threaded::Bool=true,
)
    d = length(bounds)
    d >= 1 || throw(ArgumentError("bounds must be non-empty"))
    n_samples >= 16 || throw(ArgumentError("n_samples must be >= 16"))

    lb = [Float64(b[1]) for b in bounds]
    ub = [Float64(b[2]) for b in bounds]
    for i in 1:d
        ub[i] > lb[i] || throw(ArgumentError("Upper bound must exceed lower bound for parameter $i"))
    end
    names = param_names === nothing ? [Symbol("x$i") for i in 1:d] : Symbol.(param_names)
    length(names) == d || throw(DimensionMismatch("param_names length must match bounds"))

    # Independent sample matrices A, B ∈ R^{d × N}
    A = Matrix{Float64}(undef, d, n_samples)
    B = Matrix{Float64}(undef, d, n_samples)
    for j in 1:n_samples, i in 1:d
        span = ub[i] - lb[i]
        A[i, j] = lb[i] + span * rand(rng)
        B[i, j] = lb[i] + span * rand(rng)
    end

    yA = Vector{Float64}(undef, n_samples)
    yB = Vector{Float64}(undef, n_samples)
    yAB = Matrix{Float64}(undef, n_samples, d)

    if threaded && Threads.nthreads() > 1
        Threads.@threads for j in 1:n_samples
            yA[j] = Float64(f(@view A[:, j]))
            yB[j] = Float64(f(@view B[:, j]))
        end
        for i in 1:d
            Threads.@threads for j in 1:n_samples
                x_ab = copy(@view A[:, j])
                x_ab[i] = B[i, j]
                yAB[j, i] = Float64(f(x_ab))
            end
        end
    else
        x_buf = Vector{Float64}(undef, d)
        for j in 1:n_samples
            yA[j] = Float64(f(@view A[:, j]))
            yB[j] = Float64(f(@view B[:, j]))
        end
        for i in 1:d
            for j in 1:n_samples
                @inbounds for k in 1:d
                    x_buf[k] = k == i ? B[k, j] : A[k, j]
                end
                yAB[j, i] = Float64(f(x_buf))
            end
        end
    end

    y_all = vcat(yA, yB)
    mu = mean(y_all)
    vy = var(y_all)

    S1 = zeros(Float64, d)
    ST = zeros(Float64, d)
    vy_tol = max(1e-30, 1e-18 * max(mu * mu, 0.0))
    if !isfinite(vy)
        fill!(S1, NaN)
        fill!(ST, NaN)
    elseif vy > vy_tol
        for i in 1:d
            # Saltelli (2010) first-order estimator
            s1_num = zero(Float64)
            # Jansen (1999) total-effect estimator
            st_num = zero(Float64)
            @inbounds for j in 1:n_samples
                # Mean-centered Saltelli (2010) estimator dramatically lowers variance when E[Y] != 0
                s1_num += (yB[j] - mu) * (yAB[j, i] - yA[j])
                diff = yA[j] - yAB[j, i]
                st_num += diff * diff
            end
            S1[i] = (s1_num / n_samples) / vy
            ST[i] = (st_num / (2 * n_samples)) / vy
        end
    end

    return SobolResult{Float64}(S1, ST, names, mu, vy, n_samples, n_samples * (d + 2))
end
