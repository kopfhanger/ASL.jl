# Flight Dynamics System Identification & Parameter Estimation (Track 3)
# 1. Equation-Error Ridge Least Squares for LinearAeroModel
# 2. Output-Error Nonlinear Parameter Estimation (ForwardDiff Gauss-Newton / LM)
# 3. Frequency-Domain Empirical Transfer Function Estimation (ETFE + Coherence)

"""
    AeroSysIDResult

Result of equation-error aerodynamic derivative identification:
- `aero`: fitted `LinearAeroModel{Float64}`
- `r2`: `NamedTuple{(:CL, :CD, :CY, :Cl, :Cm, :Cn)}` coefficient of determination
- `rmse`: `NamedTuple{(:CL, :CD, :CY, :Cl, :Cm, :Cn)}` root-mean-square coefficient error
"""
struct AeroSysIDResult
    aero::LinearAeroModel{Float64}
    r2::NamedTuple{(:CL, :CD, :CY, :Cl, :Cm, :Cn),NTuple{6,Float64}}
    rmse::NamedTuple{(:CL, :CD, :CY, :Cl, :Cm, :Cn),NTuple{6,Float64}}
end

function _ridge_solve(
    X::AbstractMatrix{Float64},
    y::AbstractVector{Float64},
    lambda::Float64;
    has_intercept::Bool=false,
)
    n, n_p = size(X)
    # Column-scaled QR/SVD augmented ridge (avoids squaring condition number & spares intercept)
    col_scale = Vector{Float64}(undef, n_p)
    Xs = Matrix{Float64}(undef, n, n_p)
    for j in 1:n_p
        s = norm(@view(X[:, j]))
        col_scale[j] = s > 1e-15 ? s : 1.0
        @views Xs[:, j] .= X[:, j] ./ col_scale[j]
    end

    sqrt_lam = sqrt(max(lambda, 0.0))
    A_aug = zeros(Float64, n + n_p, n_p)
    A_aug[1:n, :] .= Xs
    for j in 1:n_p
        if !(has_intercept && j == 1)
            A_aug[n + j, j] = sqrt_lam
        end
    end
    b_aug = zeros(Float64, n + n_p)
    b_aug[1:n] .= y

    ws = qr(A_aug, ColumnNorm()) \ b_aug
    w = ws ./ col_scale
    yhat = X * w
    res = y .- yhat
    rmse = sqrt(mean(abs2, res))
    ss_tot = sum(abs2, y .- mean(y))
    r2 = ss_tot > 1e-14 ? 1.0 - sum(abs2, res) / ss_tot : 1.0
    return w, r2, rmse
end

"""
    estimate_aero_derivatives(geom::AeroGeometry, air_seq::AbstractVector{<:AirData},
                              omega_seq::AbstractVector, ctrl_seq::AbstractVector{<:ControlDeflections},
                              F_aero_b::AbstractVector, M_aero_b::AbstractVector;
                              cg=Vec3(0.0, 0.0, 0.0), ridge=1e-6) -> AeroSysIDResult

Identify stability and control derivatives of a `LinearAeroModel` from body-frame
aerodynamic force/moment time series via equation-error ridge regression.
"""
function estimate_aero_derivatives(
    geom::AeroGeometry,
    air_seq::AbstractVector{<:AirData},
    omega_seq::AbstractVector,
    ctrl_seq::AbstractVector{<:ControlDeflections},
    F_aero_b::AbstractVector,
    M_aero_b::AbstractVector;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    ridge::Real=1e-6,
)
    n = length(air_seq)
    n >= 6 || throw(ArgumentError("Need at least 6 samples for aerodynamic SysID"))
    length(omega_seq) == n || throw(DimensionMismatch("omega_seq length ($(length(omega_seq))) must match air_seq ($n)"))
    length(ctrl_seq) == n || throw(DimensionMismatch("ctrl_seq length ($(length(ctrl_seq))) must match air_seq ($n)"))
    length(F_aero_b) == n || throw(DimensionMismatch("F_aero_b length ($(length(F_aero_b))) must match air_seq ($n)"))
    length(M_aero_b) == n || throw(DimensionMismatch("M_aero_b length ($(length(M_aero_b))) must match air_seq ($n)"))
    ridge >= 0 || throw(ArgumentError("ridge must be >= 0, got $ridge"))
    S = Float64(geom.S)
    b = Float64(geom.b)
    c = Float64(geom.c_bar)
    r_arm = Vec3{Float64}(geom.aero_ref) - Vec3{Float64}(cg[1], cg[2], cg[3])
    lam = Float64(ridge)

    CL_y = zeros(n); CD_y = zeros(n); CY_y = zeros(n)
    Cl_y = zeros(n); Cm_y = zeros(n); Cn_y = zeros(n)

    X_CL = zeros(n, 4)   # [1, α, q̂, δe]
    X_CD = zeros(n, 2)   # [1, CL²]
    X_Cm = zeros(n, 4)   # [1, α, q̂, δe]
    X_lat = zeros(n, 5)  # [β, p̂, r̂, δa, δr]

    for i in 1:n
        ad = air_seq[i]
        V = max(Float64(ad.airspeed), 1e-3)
        α = Float64(ad.alpha)
        β = Float64(ad.beta)
        qS = max(Float64(ad.qbar) * S, 1e-6)

        F_b = Vec3{Float64}(F_aero_b[i][1], F_aero_b[i][2], F_aero_b[i][3])
        M_cg = Vec3{Float64}(M_aero_b[i][1], M_aero_b[i][2], M_aero_b[i][3])
        M_ref = M_cg - cross(r_arm, F_b)
        F_w = transpose(dcm_b_from_w(α, β)) * F_b

        CD_y[i] = -F_w[1] / qS
        CY_y[i] =  F_w[2] / qS
        CL_y[i] = -F_w[3] / qS
        Cl_y[i] = M_ref[1] / (qS * b)
        Cm_y[i] = M_ref[2] / (qS * c)
        Cn_y[i] = M_ref[3] / (qS * b)

        p, q, r = Float64(omega_seq[i][1]), Float64(omega_seq[i][2]), Float64(omega_seq[i][3])
        p̂ = p * b / (2V); q̂ = q * c / (2V); r̂ = r * b / (2V)
        ctrl = ctrl_seq[i]

        X_CL[i, :] .= (1.0, α, q̂, Float64(ctrl.elevator))
        X_CD[i, :] .= (1.0, CL_y[i]^2)
        X_Cm[i, :] .= (1.0, α, q̂, Float64(ctrl.elevator))
        X_lat[i, :] .= (β, p̂, r̂, Float64(ctrl.aileron), Float64(ctrl.rudder))
    end

    w_CL, r2_CL, rmse_CL = _ridge_solve(X_CL, CL_y, lam; has_intercept=true)
    w_CD, r2_CD, rmse_CD = _ridge_solve(X_CD, CD_y, lam; has_intercept=true)
    w_Cm, r2_Cm, rmse_Cm = _ridge_solve(X_Cm, Cm_y, lam; has_intercept=true)
    w_CY, r2_CY, rmse_CY = _ridge_solve(X_lat, CY_y, lam; has_intercept=false)
    w_Cl, r2_Cl, rmse_Cl = _ridge_solve(X_lat, Cl_y, lam; has_intercept=false)
    w_Cn, r2_Cn, rmse_Cn = _ridge_solve(X_lat, Cn_y, lam; has_intercept=false)

    aero = LinearAeroModel(
        geom;
        CL0=w_CL[1], CLa=w_CL[2], CLq=w_CL[3], CLde=w_CL[4], CLdf=0.0,
        CD0=max(w_CD[1], 0.0), k_ind=max(w_CD[2], 0.0), CDsb=0.0,
        CYb=w_CY[1], CYp=w_CY[2], CYr=w_CY[3], CYda=w_CY[4], CYdr=w_CY[5],
        Clb=w_Cl[1], Clp=w_Cl[2], Clr=w_Cl[3], Clda=w_Cl[4], Cldr=w_Cl[5],
        Cm0=w_Cm[1], Cma=w_Cm[2], Cmq=w_Cm[3], Cmde=w_Cm[4],
        Cnb=w_Cn[1], Cnp=w_Cn[2], Cnr=w_Cn[3], Cnda=w_Cn[4], Cndr=w_Cn[5],
    )
    return AeroSysIDResult(
        aero,
        (CL=r2_CL, CD=r2_CD, CY=r2_CY, Cl=r2_Cl, Cm=r2_Cm, Cn=r2_Cn),
        (CL=rmse_CL, CD=rmse_CD, CY=rmse_CY, Cl=rmse_Cl, Cm=rmse_Cm, Cn=rmse_Cn),
    )
end

"""
    OutputErrorIDResult

Result of nonlinear output-error parameter estimation (`estimate_model_parameters`).
"""
struct OutputErrorIDResult
    theta::Vector{Float64}
    std_theta::Vector{Float64}
    covariance::Matrix{Float64}
    residual_norm::Float64
    iterations::Int
    converged::Bool
end

"""
    estimate_model_parameters(predict_fn, theta0::AbstractVector, y_obs::AbstractVector;
                              max_iters=40, tol=1e-7, lambda0=1e-4) -> OutputErrorIDResult

Output-error nonlinear least-squares parameter estimation via `ForwardDiff.jacobian`
and damped Levenberg-Marquardt, returning parameter estimates and Cramér-Rao covariance.
`predict_fn(theta)` must return a flat vector matching `y_obs`.
"""
function estimate_model_parameters(
    predict_fn,
    theta0::AbstractVector{<:Real},
    y_obs::AbstractVector{<:Real};
    max_iters::Int=40,
    tol::Real=1e-7,
    lambda0::Real=1e-4,
)
    max_iters >= 1 || throw(ArgumentError("max_iters must be >= 1"))
    tol > 0 || throw(ArgumentError("tol must be > 0"))
    lambda0 > 0 || throw(ArgumentError("lambda0 must be > 0"))

    theta = Float64.(theta0)
    y_target = Float64.(y_obs)
    n_p = length(theta)
    n_y = length(y_target)
    lam = Float64(lambda0)
    tol_f = Float64(tol)
    converged = false
    iters = 0

    r = Float64.(predict_fn(theta)) .- y_target
    cost = 0.5 * dot(r, r)

    g0_norm = NaN
    for k in 1:max_iters
        iters = k
        J = Matrix{Float64}(ForwardDiff.jacobian(predict_fn, theta))
        g = transpose(J) * r
        gnorm = norm(g, Inf)
        if isnan(g0_norm)
            g0_norm = gnorm
        end
        if gnorm <= tol_f * (1.0 + g0_norm)
            converged = true
            break
        end
        H = transpose(J) * J
        step = -(H + lam * Matrix{Float64}(I, n_p, n_p)) \ g

        theta_cand = theta .+ step
        r_cand = Float64.(predict_fn(theta_cand)) .- y_target
        cost_cand = 0.5 * dot(r_cand, r_cand)
        if isfinite(cost_cand) && cost_cand < cost
            cost_drop = cost - cost_cand
            theta = theta_cand
            r = r_cand
            cost = cost_cand
            lam = max(lam * 0.3, 1e-12)
            if lam <= 1e2 && norm(step) < tol_f * (1.0 + norm(theta)) && cost_drop <= tol_f * (1.0 + cost)
                converged = true
                break
            end
        else
            lam = min(lam * 5.0, 1e8)
            if lam >= 1e8 && norm(step) < tol_f * (1.0 + norm(theta))
                # Damping saturated without cost decrease or small gradient: stalled, not converged
                break
            end
        end
    end

    J_final = Matrix{Float64}(ForwardDiff.jacobian(predict_fn, theta))
    dof = max(n_y - n_p, 1)
    sigma2 = dot(r, r) / dof
    H_final = transpose(J_final) * J_final + 1e-12 * Matrix{Float64}(I, n_p, n_p)
    cov = sigma2 * inv(H_final)
    std_th = sqrt.(max.(diag(cov), 0.0))
    return OutputErrorIDResult(theta, std_th, cov, norm(r), iters, converged)
end

"""
    FrequencyResponseIDResult

Empirical transfer function estimate `H(jω)` from time-domain input/output sequences.
"""
struct FrequencyResponseIDResult
    omega::Vector{Float64}
    H::Vector{ComplexF64}
    magnitude_db::Vector{Float64}
    phase_deg::Vector{Float64}
end

"""
    estimate_frequency_response(u::AbstractVector{<:Real}, y::AbstractVector{<:Real},
                                dt::Real, omega_grid::AbstractVector{<:Real}) -> FrequencyResponseIDResult

Compute empirical frequency response `H(jω) = Y(jω) / U(jω)` using a Hann-windowed DFT
over `omega_grid` [rad/s].
"""
function estimate_frequency_response(
    u::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    dt::Real,
    omega_grid::AbstractVector{<:Real},
)
    N = length(u)
    N >= 1 || throw(ArgumentError("u and y must be non-empty"))
    length(y) == N || throw(DimensionMismatch("u and y must have identical length"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) || throw(ArgumentError("dt must be finite and > 0, got $dt"))
    u_c = Float64.(u) .- mean(u)
    y_c = Float64.(y) .- mean(y)
    # Use rectangular window for very short sequences (N < 3) so endpoints aren't zeroed out
    win = N < 3 ? ones(Float64, N) : [0.5 * (1.0 - cos(2π * (n - 1) / (N - 1))) for n in 1:N]
    t_vec = [(n - 1) * dt_f for n in 1:N]

    n_w = length(omega_grid)
    H = Vector{ComplexF64}(undef, n_w)
    mag_db = Vector{Float64}(undef, n_w)
    ph_deg = Vector{Float64}(undef, n_w)

    for (k, w) in enumerate(omega_grid)
        wk = Float64(w)
        U_w = zero(ComplexF64)
        Y_w = zero(ComplexF64)
        for n in 1:N
            e = exp(-im * wk * t_vec[n]) * win[n]
            U_w += u_c[n] * e
            Y_w += y_c[n] * e
        end
        hk = abs(U_w) > 1e-12 ? Y_w / U_w : zero(ComplexF64)
        H[k] = hk
        mag_db[k] = 20.0 * log10(max(abs(hk), 1e-12))
        ph_deg[k] = rad2deg(angle(hk))
    end
    return FrequencyResponseIDResult(Float64.(omega_grid), H, mag_db, ph_deg)
end
