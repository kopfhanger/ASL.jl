# Unscented Kalman Filter (UKF), RTS Fixed-Interval Smoother &
# Visual / Terrain-Aided / Tightly-Coupled GNSS Navigation Interfaces

# ------------------------------------------------------------------------------
# 1. Unscented Kalman Filter (UKF)
# ------------------------------------------------------------------------------

"""
    UnscentedKalmanFilter

Scaled Unscented Kalman Filter (`α`, `β`, `κ`) for nonlinear state estimation.
"""
mutable struct UnscentedKalmanFilter
    x::Vector{Float64}
    P::Matrix{Float64}
    alpha::Float64
    beta::Float64
    kappa::Float64
end

function UnscentedKalmanFilter(
    x0::AbstractVector,
    P0::AbstractMatrix;
    alpha::Real=0.5,
    beta::Real=2.0,
    kappa::Real=0.0,
)
    n = length(x0)
    size(P0) == (n, n) || throw(ArgumentError("P0 must be $(n)×$(n)"))
    alpha > 0 || throw(ArgumentError("alpha must be positive (got $alpha)"))
    n + kappa > 0 || throw(ArgumentError("n + kappa must be positive (got $(n + kappa))"))
    beta >= 0 || throw(ArgumentError("beta must be non-negative (got $beta)"))
    return UnscentedKalmanFilter(Float64.(x0), Matrix{Float64}(P0), Float64(alpha), Float64(beta), Float64(kappa))
end

function _ensure_spd(M::AbstractMatrix{Float64}; min_eig::Float64=1e-12)
    A = 0.5 .* (M .+ transpose(M))
    n = size(A, 1)
    # Fast path: direct Cholesky with small jitter
    for jitter in (0.0, 1e-12, 1e-9, 1e-6)
        try
            S = jitter == 0.0 ? Symmetric(A) : Symmetric(A + jitter * I)
            cholesky(S)
            return Matrix{Float64}(S)
        catch err
            err isa PosDefException || rethrow()
        end
    end
    # Fallback: spectral clipping to guarantee strict positive definiteness
    eig = eigen(Symmetric(A))
    vals = max.(eig.values, min_eig)
    B = eig.vectors * Diagonal(vals) * transpose(eig.vectors)
    return 0.5 .* (B .+ transpose(B))
end

function _ukf_sigma_points(x::Vector{Float64}, P::Matrix{Float64}, alpha::Float64, beta::Float64, kappa::Float64)
    n = length(x)
    λ = alpha^2 * (n + kappa) - n
    denom = n + λ
    denom > 0 || throw(ArgumentError("UKF scaling parameter n + λ must be positive (got $denom)"))
    scale = sqrt(denom)
    P_spd = _ensure_spd(P)
    L = cholesky(Symmetric(P_spd)).L

    pts = Vector{Vector{Float64}}(undef, 2n + 1)
    pts[1] = copy(x)
    for i in 1:n
        col = scale * @view(L[:, i])
        pts[1 + i] = x + col
        pts[1 + n + i] = x - col
    end

    wm = fill(1.0 / (2.0 * denom), 2n + 1)
    wc = copy(wm)
    wm[1] = λ / denom
    wc[1] = wm[1] + (1.0 - alpha^2 + beta)
    return pts, wm, wc
end

"""
    ukf_predict!(ukf::UnscentedKalmanFilter, f_dyn, Q::AbstractMatrix, args...)

Propagate `ukf.x` and `ukf.P` through nonlinear discrete dynamics `x_next = f_dyn(x, args...)`.
"""
function ukf_predict!(ukf::UnscentedKalmanFilter, f_dyn, Q::AbstractMatrix, args...)
    pts, wm, wc = _ukf_sigma_points(ukf.x, ukf.P, ukf.alpha, ukf.beta, ukf.kappa)
    y_pts = [Float64.(f_dyn(p, args...)) for p in pts]
    n = length(ukf.x)
    x_pred = zeros(n)
    for i in eachindex(y_pts)
        x_pred .+= wm[i] .* y_pts[i]
    end
    P_pred = Matrix{Float64}(Q)
    for i in eachindex(y_pts)
        d = y_pts[i] - x_pred
        P_pred .+= wc[i] .* (d * d')
    end
    ukf.x .= x_pred
    ukf.P .= _ensure_spd(P_pred)
    return ukf
end

"""
    ukf_update!(ukf::UnscentedKalmanFilter, h_meas, z::AbstractVector, R::AbstractMatrix, args...)

Perform UKF measurement update for nonlinear observation `z = h_meas(x, args...) + v`, `v ~ N(0, R)`.
"""
function ukf_update!(ukf::UnscentedKalmanFilter, h_meas, z::AbstractVector, R::AbstractMatrix, args...)
    pts, wm, wc = _ukf_sigma_points(ukf.x, ukf.P, ukf.alpha, ukf.beta, ukf.kappa)
    z_pts = [Float64.(h_meas(p, args...)) for p in pts]
    nz = length(z)
    z_pred = zeros(nz)
    for i in eachindex(z_pts)
        z_pred .+= wm[i] .* z_pts[i]
    end
    S = Matrix{Float64}(R)
    P_xz = zeros(length(ukf.x), nz)
    for i in eachindex(z_pts)
        dz = z_pts[i] - z_pred
        dx = pts[i] - ukf.x
        S .+= wc[i] .* (dz * dz')
        P_xz .+= wc[i] .* (dx * dz')
    end
    S_spd = _ensure_spd(S)
    K = P_xz / Symmetric(S_spd)
    innov = Float64.(z) - z_pred
    ukf.x .= ukf.x .+ K * innov
    ukf.P .= _ensure_spd(ukf.P .- K * S_spd * K')
    return (ukf=ukf, innovation=innov, S=S_spd)
end

# ------------------------------------------------------------------------------
# 2. Rauch-Tung-Striebel (RTS) Fixed-Interval Smoother
# ------------------------------------------------------------------------------

"""
    rts_smooth(x_filt, P_filt, x_pred, P_pred, F_mats) -> (x_smooth, P_smooth)

Rauch-Tung-Striebel backward fixed-interval smoother over `k = N-1:-1:1` for
post-flight truth reconstruction.
Uses 1-based indexing where `x_pred[k+1]` and `P_pred[k+1]` are the predicted
state and covariance at step `k+1` propagated from step `k` via `F_mats[k]`.
"""
function rts_smooth(
    x_filt::AbstractVector{<:AbstractVector},
    P_filt::AbstractVector{<:AbstractMatrix},
    x_pred::AbstractVector{<:AbstractVector},
    P_pred::AbstractVector{<:AbstractMatrix},
    F_mats::AbstractVector{<:AbstractMatrix},
)
    N = length(x_filt)
    N >= 2 || throw(ArgumentError("Need at least 2 steps for RTS smoothing"))
    length(P_filt) == N || throw(DimensionMismatch("P_filt length ($(length(P_filt))) must match x_filt ($N)"))
    length(x_pred) == N || throw(DimensionMismatch("x_pred length ($(length(x_pred))) must match x_filt ($N)"))
    length(P_pred) == N || throw(DimensionMismatch("P_pred length ($(length(P_pred))) must match x_filt ($N)"))
    length(F_mats) >= N - 1 || throw(DimensionMismatch("F_mats length ($(length(F_mats))) must be >= $(N - 1)"))

    xs = [Float64.(x) for x in x_filt]
    Ps = [Matrix{Float64}(P) for P in P_filt]

    for k in (N - 1):-1:1
        Pp = 0.5 .* (Matrix{Float64}(P_pred[k + 1]) .+ transpose(Matrix{Float64}(P_pred[k + 1])))
        PF = Ps[k] * transpose(Matrix{Float64}(F_mats[k]))
        G = try
            PF / cholesky(Symmetric(Pp))
        catch err
            (err isa PosDefException || err isa SingularException) ? (PF * pinv(Pp)) : rethrow()
        end
        xs[k] = xs[k] + G * (xs[k + 1] - Float64.(x_pred[k + 1]))
        Ps[k] = Ps[k] + G * (Ps[k + 1] - Pp) * transpose(G)
        Ps[k] = 0.5 * (Ps[k] + transpose(Ps[k]))
    end
    return (x_smooth=xs, P_smooth=Ps)
end

# ------------------------------------------------------------------------------
# 3. Visual (Optical Flow), Terrain-Aided (TERCOM) & Tightly-Coupled GNSS Interfaces
# ------------------------------------------------------------------------------

"""Optical flow measurement `[flow_x, flow_y]` [rad/s] over known `agl` [m]."""
struct OpticalFlowMeasurement{T<:Real}
    flow_x::T
    flow_y::T
    agl::T
end

"""
    ekf_update_optical_flow!(ekf::ErrorStateEKF, meas::OpticalFlowMeasurement;
                             omega_b=nothing, sigma_vel::Real=0.35)

Update `ErrorStateEKF` velocity and attitude directly in the body frame using
horizontal optical flow `v_{b,1:2} ≈ [(flow_x - q) * agl, (flow_y + p) * agl]`.
Avoids the vertical-velocity bias caused by setting ``w_b = 0`` and rotating into NED,
and includes the exact right-multiplicative attitude error Jacobian ``H_\\theta = [\\hat{v}_b]_\\times``.
"""
function ekf_update_optical_flow!(
    ekf::ErrorStateEKF,
    meas::OpticalFlowMeasurement;
    omega_b::Union{Nothing,AbstractVector}=nothing,
    sigma_vel::Real=0.35,
)
    C_nb = _dcm_n_from_b_quat(ekf.state.quat)
    C_bn = transpose(C_nb)
    v_b_pred = C_bn * ekf.state.vel_n

    fx = Float64(meas.flow_x)
    fy = Float64(meas.flow_y)
    if omega_b !== nothing
        # Gyro derotation: remove body pitch rate (q) from x-flow and roll rate (p) from y-flow
        fx -= Float64(omega_b[2])
        fy += Float64(omega_b[1])
    end
    agl = Float64(meas.agl)
    y = [fx * agl - v_b_pred[1], fy * agl - v_b_pred[2]]

    # For right-multiplicative error q_true = q ⊗ rotvec(δθ):
    # C_bn_true * v_n ≈ v_b_pred - δθ × v_b_pred = v_b_pred + hat_so3(v_b_pred) * δθ
    H = zeros(2, 15)
    H[1:2, 4:6] .= C_bn[1:2, :]
    H[1:2, 7:9] .= hat_so3(v_b_pred)[1:2, :]
    R = Matrix{Float64}(Float64(sigma_vel)^2 * I, 2, 2)
    return _ekf_kalman_update!(ekf, H, y, R)
end

"""
    ekf_update_tercom!(ekf::ErrorStateEKF, radar_agl::Real, dem_fn::Function;
                       sigma_alt::Real=2.0)

Terrain-Contour Matching (TERCOM) update using radar altimeter `radar_agl`
and Digital Elevation Model `dem_fn(pos_N, pos_E)` -> terrain elevation MSL [m].
Includes horizontal terrain slope Jacobians ``H_{1,1:2} = -\\nabla h_{\\text{DEM}}``
alongside ``H_{1,3} = -1``.
"""
function ekf_update_tercom!(
    ekf::ErrorStateEKF,
    radar_agl::Real,
    dem_fn;
    sigma_alt::Real=2.0,
)
    pN = ekf.state.pos_n[1]
    pE = ekf.state.pos_n[2]
    pD = ekf.state.pos_n[3]
    terrain_h = Float64(dem_fn(pN, pE))

    # Compute horizontal DEM gradient (dh/dN, dh/dE) via AD with central-difference fallback
    dh_dN, dh_dE = try
        g = ForwardDiff.gradient(p -> dem_fn(p[1], p[2]), [pN, pE])
        (Float64(g[1]), Float64(g[2]))
    catch
        eps_m = 0.5
        dN = (Float64(dem_fn(pN + eps_m, pE)) - Float64(dem_fn(pN - eps_m, pE))) / (2.0 * eps_m)
        dE = (Float64(dem_fn(pN, pE + eps_m)) - Float64(dem_fn(pN, pE - eps_m))) / (2.0 * eps_m)
        (dN, dE)
    end

    # z_AGL = -p_D - h_DEM(p_N, p_E)
    agl_pred = -pD - terrain_h
    y = [Float64(radar_agl) - agl_pred]
    H = zeros(1, 15)
    H[1, 1] = -dh_dN
    H[1, 2] = -dh_dE
    H[1, 3] = -1.0
    R = fill(Float64(sigma_alt)^2, 1, 1)
    return _ekf_kalman_update!(ekf, H, y, R)
end

"""Tightly-coupled GNSS satellite pseudorange & Doppler observation."""
struct TightGNSSObservation{T<:Real}
    sat_pos_ecef::Vec3{T}
    sat_vel_ecef::Vec3{T}
    pseudorange_m::T
    doppler_mps::T
end

"""
    ekf_update_tight_gnss!(ekf::ErrorStateEKF, obs::AbstractVector{<:TightGNSSObservation},
                           ref_lla::GeodeticPosition;
                           clock_bias_m::Real=0.0, sigma_pr::Real=3.0,
                           sigma_doppler::Real=0.5, use_doppler::Bool=true)

Tightly-coupled GNSS pseudorange and Doppler (pseudorange-rate) update in `ErrorStateEKF`
using ECEF satellite positions, satellite velocities, and line-of-sight geometry.
Note: `clock_bias_m` is assumed known (supplied externally) in this 15-state filter.
"""
function ekf_update_tight_gnss!(
    ekf::ErrorStateEKF,
    obs::AbstractVector{<:TightGNSSObservation},
    ref_lla::GeodeticPosition;
    clock_bias_m::Real=0.0,
    sigma_pr::Real=3.0,
    sigma_doppler::Real=0.5,
    use_doppler::Bool=true,
)
    m = length(obs)
    m >= 1 || return ekf
    lla = ned_to_lla(ekf.state.pos_n, ref_lla)
    r_rx_e = lla_to_ecef(lla)
    C_en = dcm_e_from_n(ref_lla.lat, ref_lla.lon)
    v_rx_e = C_en * ekf.state.vel_n

    n_rows = use_doppler ? (2 * m) : m
    H = zeros(n_rows, 15)
    y = zeros(n_rows)
    r_diag = zeros(n_rows)
    pr_var = Float64(sigma_pr)^2
    dp_var = Float64(sigma_doppler)^2

    for (i, s) in enumerate(obs)
        dr_e = Vec3{Float64}(s.sat_pos_ecef[1], s.sat_pos_ecef[2], s.sat_pos_ecef[3]) - r_rx_e
        rng_pred = norm(dr_e)
        los_e = dr_e / max(rng_pred, 1.0)
        los_n = transpose(C_en) * los_e
        # d(range)/d(pos_n) = -los_n'
        H[i, 1:3] .= -los_n
        y[i] = Float64(s.pseudorange_m) - (rng_pred + Float64(clock_bias_m))
        r_diag[i] = pr_var

        if use_doppler
            sat_v_e = Vec3{Float64}(s.sat_vel_ecef[1], s.sat_vel_ecef[2], s.sat_vel_ecef[3])
            pr_rate_pred = dot(los_e, sat_v_e - v_rx_e)
            # d(pr_rate)/d(vel_n) = -los_n'
            H[m + i, 4:6] .= -los_n
            y[m + i] = Float64(s.doppler_mps) - pr_rate_pred
            r_diag[m + i] = dp_var
        end
    end
    R = Matrix{Float64}(Diagonal(r_diag))
    return _ekf_kalman_update!(ekf, H, y, R)
end
