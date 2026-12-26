# Strapdown INS & 15-State Error-State Extended Kalman Filter (ES-EKF)
# Error state: δx = [δp_n (1:3), δv_n (4:6), δθ_b (7:9), δb_a (10:12), δb_g (13:15)]

"""
    INSState{T<:Real}

Strapdown Inertial Navigation System nominal state:
- `pos_n`: NED position [m]
- `vel_n`: NED velocity [m/s]
- `quat`: body-to-NED scalar-first unit quaternion `[qw, qx, qy, qz]`
- `accel_bias`: estimated accelerometer bias [m/s²]
- `gyro_bias`: estimated gyroscope bias [rad/s]
"""
struct INSState{T<:Real}
    pos_n::Vec3{T}
    vel_n::Vec3{T}
    quat::SVector{4,T}
    accel_bias::Vec3{T}
    gyro_bias::Vec3{T}
end

function INSState(;
    pos_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    vel_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    euler::Union{Nothing,EulerAngles}=nothing,
    quat::Union{Nothing,AbstractVector}=nothing,
    accel_bias::AbstractVector=Vec3(0.0, 0.0, 0.0),
    gyro_bias::AbstractVector=Vec3(0.0, 0.0, 0.0),
)
    q_vec = if quat !== nothing
        SVector{4}(float(quat[1]), float(quat[2]), float(quat[3]), float(quat[4]))
    elseif euler !== nothing
        qr = quat_n_from_b(euler)
        SVector{4}(qr.q.s, qr.q.v1, qr.q.v2, qr.q.v3)
    else
        SVector{4}(1.0, 0.0, 0.0, 0.0)
    end
    qn = norm(q_vec)
    q_vec = qn > 1e-12 ? (q_vec / qn) : SVector{4}(1.0, 0.0, 0.0, 0.0)
    T = float(promote_type(eltype(pos_n), eltype(vel_n), eltype(q_vec), eltype(accel_bias), eltype(gyro_bias)))
    return INSState{T}(
        Vec3{T}(pos_n[1], pos_n[2], pos_n[3]),
        Vec3{T}(vel_n[1], vel_n[2], vel_n[3]),
        SVector{4,T}(q_vec),
        Vec3{T}(accel_bias[1], accel_bias[2], accel_bias[3]),
        Vec3{T}(gyro_bias[1], gyro_bias[2], gyro_bias[3]),
    )
end

@inline function _quat_mul_vec(q::SVector{4,T}, dq::SVector{4,T}) where {T}
    w1, x1, y1, z1 = q[1], q[2], q[3], q[4]
    w2, x2, y2, z2 = dq[1], dq[2], dq[3], dq[4]
    res = SVector{4,T}(
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2,
    )
    return res / norm(res)
end

@inline function _rotvec_to_quat(rv::AbstractVector{T}) where {T}
    ang2 = rv[1]*rv[1] + rv[2]*rv[2] + rv[3]*rv[3]
    if ang2 < T(1e-16)
        return SVector{4,T}(one(T) - T(0.125)*ang2, T(0.5)*rv[1], T(0.5)*rv[2], T(0.5)*rv[3])
    else
        ang = sqrt(ang2)
        half = T(0.5) * ang
        s = sin(half) / ang
        return SVector{4,T}(cos(half), s*rv[1], s*rv[2], s*rv[3])
    end
end

"""
    ins_propagate(s::INSState, f_meas::AbstractVector, omega_meas::AbstractVector,
                  dt::Real; g=G0) -> INSState

Zero-allocation strapdown INS mechanization step in flat-Earth NED frame.
"""
function ins_propagate(
    s::INSState{T},
    f_meas::AbstractVector,
    omega_meas::AbstractVector,
    dt::Real;
    g::Real=G0,
) where {T}
    FT = float(promote_type(T, eltype(f_meas), eltype(omega_meas), typeof(dt), typeof(g)))
    dt_T = FT(dt)
    ba = Vec3{FT}(s.accel_bias)
    bg = Vec3{FT}(s.gyro_bias)
    f_corr = Vec3{FT}(f_meas[1], f_meas[2], f_meas[3]) - ba
    w_corr = Vec3{FT}(omega_meas[1], omega_meas[2], omega_meas[3]) - bg

    q_old = SVector{4,FT}(s.quat)
    dq = _rotvec_to_quat(w_corr * dt_T)
    q_new = _quat_mul_vec(q_old, dq)

    C_old = _dcm_n_from_b_quat(q_old)
    C_new = _dcm_n_from_b_quat(q_new)
    a_n = FT(0.5) * ((C_old * f_corr) + (C_new * f_corr)) + Vec3{FT}(zero(FT), zero(FT), FT(g))

    v_old = Vec3{FT}(s.vel_n)
    p_old = Vec3{FT}(s.pos_n)
    v_new = v_old + a_n * dt_T
    p_new = p_old + FT(0.5) * (v_old + v_new) * dt_T
    return INSState{FT}(p_new, v_new, q_new, ba, bg)
end

"""
    ErrorStateEKF

15-state Error-State Extended Kalman Filter for INS/GNSS/Baro/Magnetometer fusion.
"""
mutable struct ErrorStateEKF
    state::INSState{Float64}
    P::Matrix{Float64}
    q_accel::Float64
    q_gyro::Float64
    q_accel_bias::Float64
    q_gyro_bias::Float64
end

function ErrorStateEKF(
    init_state::INSState;
    P0::Union{Nothing,AbstractMatrix}=nothing,
    sigma_pos::Real=5.0,
    sigma_vel::Real=1.0,
    sigma_att::Real=deg2rad(2.0),
    sigma_ba::Real=0.05,
    sigma_bg::Real=0.005,
    q_accel::Real=0.05,
    q_gyro::Real=0.002,
    q_accel_bias::Real=1e-4,
    q_gyro_bias::Real=1e-5,
)
    P = if P0 !== nothing
        size(P0) == (15, 15) || throw(DimensionMismatch("P0 must be 15×15, got $(size(P0))"))
        Matrix{Float64}(P0)
    else
        d = vcat(
            fill(Float64(sigma_pos)^2, 3),
            fill(Float64(sigma_vel)^2, 3),
            fill(Float64(sigma_att)^2, 3),
            fill(Float64(sigma_ba)^2, 3),
            fill(Float64(sigma_bg)^2, 3),
        )
        Matrix(Diagonal(d))
    end
    st = INSState{Float64}(
        Vec3{Float64}(init_state.pos_n),
        Vec3{Float64}(init_state.vel_n),
        SVector{4,Float64}(init_state.quat),
        Vec3{Float64}(init_state.accel_bias),
        Vec3{Float64}(init_state.gyro_bias),
    )
    return ErrorStateEKF(st, P, Float64(q_accel), Float64(q_gyro), Float64(q_accel_bias), Float64(q_gyro_bias))
end

function _inject_error!(ekf::ErrorStateEKF, dx::AbstractVector{Float64})
    s = ekf.state
    p_new = s.pos_n + Vec3(dx[1], dx[2], dx[3])
    v_new = s.vel_n + Vec3(dx[4], dx[5], dx[6])
    dtheta = Vec3(dx[7], dx[8], dx[9])
    q_new = _quat_mul_vec(s.quat, _rotvec_to_quat(dtheta))
    ba_new = s.accel_bias + Vec3(dx[10], dx[11], dx[12])
    bg_new = s.gyro_bias + Vec3(dx[13], dx[14], dx[15])
    ekf.state = INSState{Float64}(p_new, v_new, q_new, ba_new, bg_new)
    return ekf
end

"""
    ekf_predict!(ekf::ErrorStateEKF, f_meas, omega_meas, dt; g=G0)

Propagate nominal INS state and 15×15 error-state covariance `P`.
"""
function ekf_predict!(
    ekf::ErrorStateEKF,
    f_meas::AbstractVector,
    omega_meas::AbstractVector,
    dt::Real;
    g::Real=G0,
)
    dt_f = Float64(dt)
    s = ekf.state
    f_corr = Vec3{Float64}(f_meas[1], f_meas[2], f_meas[3]) - s.accel_bias
    w_corr = Vec3{Float64}(omega_meas[1], omega_meas[2], omega_meas[3]) - s.gyro_bias
    C_nb = Matrix{Float64}(_dcm_n_from_b_quat(s.quat))

    ekf.state = ins_propagate(s, f_meas, omega_meas, dt_f; g=g)

    Fc = zeros(15, 15)
    Fc[1:3, 4:6] .= I(3)
    Fc[4:6, 7:9] .= -C_nb * Matrix{Float64}(hat_so3(f_corr))
    Fc[4:6, 10:12] .= -C_nb
    Fc[7:9, 7:9] .= -Matrix{Float64}(hat_so3(w_corr))
    Fc[7:9, 13:15] .= -I(3)

    Phi = Matrix{Float64}(I, 15, 15) + Fc * dt_f + 0.5 * (Fc * Fc) * (dt_f^2)
    Qd = zeros(15, 15)
    Qd[4:6, 4:6] .= (ekf.q_accel^2 * dt_f) * I(3)
    Qd[7:9, 7:9] .= (ekf.q_gyro^2 * dt_f) * I(3)
    Qd[10:12, 10:12] .= (ekf.q_accel_bias^2 * dt_f) * I(3)
    Qd[13:15, 13:15] .= (ekf.q_gyro_bias^2 * dt_f) * I(3)

    P_new = Phi * ekf.P * transpose(Phi) + Qd
    ekf.P .= 0.5 .* (P_new .+ transpose(P_new))
    return ekf
end

function _ekf_kalman_update!(ekf::ErrorStateEKF, H::AbstractMatrix{Float64}, y::AbstractVector{Float64}, R::AbstractMatrix{Float64})
    P = ekf.P
    S_raw = H * P * transpose(H) + R
    S = 0.5 .* (S_raw .+ transpose(S_raw))
    PHt = P * transpose(H)
    K = try
        PHt / cholesky(Symmetric(S))
    catch err
        (err isa PosDefException || err isa SingularException) ? (PHt * pinv(S)) : rethrow()
    end
    dx = K * y
    I_KH = Matrix{Float64}(I, 15, 15) - K * H
    P_new = I_KH * P * transpose(I_KH) + K * R * transpose(K)
    ekf.P .= 0.5 .* (P_new .+ transpose(P_new))
    _inject_error!(ekf, dx)
    return ekf
end

"""
    ekf_update_gnss!(ekf::ErrorStateEKF, pos_meas, vel_meas;
                     R_pos=Diagonal([2.25, 2.25, 6.25]), R_vel=Diagonal([0.04, 0.04, 0.09]))
"""
function ekf_update_gnss!(
    ekf::ErrorStateEKF,
    pos_meas::AbstractVector,
    vel_meas::AbstractVector;
    R_pos::AbstractMatrix=Matrix(Diagonal([2.25, 2.25, 6.25])),
    R_vel::AbstractMatrix=Matrix(Diagonal([0.04, 0.04, 0.09])),
)
    H = zeros(6, 15)
    H[1:3, 1:3] .= I(3)
    H[4:6, 4:6] .= I(3)
    y = vcat(
        Float64.(pos_meas[1:3]) .- Vector{Float64}(ekf.state.pos_n),
        Float64.(vel_meas[1:3]) .- Vector{Float64}(ekf.state.vel_n),
    )
    R = zeros(6, 6)
    R[1:3, 1:3] .= Float64.(R_pos)
    R[4:6, 4:6] .= Float64.(R_vel)
    return _ekf_kalman_update!(ekf, H, y, R)
end

"""
    ekf_update_baro!(ekf::ErrorStateEKF, alt_meas::Real; R_baro=0.5^2)
"""
function ekf_update_baro!(ekf::ErrorStateEKF, alt_meas::Real; R_baro::Real=0.25)
    H = zeros(1, 15)
    H[1, 3] = -1.0
    y = [Float64(alt_meas) - (-ekf.state.pos_n[3])]
    R = fill(Float64(R_baro), 1, 1)
    return _ekf_kalman_update!(ekf, H, y, R)
end

"""
    ekf_update_magnetometer!(ekf::ErrorStateEKF, mag_meas_b::AbstractVector,
                             mag_ref_n::AbstractVector; R_mag=1e-4 * I(3))
"""
function ekf_update_magnetometer!(
    ekf::ErrorStateEKF,
    mag_meas_b::AbstractVector,
    mag_ref_n::AbstractVector;
    R_mag::AbstractMatrix=1e-4 * Matrix{Float64}(I, 3, 3),
)
    C_bn = transpose(_dcm_n_from_b_quat(ekf.state.quat))
    m_pred = C_bn * Vec3{Float64}(mag_ref_n[1], mag_ref_n[2], mag_ref_n[3])
    y = Float64.(mag_meas_b[1:3]) .- Vector{Float64}(m_pred)
    H = zeros(3, 15)
    H[1:3, 7:9] .= Matrix{Float64}(hat_so3(m_pred))
    return _ekf_kalman_update!(ekf, H, y, Float64.(R_mag))
end

"""
    ins_to_rigid_body(s::INSState, omega_b::AbstractVector) -> RigidBodyState

Convert an `INSState` and gyro rate `omega_b` into a `RigidBodyState` for closed-loop control.
"""
function ins_to_rigid_body(s::INSState{T}, omega_b::AbstractVector) where {T}
    FT = float(promote_type(T, eltype(omega_b)))
    q = SVector{4,FT}(s.quat)
    C_bn = transpose(_dcm_n_from_b_quat(q))
    vel_b = C_bn * Vec3{FT}(s.vel_n)
    wb = Vec3{FT}(omega_b[1], omega_b[2], omega_b[3]) - Vec3{FT}(s.gyro_bias)
    return RigidBodyState{FT}(Vec3{FT}(s.pos_n), vel_b, q, wb)
end
