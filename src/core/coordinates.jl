# Aerospace Coordinate Frames & Attitude Transformations
# Conventions: docs/CONVENTIONS.md
# - NED (n): North-East-Down
# - Body (b): Forward-Right-Down (FRD)
# - Wind (w): x along airspeed, z down in body symmetry plane
# - Stability (s): rotated from body by -alpha about y_b
# - Euler angles: 3-2-1 (Z-Y-X) intrinsic (psi, theta, phi)
# - Quaternions: scalar-first (qw, qx, qy, qz), representing rotation from n to b (or b from n via Rotations.QuatRotation)

"""
    dcm_b_from_n(e::EulerAngles) -> Mat3

Direction cosine matrix ``C_{b \\leftarrow n}`` transforming a vector from NED (`n`)
to body FRD (`b`) frame using aerospace 3-2-1 (Z-Y-X) Euler angles.
"""
function dcm_b_from_n(e::EulerAngles{T}) where {T<:Real}
    FT = float(T)
    sϕ, cϕ = sincos(FT(e.phi))
    sθ, cθ = sincos(FT(e.theta))
    sψ, cψ = sincos(FT(e.psi))

    return Mat3{FT}(
        cθ * cψ,
        sϕ * sθ * cψ - cϕ * sψ,
        cϕ * sθ * cψ + sϕ * sψ,
        cθ * sψ,
        sϕ * sθ * sψ + cϕ * cψ,
        cϕ * sθ * sψ - sϕ * cψ,
        -sθ,
        sϕ * cθ,
        cϕ * cθ,
    )
end

"""
    dcm_n_from_b(e::EulerAngles) -> Mat3

Direction cosine matrix ``C_{n \\leftarrow b}`` transforming a vector from body FRD (`b`)
to NED (`n`) frame.
"""
dcm_n_from_b(e::EulerAngles) = transpose(dcm_b_from_n(e))

"""
    euler_from_dcm_b_from_n(C::AbstractMatrix{T}) -> EulerAngles

Extract aerospace 3-2-1 (Z-Y-X) Euler angles `(phi, theta, psi)` from ``C_{b \\leftarrow n}``.
Handles gimbal lock near ``\\theta = \\pm \\pi/2`` gracefully by setting ``\\phi = 0``.
"""
function euler_from_dcm_b_from_n(C::AbstractMatrix{T}) where {T<:Real}
    FT = float(T)
    sθ = clamp(-FT(C[1, 3]), -one(FT), one(FT))
    θ = asin(sθ)
    if abs(sθ) < one(FT) - FT(1e-10)
        ϕ = atan(FT(C[2, 3]), FT(C[3, 3]))
        ψ = atan(FT(C[1, 2]), FT(C[1, 1]))
    else
        # Gimbal lock: set phi = 0 and absorb remaining yaw into psi
        ϕ = zero(FT)
        ψ = atan(-FT(C[2, 1]), FT(C[2, 2]))
    end
    return EulerAngles{FT}(ϕ, θ, ψ)
end

"""
    quat_n_from_b(e::EulerAngles) -> QuatRotation

Unit quaternion representing the orientation of the body frame relative to NED,
such that `quat_n_from_b(e) * v_b == dcm_n_from_b(e) * v_b`.
"""
function quat_n_from_b(e::EulerAngles{T}) where {T<:Real}
    sϕ, cϕ = sincos(e.phi / 2)
    sθ, cθ = sincos(e.theta / 2)
    sψ, cψ = sincos(e.psi / 2)

    qw = cϕ * cθ * cψ + sϕ * sθ * sψ
    qx = sϕ * cθ * cψ - cϕ * sθ * sψ
    qy = cϕ * sθ * cψ + sϕ * cθ * sψ
    qz = cϕ * cθ * sψ - sϕ * sθ * cψ
    return QuatRotation(qw, qx, qy, qz, false)
end

"""
    quat_b_from_n(e::EulerAngles) -> QuatRotation

Unit quaternion transforming vectors from NED to body frame:
`quat_b_from_n(e) * v_n == dcm_b_from_n(e) * v_n`.
"""
quat_b_from_n(e::EulerAngles) = inv(quat_n_from_b(e))

"""
    euler_from_quat_n_from_b(q::QuatRotation) -> EulerAngles

Extract aerospace 3-2-1 Euler angles from `q` (body-to-NED attitude quaternion).
"""
function euler_from_quat_n_from_b(q::QuatRotation{T}) where {T<:Real}
    return euler_from_dcm_b_from_n(transpose(RotMatrix{3,T}(q)))
end

"""
    euler_rates(e::EulerAngles, omega_b::Vec3) -> Vec3

Compute Euler angle time derivatives `[phi_dot, theta_dot, psi_dot]` [rad/s]
from body angular velocity `omega_b = [p, q, r]` [rad/s].
"""
function euler_rates(e::EulerAngles, omega_b::AbstractVector)
    p, q, r = omega_b[1], omega_b[2], omega_b[3]
    sϕ, cϕ = sincos(e.phi)
    sθ, cθ = sincos(e.theta)
    tθ = sθ / cθ

    ϕ̇ = p + (q * sϕ + r * cϕ) * tθ
    θ̇ = q * cϕ - r * sϕ
    ψ̇ = (q * sϕ + r * cϕ) / cθ
    return Vec3(ϕ̇, θ̇, ψ̇)
end

"""
    quat_derivative(q::SVector{4}, omega_b::AbstractVector; k_norm=0.0) -> SVector{4}

Compute quaternion time derivative ``\\dot{q}`` for body-to-NED scalar-first quaternion
`q = [qw, qx, qy, qz]` given body angular velocity `omega_b = [p, q, r]`.
Optional Baumgarte stabilization gain `k_norm > 0` pulls ``\\|q\\|`` back to 1.
"""
function quat_derivative(q::AbstractVector, omega_b::AbstractVector; k_norm::Real=false)
    FT = float(promote_type(eltype(q), eltype(omega_b), typeof(k_norm)))
    qw, qx, qy, qz = FT(q[1]), FT(q[2]), FT(q[3]), FT(q[4])
    p, q_rate, r = FT(omega_b[1]), FT(omega_b[2]), FT(omega_b[3])

    half = FT(0.5)
    dqw = -half * (qx * p + qy * q_rate + qz * r)
    dqx =  half * (qw * p + qy * r - qz * q_rate)
    dqy =  half * (qw * q_rate - qx * r + qz * p)
    dqz =  half * (qw * r + qx * q_rate - qy * p)

    k = FT(k_norm)
    if !iszero(k)
        err = one(FT) - (qw * qw + qx * qx + qy * qy + qz * qz)
        corr = k * err
        dqw += corr * qw
        dqx += corr * qx
        dqy += corr * qy
        dqz += corr * qz
    end
    return SVector{4,FT}(dqw, dqx, dqy, dqz)
end

"""
    dcm_s_from_b(alpha) -> Mat3

Direction cosine matrix ``C_{s \\leftarrow b}`` from body FRD frame to stability frame.
"""
function dcm_s_from_b(alpha::T) where {T<:Real}
    FT = float(T)
    sα, cα = sincos(FT(alpha))
    z = zero(FT)
    o = one(FT)
    return Mat3{FT}(
         cα, z, -sα,
          z, o,   z,
         sα, z,  cα,
    )
end

"""Direction cosine matrix ``C_{b \\leftarrow s}`` from stability frame to body FRD frame."""
dcm_b_from_s(alpha::Real) = transpose(dcm_s_from_b(alpha))

"""
    dcm_w_from_b(alpha, beta) -> Mat3

Direction cosine matrix ``C_{w \\leftarrow b}`` from body FRD frame to wind frame.
"""
function dcm_w_from_b(alpha::Real, beta::Real)
    FT = float(promote_type(typeof(alpha), typeof(beta)))
    sα, cα = sincos(FT(alpha))
    sβ, cβ = sincos(FT(beta))
    z = zero(FT)
    return Mat3{FT}(
        cα * cβ, -cα * sβ, -sα,
             sβ,       cβ,   z,
        sα * cβ, -sα * sβ,  cα,
    )
end

"""Direction cosine matrix ``C_{b \\leftarrow w}`` from wind frame to body FRD frame."""
dcm_b_from_w(alpha::Real, beta::Real) = transpose(dcm_w_from_b(alpha, beta))

"""
    air_angles(v_air_b::AbstractVector) -> NamedTuple{(:airspeed, :alpha, :beta)}

Compute true airspeed ``V_a`` [m/s], angle of attack ``\\alpha`` [rad], and
sideslip angle ``\\beta`` [rad] from air-relative velocity `[u, v, w]` in body FRD frame.
"""
function air_angles(v_air_b::AbstractVector)
    u, v, w = float(v_air_b[1]), float(v_air_b[2]), float(v_air_b[3])
    FT = promote_type(typeof(u), typeof(v), typeof(w))
    V = hypot(u, v, w)
    if V <= eps(FT)
        return (airspeed=zero(FT), alpha=zero(FT), beta=zero(FT))
    end
    α = atan(w, u)
    β = asin(clamp(v / V, -one(FT), one(FT)))
    return (airspeed=V, alpha=α, beta=β)
end

"""
    velocity_from_air_angles(airspeed, alpha, beta) -> Vec3

Construct body-frame air-relative velocity `[u, v, w]` [m/s] from
`(airspeed, alpha, beta)`.
"""
function velocity_from_air_angles(airspeed::Real, alpha::Real, beta::Real)
    FT = float(promote_type(typeof(airspeed), typeof(alpha), typeof(beta)))
    V = FT(airspeed)
    sα, cα = sincos(FT(alpha))
    sβ, cβ = sincos(FT(beta))
    return Vec3{FT}(V * cα * cβ, V * sβ, V * sα * cβ)
end

"""Transform vector from body FRD frame to NED frame."""
body_to_ned(e::EulerAngles, v_b::AbstractVector) = dcm_n_from_b(e) * Vec3(v_b[1], v_b[2], v_b[3])

"""Transform vector from NED frame to body FRD frame."""
ned_to_body(e::EulerAngles, v_n::AbstractVector) = dcm_b_from_n(e) * Vec3(v_n[1], v_n[2], v_n[3])

"""Transform vector from wind frame to body FRD frame."""
wind_to_body(alpha::Real, beta::Real, v_w::AbstractVector) = dcm_b_from_w(alpha, beta) * Vec3(v_w[1], v_w[2], v_w[3])

"""Transform vector from body FRD frame to wind frame."""
body_to_wind(alpha::Real, beta::Real, v_b::AbstractVector) = dcm_w_from_b(alpha, beta) * Vec3(v_b[1], v_b[2], v_b[3])
