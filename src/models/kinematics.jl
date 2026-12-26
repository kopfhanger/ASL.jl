# 6-DOF Rigid-Body Flight Dynamics (Flat Earth & Spherical Rotating Earth)

"""
    RigidBodyState{T<:Real}

13-state 6-DOF rigid-body state in flat-Earth NED + body FRD representation:
- `pos_n`: NED position `[N, E, D]` [m] (altitude `h = -D`)
- `vel_b`: body-frame velocity `[u, v, w]` [m/s]
- `quat`: body-to-NED scalar-first unit quaternion `[qw, qx, qy, qz]`
- `omega_b`: body-frame angular velocity `[p, q, r]` [rad/s]
"""
struct RigidBodyState{T<:Real}
    pos_n::Vec3{T}
    vel_b::Vec3{T}
    quat::SVector{4,T}
    omega_b::Vec3{T}
end

function RigidBodyState(;
    pos_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    vel_b::AbstractVector=Vec3(0.0, 0.0, 0.0),
    euler::Union{Nothing,EulerAngles}=nothing,
    quat::Union{Nothing,AbstractVector}=nothing,
    omega_b::AbstractVector=Vec3(0.0, 0.0, 0.0),
)
    q_vec = if quat !== nothing
        SVector{4}(float(quat[1]), float(quat[2]), float(quat[3]), float(quat[4]))
    elseif euler !== nothing
        qr = quat_n_from_b(euler)
        SVector{4}(qr.q.s, qr.q.v1, qr.q.v2, qr.q.v3)
    else
        SVector{4}(1.0, 0.0, 0.0, 0.0)
    end
    T = float(promote_type(eltype(pos_n), eltype(vel_b), eltype(q_vec), eltype(omega_b)))
    return RigidBodyState{T}(
        Vec3{T}(pos_n[1], pos_n[2], pos_n[3]),
        Vec3{T}(vel_b[1], vel_b[2], vel_b[3]),
        SVector{4,T}(q_vec),
        Vec3{T}(omega_b[1], omega_b[2], omega_b[3]),
    )
end

"""Pack `RigidBodyState` into a 13-element `SVector{13,T}` for ODE solvers."""
@inline function pack_state(s::RigidBodyState{T}) where {T}
    return SVector{13,T}(
        s.pos_n[1], s.pos_n[2], s.pos_n[3],
        s.vel_b[1], s.vel_b[2], s.vel_b[3],
        s.quat[1], s.quat[2], s.quat[3], s.quat[4],
        s.omega_b[1], s.omega_b[2], s.omega_b[3],
    )
end

"""Unpack a 13-element vector `u` into a `RigidBodyState`."""
@inline function unpack_state(u::AbstractVector{T}) where {T<:Real}
    return RigidBodyState{T}(
        Vec3{T}(u[1], u[2], u[3]),
        Vec3{T}(u[4], u[5], u[6]),
        SVector{4,T}(u[7], u[8], u[9], u[10]),
        Vec3{T}(u[11], u[12], u[13]),
    )
end

@inline function _dcm_n_from_b_quat(q::SVector{4,T}) where {T<:Real}
    nrm2 = q[1]*q[1] + q[2]*q[2] + q[3]*q[3] + q[4]*q[4]
    if nrm2 <= T(1e-24)
        return Mat3{T}(I)
    end
    inv_n = inv(sqrt(nrm2))
    qw, qx, qy, qz = q[1]*inv_n, q[2]*inv_n, q[3]*inv_n, q[4]*inv_n
    return Mat3{T}(
        1 - 2*(qy*qy + qz*qz), 2*(qx*qy + qw*qz),     2*(qx*qz - qw*qy),
        2*(qx*qy - qw*qz),     1 - 2*(qx*qx + qz*qz), 2*(qy*qz + qw*qx),
        2*(qx*qz + qw*qy),     2*(qy*qz - qw*qx),     1 - 2*(qx*qx + qy*qy),
    )
end

"""Extract `EulerAngles` from a `RigidBodyState`."""
function state_euler(s::RigidBodyState)
    C_nb = _dcm_n_from_b_quat(s.quat)
    return euler_from_dcm_b_from_n(transpose(C_nb))
end

"""
    rigid_body_rhs(s::RigidBodyState, force_b::Vec3, moment_b::Vec3,
                   mass_props::MassProperties; g::Real=G0, k_quat::Real=10.0) -> RigidBodyState

Evaluate flat-Earth 6-DOF rigid-body state derivatives.
"""
function rigid_body_rhs(
    s::RigidBodyState,
    force_b::AbstractVector,
    moment_b::AbstractVector,
    mass_props::MassProperties;
    g::Union{Nothing,Real}=nothing,
    k_quat::Union{Nothing,Real}=nothing,
)
    FT = float(promote_type(
        eltype(s.pos_n), eltype(s.vel_b), eltype(s.quat), eltype(s.omega_b),
        eltype(force_b), eltype(moment_b),
        typeof(mass_props.mass),
        g === nothing ? Bool : typeof(g),
        k_quat === nothing ? Bool : typeof(k_quat),
    ))
    g_val = g === nothing ? FT(G0) : FT(g)
    kq_val = k_quat === nothing ? FT(10) : FT(k_quat)

    C_nb = _dcm_n_from_b_quat(SVector{4,FT}(s.quat))
    C_bn = transpose(C_nb)

    v_b = Vec3{FT}(s.vel_b)
    ω_b = Vec3{FT}(s.omega_b)
    F_b = Vec3{FT}(force_b[1], force_b[2], force_b[3])
    M_b = Vec3{FT}(moment_b[1], moment_b[2], moment_b[3])

    p_dot = C_nb * v_b
    g_n = Vec3{FT}(zero(FT), zero(FT), g_val)
    v_dot = F_b / FT(mass_props.mass) + C_bn * g_n - cross(ω_b, v_b)
    q_dot = quat_derivative(SVector{4,FT}(s.quat), ω_b; k_norm=kq_val)
    J = Mat3{FT}(mass_props.inertia)
    Jinv = Mat3{FT}(mass_props.inv_inertia)
    ω_dot = Jinv * (M_b - cross(ω_b, J * ω_b))

    return RigidBodyState{FT}(p_dot, v_dot, q_dot, ω_dot)
end

"""
    spherical_earth_rhs(pos::GeodeticPosition, vel_b::AbstractVector, quat::SVector{4},
                        omega_b::AbstractVector, force_b::AbstractVector, moment_b::AbstractVector,
                        mass_props::MassProperties; k_quat::Real=10.0)

Evaluate 6-DOF rigid-body derivatives over a rotating WGS-84 ellipsoidal Earth.
"""
function spherical_earth_rhs(
    pos::GeodeticPosition,
    vel_b::AbstractVector,
    quat::SVector{4},
    omega_b::AbstractVector,
    force_b::AbstractVector,
    moment_b::AbstractVector,
    mass_props::MassProperties;
    k_quat::Union{Nothing,Real}=nothing,
    include_j2_j3::Bool=false,
)
    FT = float(promote_type(
        typeof(pos.lat), eltype(vel_b), eltype(quat), eltype(omega_b),
        eltype(force_b), eltype(moment_b), typeof(mass_props.mass),
        k_quat === nothing ? Bool : typeof(k_quat),
    ))
    kq_val = k_quat === nothing ? FT(10) : FT(k_quat)

    C_nb = _dcm_n_from_b_quat(SVector{4,FT}(quat))
    C_bn = transpose(C_nb)

    v_b = Vec3{FT}(vel_b[1], vel_b[2], vel_b[3])
    ω_b = Vec3{FT}(omega_b[1], omega_b[2], omega_b[3])
    F_b = Vec3{FT}(force_b[1], force_b[2], force_b[3])
    M_b = Vec3{FT}(moment_b[1], moment_b[2], moment_b[3])

    v_n = C_nb * v_b
    vN, vE, vD = v_n[1], v_n[2], v_n[3]

    ϕ = FT(pos.lat)
    h = FT(pos.alt)
    sϕ, cϕ = sincos(ϕ)
    rc = radii_of_curvature(ϕ)

    cϕ_safe = abs(cϕ) < FT(1e-8) ? copysign(FT(1e-8), cϕ) : cϕ
    lat_dot = vN / (rc.R_M + h)
    lon_dot = vE / ((rc.R_N + h) * cϕ_safe)
    alt_dot = -vD

    ω_ie_n = Vec3{FT}(FT(WGS84_OMEGA) * cϕ, zero(FT), -FT(WGS84_OMEGA) * sϕ)
    ω_en_n = Vec3{FT}(lon_dot * cϕ, -lat_dot, -lon_dot * sϕ)

    ω_nb_b = ω_b - C_bn * (ω_ie_n + ω_en_n)
    q_dot = quat_derivative(SVector{4,FT}(quat), ω_nb_b; k_norm=kq_val)

    g_n = if include_j2_j3
        Vec3{FT}(gravity_j2_j3_ned(GeodeticPosition{FT}(ϕ, FT(pos.lon), h)))
    else
        Vec3{FT}(zero(FT), zero(FT), gravity_wgs84(ϕ, h))
    end
    coriolis_n = cross(FT(2) * ω_ie_n + ω_en_n, v_n)
    v_dot = F_b / FT(mass_props.mass) + C_bn * (g_n - coriolis_n) - cross(ω_nb_b, v_b)

    J = Mat3{FT}(mass_props.inertia)
    Jinv = Mat3{FT}(mass_props.inv_inertia)
    ω_dot = Jinv * (M_b - cross(ω_b, J * ω_b))

    return (
        pos_dot=GeodeticPosition{FT}(lat_dot, lon_dot, alt_dot),
        vel_dot=v_dot,
        quat_dot=q_dot,
        omega_dot=ω_dot,
    )
end
