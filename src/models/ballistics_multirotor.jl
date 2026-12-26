# Spin-Stabilized 6-DOF Ballistic Projectile, TVC Launch Vehicle & Multirotor Extensions

# ---------------------------------------------------------------------------
# 1. Spin-Stabilized 6-DOF Aerodynamic Projectile (Magnus + Mach Tables)
# ---------------------------------------------------------------------------

"""
    ProjectileModel{T<:Real, TCD, TCL, TCM}

6-DOF spin-stabilized aerodynamic projectile / guided munition model:
- `mass`: `MassProperties`
- `d_ref`: reference caliber/diameter [m]
- `S_ref`: reference cross-sectional area ``\\pi d^2 / 4`` [m²]
- `CD_table`: 1D `LookupTable(Mach)` for zero-yaw drag coefficient ``C_{D0}(M)``
- `CD_alpha2`: induced drag factor ``C_{D\\alpha^2}``
- `CL_alpha_table`: 1D `LookupTable(Mach)` for lift-curve slope ``C_{L\\alpha}(M)``
- `CM_alpha_table`: 1D `LookupTable(Mach)` for overturning pitching-moment slope ``C_{m\\alpha}(M)``
- `C_mq`: pitch/yaw damping derivative ``C_{mq} + C_{m\\dot{\\alpha}}`` (< 0 for stability)
- `C_lp`: axial roll-spin damping derivative ``C_{lp}`` (< 0)
- `C_ypa`: Magnus force derivative ``C_{Y,p\\alpha}``
- `C_npa`: Magnus moment derivative ``C_{n,p\\alpha}``
"""
struct ProjectileModel{T<:Real,TCD<:LookupTable{1},TCL<:LookupTable{1},TCM<:LookupTable{1}}
    mass::MassProperties{T}
    d_ref::T
    S_ref::T
    CD_table::TCD
    CD_alpha2::T
    CL_alpha_table::TCL
    CM_alpha_table::TCM
    C_mq::T
    C_lp::T
    C_ypa::T
    C_npa::T
end

function ProjectileModel(
    mass::MassProperties,
    d_ref::Real;
    CD_table::LookupTable{1},
    CL_alpha_table::LookupTable{1},
    CM_alpha_table::LookupTable{1},
    CD_alpha2::Real=2.5,
    C_mq::Real=-12.0,
    C_lp::Real=-0.025,
    C_ypa::Real=0.0,
    C_npa::Real=0.35,
)
    d_ref > 0 || throw(ArgumentError("d_ref must be > 0"))
    T = float(promote_type(
        typeof(mass.mass), typeof(d_ref), typeof(CD_alpha2),
        typeof(C_mq), typeof(C_lp), typeof(C_ypa), typeof(C_npa),
    ))
    S = T(π) * T(d_ref)^2 / T(4)
    return ProjectileModel{T,typeof(CD_table),typeof(CL_alpha_table),typeof(CM_alpha_table)}(
        MassProperties{T}(T(mass.mass), Vec3{T}(mass.cg), Mat3{T}(mass.inertia), Mat3{T}(mass.inv_inertia)),
        T(d_ref), S, CD_table, T(CD_alpha2), CL_alpha_table, CM_alpha_table,
        T(C_mq), T(C_lp), T(C_ypa), T(C_npa),
    )
end

"""
    projectile_wrench(proj::ProjectileModel, air::AirData, v_air_b::AbstractVector,
                      omega_b::AbstractVector) -> NamedTuple{(:force_b, :moment_b)}

Compute body-frame aerodynamic force and moment for a spin-stabilized axisymmetric
projectile, including Mach-dependent drag/lift/overturning moment, roll/pitch damping,
and Magnus force/moment.
"""
function projectile_wrench(
    proj::ProjectileModel,
    air::AirData,
    v_air_b::AbstractVector,
    omega_b::AbstractVector,
)
    FT = float(promote_type(typeof(proj.d_ref), typeof(air.airspeed), eltype(v_air_b), eltype(omega_b)))
    V = FT(air.airspeed)
    qbar = FT(air.qbar)
    M = FT(air.mach)
    S = FT(proj.S_ref)
    d = FT(proj.d_ref)
    qS = qbar * S

    if V <= FT(1e-3)
        z3 = Vec3{FT}(zero(FT), zero(FT), zero(FT))
        return (force_b=z3, moment_b=z3)
    end

    u, v, w = FT(v_air_b[1]), FT(v_air_b[2]), FT(v_air_b[3])
    p, q, r = FT(omega_b[1]), FT(omega_b[2]), FT(omega_b[3])
    v_hat = Vec3{FT}(u / V, v / V, w / V)
    x_hat = Vec3{FT}(one(FT), zero(FT), zero(FT))

    # Total angle-of-attack sine/vector: α_vec = v_hat - (v_hat·x_hat) x_hat = [0, v/V, w/V]
    α_cross = Vec3{FT}(zero(FT), v_hat[2], v_hat[3])
    sin_α2 = α_cross[2]^2 + α_cross[3]^2

    CD0 = FT(proj.CD_table(M))
    CLa = FT(proj.CL_alpha_table(M))
    CMa = FT(proj.CM_alpha_table(M))

    # Axial drag + normal lift + Magnus force (p * (x_hat × α_vec))
    CD = CD0 + FT(proj.CD_alpha2) * sin_α2
    p_spin = p * d / (FT(2) * V)
    q_hat = q * d / (FT(2) * V)
    r_hat = r * d / (FT(2) * V)

    F_drag = -qS * CD * v_hat
    # Lift strictly orthogonal to v_hat: (x_hat - (x_hat·v_hat) v_hat) has magnitude sin(α)
    # and eliminates spurious +C_Lα sin²(α) induced-drag double-counting.
    x_perp_v = x_hat - dot(x_hat, v_hat) * v_hat
    F_lift = qS * CLa * x_perp_v
    F_magnus = qS * FT(proj.C_ypa) * p_spin * cross(x_hat, α_cross)
    F_b = F_drag + F_lift + F_magnus

    # Moments: overturning C_mα (α_vec × x_hat), pitch/yaw damping, spin damping, Magnus moment
    M_overturn = qS * d * CMa * cross(α_cross, x_hat)
    M_damp = qS * d * Vec3{FT}(FT(proj.C_lp) * p_spin, FT(proj.C_mq) * q_hat, FT(proj.C_mq) * r_hat)
    M_magnus = qS * d * FT(proj.C_npa) * p_spin * α_cross
    M_b = M_overturn + M_damp + M_magnus

    return (force_b=F_b, moment_b=M_b)
end

"""
    projectile_rhs(u::SVector{13}, proj::ProjectileModel;
                   wind_n=Vec3(0.0, 0.0, 0.0), delta_T=0.0, g=G0) -> SVector{13}

Zero-allocation, AD-friendly 6-DOF ODE right-hand side for a spin-stabilized projectile.
"""
function projectile_rhs(
    u::SVector{13},
    proj::ProjectileModel;
    wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    delta_T::Real=0.0,
    g::Real=G0,
)
    s = unpack_state(u)
    alt = -s.pos_n[3]
    atm = isa_atmosphere(alt; delta_T=delta_T)
    C_bn = transpose(_dcm_n_from_b_quat(s.quat))
    v_air_b = s.vel_b - C_bn * Vec3(wind_n[1], wind_n[2], wind_n[3])
    air = air_data(v_air_b, atm)
    w = projectile_wrench(proj, air, v_air_b, s.omega_b)
    ds = rigid_body_rhs(s, w.force_b, w.moment_b, proj.mass; g=g)
    return pack_state(ds)
end

# ---------------------------------------------------------------------------
# 2. Gimbaled Thrust-Vector-Control (TVC) Rocket Wrench
# ---------------------------------------------------------------------------

"""
    tvc_wrench(motor::RocketMotor, throttle::Real, gimbal_pitch::Real, gimbal_yaw::Real;
               cg=Vec3(0.0, 0.0, 0.0), t=0.0) -> NamedTuple{(:force_b, :moment_b, :fuel_flow)}

Compute 3D gimbaled rocket thrust force and control torque about `cg`.
"""
function tvc_wrench(
    motor::RocketMotor,
    throttle::Real,
    gimbal_pitch::Real,
    gimbal_yaw::Real;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    t::Real=0.0,
)
    FT = float(promote_type(typeof(motor.thrust), typeof(throttle), typeof(gimbal_pitch), typeof(gimbal_yaw), eltype(cg), typeof(t)))
    active = (FT(t) >= zero(FT)) && (FT(t) <= FT(motor.burn_time))
    δ_t = active ? clamp(FT(throttle), zero(FT), one(FT)) : zero(FT)
    T_mag = δ_t * FT(motor.thrust)

    sp, cp = sincos(FT(gimbal_pitch))
    sy, cy = sincos(FT(gimbal_yaw))
    d0 = Vec3{FT}(motor.direction)
    # Apply gimbal rotation R_z(yaw) * R_y(pitch) to nominal motor.direction
    dy_x = cp * d0[1] + sp * d0[3]
    dy_y = d0[2]
    dy_z = -sp * d0[1] + cp * d0[3]
    dir = Vec3{FT}(cy * dy_x - sy * dy_y, sy * dy_x + cy * dy_y, dy_z)
    F_b = T_mag * dir
    r_arm = Vec3{FT}(motor.position) - Vec3{FT}(cg[1], cg[2], cg[3])
    M_b = cross(r_arm, F_b)
    mdot = T_mag / (FT(motor.isp) * FT(G0))
    return (force_b=F_b, moment_b=M_b, fuel_flow=mdot)
end

# ---------------------------------------------------------------------------
# 3. Multirotor Mixer & Wrench (Quadrotor / Hexarotor -> SO(3) Control Ready)
# ---------------------------------------------------------------------------

"""
    MultirotorModel{N,T<:Real}

N-rotor vertical takeoff & landing (VTOL) airframe model in FRD body frame:
- `mass`: `MassProperties`
- `rotor_pos`: `NTuple{N,Vec3{T}}` rotor hub positions relative to CG [m]
- `spin_dir`: `NTuple{N,T}` (`+1` for CW from above, `-1` for CCW)
- `k_thrust`: thrust coefficient [N / (rad/s)²] (or normalized `[0,1]` thrust if `omega_sq` is thrust)
- `k_torque`: reaction-torque-to-thrust ratio [m] (`tau_z = -spin_dir * k_torque * T_i`)
- `drag_linear`: lumped translational fuselage drag [N·s/m]
"""
struct MultirotorModel{N,T<:Real}
    mass::MassProperties{T}
    rotor_pos::NTuple{N,Vec3{T}}
    spin_dir::NTuple{N,T}
    k_thrust::T
    k_torque::T
    drag_linear::T
end

"""
    quadrotor_x(; mass=1.5, arm_length=0.25, Ixx=0.02, Iyy=0.02, Izz=0.04,
                k_thrust=1.0, k_torque=0.02, drag_linear=0.1) -> MultirotorModel{4}

Construct a standard symmetric X-configuration quadrotor in body FRD frame.
"""
function quadrotor_x(;
    mass::Real=1.5,
    arm_length::Real=0.25,
    Ixx::Real=0.02,
    Iyy::Real=0.02,
    Izz::Real=0.04,
    k_thrust::Real=1.0,
    k_torque::Real=0.02,
    drag_linear::Real=0.1,
)
    T = float(promote_type(
        typeof(mass), typeof(arm_length), typeof(Ixx), typeof(Iyy), typeof(Izz),
        typeof(k_thrust), typeof(k_torque), typeof(drag_linear),
    ))
    mp = MassProperties(T(mass), T(Ixx), T(Iyy), T(Izz))
    d = T(arm_length) / sqrt(T(2))
    # Front-right, Rear-left, Front-left, Rear-right
    pos = (
        Vec3{T}( d,  d, zero(T)),
        Vec3{T}(-d, -d, zero(T)),
        Vec3{T}( d, -d, zero(T)),
        Vec3{T}(-d,  d, zero(T)),
    )
    spins = (one(T), one(T), -one(T), -one(T))
    return MultirotorModel{4,T}(mp, pos, spins, T(k_thrust), T(k_torque), T(drag_linear))
end

"""
    multirotor_wrench(mr::MultirotorModel{N}, rotor_cmds::AbstractVector, vel_b::AbstractVector)
        -> NamedTuple{(:force_b, :moment_b)}

Compute body FRD force and moment from `N` rotor thrust commands (producing `-z_b` lift).
By Newton's third law, a rotor spinning CW from above (`spin_dir = +1`, angular momentum along `+z_b`)
exerts an aerodynamic reaction torque on the airframe along `-z_b`.
"""
function multirotor_wrench(
    mr::MultirotorModel{N},
    rotor_cmds::AbstractVector,
    vel_b::AbstractVector=Vec3(0.0, 0.0, 0.0),
) where {N}
    FT = float(promote_type(typeof(mr.k_thrust), eltype(rotor_cmds), eltype(vel_b)))
    Fz = zero(FT)
    Mx = zero(FT)
    My = zero(FT)
    Mz = zero(FT)
    for i in 1:N
        Ti = max(FT(rotor_cmds[i]), zero(FT)) * FT(mr.k_thrust)
        Fz -= Ti
        # r × [0, 0, -Ti] = [-r_y * Ti, r_x * Ti, 0]
        r = mr.rotor_pos[i]
        Mx -= FT(r[2]) * Ti
        My += FT(r[1]) * Ti
        Mz -= FT(mr.spin_dir[i]) * FT(mr.k_torque) * Ti
    end
    kd = FT(mr.drag_linear)
    F_b = Vec3{FT}(-kd * FT(vel_b[1]), -kd * FT(vel_b[2]), Fz - kd * FT(vel_b[3]))
    M_b = Vec3{FT}(Mx, My, Mz)
    return (force_b=F_b, moment_b=M_b)
end
