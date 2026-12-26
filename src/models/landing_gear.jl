# Landing Gear & Ground Contact Dynamics (Strut Compression, Tire Friction, Steering & Braking)

"""
    GearSide

Bitstype enum identifying the lateral brake channel of a [`GearStrut`](@ref):
- `GEAR_CENTER` (`:center`)
- `GEAR_LEFT` (`:left`)
- `GEAR_RIGHT` (`:right`)
"""
@enum GearSide::UInt8 GEAR_CENTER=0 GEAR_LEFT=1 GEAR_RIGHT=2

@doc "Center/nose/tailwheel [`GearSide`](@ref) channel (uses mean of left/right brakes)." GEAR_CENTER
@doc "Left main-gear [`GearSide`](@ref) channel (uses `brake_left`)." GEAR_LEFT
@doc "Right main-gear [`GearSide`](@ref) channel (uses `brake_right`)." GEAR_RIGHT

@inline _parse_gear_side(s::GearSide) = s
@inline function _parse_gear_side(s::Symbol)
    if s === :center
        return GEAR_CENTER
    elseif s === :left
        return GEAR_LEFT
    elseif s === :right
        return GEAR_RIGHT
    end
    throw(ArgumentError("Invalid gear side $(repr(s)); expected :center, :left, or :right"))
end

"""
    GearStrut{T<:Real}

Single landing gear strut model (GPU-compatible `isbitstype`):
- `position`: uncompressed wheel-ground contact point in body FRD frame [m] (`z > 0` is down)
- `spring_k`: vertical spring stiffness [N/m]
- `damping_c`: vertical oleo/tire damping coefficient [N·s/m]
- `mu_roll`: rolling resistance coefficient (dimensionless)
- `mu_brake`: maximum braking friction coefficient (dimensionless)
- `mu_side`: maximum lateral tire friction coefficient (dimensionless)
- `cornering_gain`: dimensionless lateral slip stiffness gain
- `steerable`: whether nose-wheel steering applies
- `braked`: whether wheel brakes apply
- `side`: [`GearSide`](@ref) (`GEAR_CENTER`, `GEAR_LEFT`, `GEAR_RIGHT`; keyword constructor also accepts `:center`, `:left`, `:right`)
"""
struct GearStrut{T<:Real}
    position::Vec3{T}
    spring_k::T
    damping_c::T
    mu_roll::T
    mu_brake::T
    mu_side::T
    cornering_gain::T
    steerable::Bool
    braked::Bool
    side::GearSide
end

function GearStrut(
    position::AbstractVector;
    spring_k::Real=80_000.0,
    damping_c::Real=8_000.0,
    mu_roll::Real=0.02,
    mu_brake::Real=0.6,
    mu_side::Real=0.7,
    cornering_gain::Real=4.0,
    steerable::Bool=false,
    braked::Bool=true,
    side::Union{GearSide,Symbol}=GEAR_CENTER,
)
    spring_k > 0 && damping_c >= 0 || throw(ArgumentError("spring_k must be > 0 and damping_c >= 0"))
    gs = _parse_gear_side(side)
    T = float(promote_type(eltype(position), typeof(spring_k), typeof(damping_c),
                           typeof(mu_roll), typeof(mu_brake), typeof(mu_side), typeof(cornering_gain)))
    return GearStrut{T}(
        Vec3{T}(position[1], position[2], position[3]),
        T(spring_k), T(damping_c), T(mu_roll), T(mu_brake), T(mu_side), T(cornering_gain),
        steerable, braked, gs,
    )
end

"""
    LandingGearSet{N,T<:Real}

Stack-allocated collection of `N` landing gear struts.
"""
struct LandingGearSet{N,T<:Real}
    struts::NTuple{N,GearStrut{T}}
end

"""
    tricycle_gear(; nose_pos, main_x, main_y, main_z, nose_k, nose_c, main_k, main_c, ...)

Construct a standard 3-strut tricycle landing gear set (steerable nose gear + left/right braked main gear).
"""
function tricycle_gear(;
    nose_pos::AbstractVector=Vec3(2.0, 0.0, 1.2),
    main_x::Real=-0.5,
    main_y::Real=1.5,
    main_z::Real=1.2,
    nose_k::Real=60_000.0,
    nose_c::Real=6_000.0,
    main_k::Real=100_000.0,
    main_c::Real=10_000.0,
    mu_roll::Real=0.02,
    mu_brake::Real=0.6,
    mu_side::Real=0.7,
)
    nose  = GearStrut(nose_pos; spring_k=nose_k, damping_c=nose_c, mu_roll=mu_roll, mu_brake=mu_brake,
                      mu_side=mu_side, steerable=true, braked=false, side=:center)
    left  = GearStrut(Vec3(main_x, -abs(main_y), main_z); spring_k=main_k, damping_c=main_c,
                      mu_roll=mu_roll, mu_brake=mu_brake, mu_side=mu_side, steerable=false, braked=true, side=:left)
    right = GearStrut(Vec3(main_x,  abs(main_y), main_z); spring_k=main_k, damping_c=main_c,
                      mu_roll=mu_roll, mu_brake=mu_brake, mu_side=mu_side, steerable=false, braked=true, side=:right)
    T = promote_type(typeof(nose.spring_k), typeof(left.spring_k), typeof(right.spring_k))
    return LandingGearSet{3,T}((
        GearStrut{T}(Vec3{T}(nose.position), T(nose.spring_k), T(nose.damping_c), T(nose.mu_roll),
                     T(nose.mu_brake), T(nose.mu_side), T(nose.cornering_gain), nose.steerable, nose.braked, nose.side),
        GearStrut{T}(Vec3{T}(left.position), T(left.spring_k), T(left.damping_c), T(left.mu_roll),
                     T(left.mu_brake), T(left.mu_side), T(left.cornering_gain), left.steerable, left.braked, left.side),
        GearStrut{T}(Vec3{T}(right.position), T(right.spring_k), T(right.damping_c), T(right.mu_roll),
                     T(right.mu_brake), T(right.mu_side), T(right.cornering_gain), right.steerable, right.braked, right.side),
    ))
end

"""
    GearControls{T<:Real}

Ground maneuvering controls:
- `steering`: nose-wheel steering angle [rad] (positive = turn right)
- `brake_left`, `brake_right`: normalized brake commands in `[0, 1]`
- `deployed`: `true` if gear is extended, `false` if retracted
"""
struct GearControls{T<:Real}
    steering::T
    brake_left::T
    brake_right::T
    deployed::Bool
end

function GearControls(;
    steering::Real=0.0,
    brake::Real=0.0,
    brake_left::Union{Nothing,Real}=nothing,
    brake_right::Union{Nothing,Real}=nothing,
    deployed::Bool=true,
)
    bl = isnothing(brake_left) ? brake : brake_left
    br = isnothing(brake_right) ? brake : brake_right
    T = float(promote_type(typeof(steering), typeof(bl), typeof(br)))
    return GearControls{T}(T(steering), T(bl), T(br), deployed)
end

"""
    strut_wrench(strut::GearStrut, s::RigidBodyState, gc::GearControls;
                 cg=Vec3(0.0, 0.0, 0.0), ground_elevation=0.0, v_eps=0.5)
        -> NamedTuple{(:force_b, :moment_b, :compression, :in_contact)}

Compute ground reaction force [N] and moment about CG [N·m] in body FRD frame for one strut.
Smoothly regularized at low ground speed via `v_eps` [m/s] for numerical stability and AD friendliness.
"""
function strut_wrench(
    strut::GearStrut,
    s::RigidBodyState,
    gc::GearControls;
    cg::Union{Nothing,AbstractVector}=nothing,
    ground_elevation::Real=false,
    v_eps::Union{Nothing,Real}=nothing,
)
    v_eps === nothing || v_eps > 0 || throw(ArgumentError("v_eps must be positive, got $v_eps"))
    FT = float(promote_type(
        typeof(strut.spring_k), eltype(s.pos_n), typeof(gc.steering),
        cg === nothing ? Bool : eltype(cg),
        typeof(ground_elevation),
        v_eps === nothing ? Bool : typeof(v_eps),
    ))
    z3 = Vec3{FT}(zero(FT), zero(FT), zero(FT))
    if !gc.deployed
        return (force_b=z3, moment_b=z3, compression=zero(FT), in_contact=false)
    end

    C_nb = _dcm_n_from_b_quat(SVector{4,FT}(s.quat))
    C_bn = transpose(C_nb)

    cg_v = cg === nothing ? z3 : Vec3{FT}(cg[1], cg[2], cg[3])
    r_arm = Vec3{FT}(strut.position) - cg_v
    p_w_n = Vec3{FT}(s.pos_n) + C_nb * r_arm
    ground_D = -FT(ground_elevation)
    compression = p_w_n[3] - ground_D

    if compression <= zero(FT)
        return (force_b=z3, moment_b=z3, compression=zero(FT), in_contact=false)
    end

    # Contact point velocity in NED
    v_w_b = Vec3{FT}(s.vel_b) + cross(Vec3{FT}(s.omega_b), r_arm)
    v_w_n = C_nb * v_w_b
    comp_rate = v_w_n[3]

    # Normal reaction force (cannot pull aircraft into ground)
    F_N = max(FT(strut.spring_k) * compression + FT(strut.damping_c) * comp_rate, zero(FT))
    if F_N <= zero(FT)
        return (force_b=z3, moment_b=z3, compression=compression, in_contact=true)
    end

    # Wheel heading unit vectors in NED horizontal plane
    # Project body +x axis onto horizontal plane
    bx_n = Vec3{FT}(C_nb[1, 1], C_nb[2, 1], zero(FT))
    bx_norm = hypot(bx_n[1], bx_n[2])
    hx, hy = if bx_norm > FT(1e-6)
        bx_n[1] / bx_norm, bx_n[2] / bx_norm
    else
        one(FT), zero(FT)
    end

    # Apply steering rotation about +D (clockwise from North)
    δs = strut.steerable ? FT(gc.steering) : zero(FT)
    sδ, cδ = sincos(δs)
    ex_n = Vec3{FT}(cδ * hx - sδ * hy, sδ * hx + cδ * hy, zero(FT))
    ey_n = Vec3{FT}(-ex_n[2], ex_n[1], zero(FT))

    v_x = dot(v_w_n, ex_n)
    v_y = dot(v_w_n, ey_n)
    ve = v_eps === nothing ? FT(0.5) : FT(v_eps)

    # Effective longitudinal friction coefficient
    brake_cmd = if !strut.braked
        zero(FT)
    elseif strut.side === GEAR_LEFT
        clamp(FT(gc.brake_left), zero(FT), one(FT))
    elseif strut.side === GEAR_RIGHT
        clamp(FT(gc.brake_right), zero(FT), one(FT))
    else
        clamp(FT(0.5) * (FT(gc.brake_left) + FT(gc.brake_right)), zero(FT), one(FT))
    end
    μ_x = max(FT(strut.mu_roll), zero(FT)) + brake_cmd * max(FT(strut.mu_brake) - max(FT(strut.mu_roll), zero(FT)), zero(FT))
    μ_y = max(FT(strut.mu_side), zero(FT))

    F_x = -μ_x * F_N * tanh(v_x / ve)
    v_scale = max(abs(v_x), ve)
    F_y = -μ_y * F_N * tanh(FT(strut.cornering_gain) * v_y / v_scale)

    # Combined-slip friction ellipse saturation
    if μ_x > zero(FT) && μ_y > zero(FT)
        nx_f = F_x / (μ_x * F_N)
        ny_f = F_y / (μ_y * F_N)
        ell = hypot(nx_f, ny_f)
        if ell > one(FT)
            inv_ell = one(FT) / ell
            F_x *= inv_ell
            F_y *= inv_ell
        end
    end

    F_n = F_x * ex_n + F_y * ey_n + Vec3{FT}(zero(FT), zero(FT), -F_N)
    F_b = C_bn * F_n
    # Effective moment arm accounts for vertical strut compression along NED +D
    r_contact = r_arm - C_bn * Vec3{FT}(zero(FT), zero(FT), compression)
    M_b = cross(r_contact, F_b)
    return (force_b=F_b, moment_b=M_b, compression=compression, in_contact=true)
end

"""
    landing_gear_wrench(gear::LandingGearSet, s::RigidBodyState, gc::GearControls=GearControls();
                        cg=Vec3(0.0, 0.0, 0.0), ground_elevation=0.0, v_eps=0.5)
        -> NamedTuple{(:force_b, :moment_b, :weight_on_wheels, :max_compression)}

Sum ground contact forces and moments over all struts in `gear`.
"""
function landing_gear_wrench(
    gear::LandingGearSet{N,TG},
    s::RigidBodyState,
    gc::Union{Nothing,GearControls}=nothing;
    cg::Union{Nothing,AbstractVector}=nothing,
    ground_elevation::Real=false,
    v_eps::Union{Nothing,Real}=nothing,
) where {N,TG}
    FT = float(promote_type(
        TG, eltype(s.pos_n),
        gc === nothing ? Bool : typeof(gc.steering),
        cg === nothing ? Bool : eltype(cg),
        typeof(ground_elevation),
        v_eps === nothing ? Bool : typeof(v_eps),
    ))
    gctrl = gc === nothing ? GearControls{FT}(zero(FT), zero(FT), zero(FT), true) : gc
    F_tot = Vec3{FT}(zero(FT), zero(FT), zero(FT))
    M_tot = Vec3{FT}(zero(FT), zero(FT), zero(FT))
    wow = false
    max_comp = zero(FT)
    for i in 1:N
        w = strut_wrench(gear.struts[i], s, gctrl; cg=cg, ground_elevation=ground_elevation, v_eps=v_eps)
        F_tot = F_tot + w.force_b
        M_tot = M_tot + w.moment_b
        wow = wow || w.in_contact
        max_comp = max(max_comp, w.compression)
    end
    return (force_b=F_tot, moment_b=M_tot, weight_on_wheels=wow, max_compression=max_comp)
end

"""
    gear_min_clearance(gear::LandingGearSet, s::RigidBodyState;
                       cg=Vec3(0.0, 0.0, 0.0), ground_elevation=0.0) -> Real

Compute signed minimum height clearance [m] of all gear struts above `ground_elevation`.
Positive when all wheels are airborne; negative when at least one strut is compressed.
Suitable as the condition function for `OrdinaryDiffEq` `ContinuousCallback` to pinpoint
touchdown (`affect!`) and liftoff (`affect_neg!`) events.
"""
function gear_min_clearance(
    gear::LandingGearSet{N,TG},
    s::RigidBodyState;
    cg::Union{Nothing,AbstractVector}=nothing,
    ground_elevation::Real=false,
) where {N,TG}
    FT = float(promote_type(TG, eltype(s.pos_n), cg === nothing ? Bool : eltype(cg), typeof(ground_elevation)))
    C_nb = _dcm_n_from_b_quat(SVector{4,FT}(s.quat))
    cg_v = cg === nothing ? Vec3{FT}(zero(FT), zero(FT), zero(FT)) : Vec3{FT}(cg[1], cg[2], cg[3])
    ground_D = -FT(ground_elevation)
    min_clr = FT(Inf)
    for i in 1:N
        r_arm = Vec3{FT}(gear.struts[i].position) - cg_v
        p_w_n = Vec3{FT}(s.pos_n) + C_nb * r_arm
        clr = ground_D - p_w_n[3]
        min_clr = min(min_clr, clr)
    end
    return min_clr
end
