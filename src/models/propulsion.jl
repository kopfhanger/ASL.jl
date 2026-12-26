# Propulsion Models (Jet, Tabulated Jet, Rocket)

"""Abstract supertype for all propulsion models."""
abstract type AbstractPropulsionModel end

const _RHO0_ISA = 1.225

"""
    SimpleJetEngine{T<:Real}

Analytical turbofan/turbojet thrust model with density-lapse and Mach scaling:
``T = \\text{throttle} \\cdot T_{\\max,\\text{sl}} \\cdot (\\rho / \\rho_0)^{n_\\rho} \\cdot (1 + k_M M)``.
- `T_max_sl`: sea-level static maximum thrust [N]
- `n_rho`: density lapse exponent (default `0.7`)
- `k_mach`: linear Mach thrust factor (default `0.0`)
- `tsfc`: thrust-specific fuel consumption [kg/(N·s)]
- `position`: engine thrust application point in body frame [m]
- `direction`: unit thrust vector in body FRD frame (default `[1, 0, 0]`)
"""
struct SimpleJetEngine{T<:Real} <: AbstractPropulsionModel
    T_max_sl::T
    n_rho::T
    k_mach::T
    tsfc::T
    position::Vec3{T}
    direction::Vec3{T}
end

function SimpleJetEngine(;
    T_max_sl::Real,
    n_rho::Real=0.7,
    k_mach::Real=0.0,
    tsfc::Real=2.0e-5,
    position::AbstractVector=Vec3(0.0, 0.0, 0.0),
    direction::AbstractVector=Vec3(1.0, 0.0, 0.0),
)
    T_max_sl >= 0 || throw(ArgumentError("T_max_sl must be non-negative, got $T_max_sl"))
    tsfc >= 0 || throw(ArgumentError("tsfc must be non-negative, got $tsfc"))
    T = float(promote_type(typeof(T_max_sl), typeof(n_rho), typeof(k_mach),
                           typeof(tsfc), eltype(position), eltype(direction)))
    d_raw = Vec3{T}(direction[1], direction[2], direction[3])
    norm(d_raw) > zero(T) || throw(ArgumentError("direction must be non-zero"))
    dir = normalize(d_raw)
    pos = Vec3{T}(position[1], position[2], position[3])
    return SimpleJetEngine{T}(T(T_max_sl), T(n_rho), T(k_mach), T(tsfc), pos, dir)
end

"""
    TableJetEngine{T<:Real, TB<:LookupTable{2}}

Tabulated jet engine model backed by a 2D `LookupTable(Mach, Altitude)` returning
normalized thrust ratio relative to `T_max_sl`.
- `altitude_scale`: multiplier converting altitude [m] to table altitude units (e.g. `3.280839895` for feet)
"""
struct TableJetEngine{T<:Real,TB<:LookupTable{2}} <: AbstractPropulsionModel
    T_max_sl::T
    table::TB
    altitude_scale::T
    tsfc::T
    position::Vec3{T}
    direction::Vec3{T}
end

function TableJetEngine(
    T_max_sl::Real,
    table::LookupTable{2};
    altitude_scale::Real=1.0,
    tsfc::Real=2.0e-5,
    position::AbstractVector=Vec3(0.0, 0.0, 0.0),
    direction::AbstractVector=Vec3(1.0, 0.0, 0.0),
)
    T_max_sl >= 0 || throw(ArgumentError("T_max_sl must be non-negative, got $T_max_sl"))
    tsfc >= 0 || throw(ArgumentError("tsfc must be non-negative, got $tsfc"))
    T = float(promote_type(typeof(T_max_sl), typeof(altitude_scale),
                           typeof(tsfc), eltype(position), eltype(direction)))
    d_raw = Vec3{T}(direction[1], direction[2], direction[3])
    norm(d_raw) > zero(T) || throw(ArgumentError("direction must be non-zero"))
    dir = normalize(d_raw)
    pos = Vec3{T}(position[1], position[2], position[3])
    return TableJetEngine{T,typeof(table)}(T(T_max_sl), table, T(altitude_scale), T(tsfc), pos, dir)
end

"""
    RocketMotor{T<:Real}

Constant-thrust rocket motor with finite `burn_time` [s] and specific impulse `isp` [s].
"""
struct RocketMotor{T<:Real} <: AbstractPropulsionModel
    thrust::T
    isp::T
    burn_time::T
    position::Vec3{T}
    direction::Vec3{T}
end

function RocketMotor(;
    thrust::Real,
    isp::Real=250.0,
    burn_time::Real=Inf,
    position::AbstractVector=Vec3(0.0, 0.0, 0.0),
    direction::AbstractVector=Vec3(1.0, 0.0, 0.0),
)
    thrust >= 0 || throw(ArgumentError("thrust must be non-negative, got $thrust"))
    isp > 0 || throw(ArgumentError("isp must be positive, got $isp"))
    burn_time >= 0 || throw(ArgumentError("burn_time must be non-negative, got $burn_time"))
    T = float(promote_type(typeof(thrust), typeof(isp), typeof(burn_time),
                           eltype(position), eltype(direction)))
    d_raw = Vec3{T}(direction[1], direction[2], direction[3])
    norm(d_raw) > zero(T) || throw(ArgumentError("direction must be non-zero"))
    dir = normalize(d_raw)
    pos = Vec3{T}(position[1], position[2], position[3])
    return RocketMotor{T}(T(thrust), T(isp), T(burn_time), pos, dir)
end

"""
    propulsion_wrench(eng::AbstractPropulsionModel, throttle::Real, air::AirData,
                      atm::AtmosphereState, alt::Real; cg=Vec3(0.0, 0.0, 0.0), t=0.0)
        -> NamedTuple{(:force_b, :moment_b, :fuel_flow)}

Compute propulsion force [N] and moment about CG [N·m] in body FRD frame, plus
positive fuel mass flow rate `fuel_flow` [kg/s].
"""
function propulsion_wrench(
    eng::SimpleJetEngine,
    throttle::Real,
    air::AirData,
    atm::AtmosphereState,
    alt::Real;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    t::Real=0.0,
)
    FT = float(promote_type(typeof(eng.T_max_sl), typeof(throttle), typeof(air.mach), typeof(atm.density), eltype(cg)))
    δ_t = clamp(FT(throttle), zero(FT), one(FT))
    σ = max(FT(atm.density) / FT(_RHO0_ISA), zero(FT))
    T_mag = δ_t * FT(eng.T_max_sl) * (σ^FT(eng.n_rho)) * max(one(FT) + FT(eng.k_mach) * FT(air.mach), zero(FT))
    F_b = T_mag * Vec3{FT}(eng.direction)
    r_arm = Vec3{FT}(eng.position) - Vec3{FT}(cg[1], cg[2], cg[3])
    M_b = cross(r_arm, F_b)
    mdot = T_mag * FT(eng.tsfc)
    return (force_b=F_b, moment_b=M_b, fuel_flow=mdot)
end

function propulsion_wrench(
    eng::TableJetEngine,
    throttle::Real,
    air::AirData,
    atm::AtmosphereState,
    alt::Real;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    t::Real=0.0,
)
    FT = float(promote_type(typeof(eng.T_max_sl), eltype(eng.table), typeof(throttle), typeof(air.mach), typeof(alt), eltype(cg)))
    δ_t = clamp(FT(throttle), zero(FT), one(FT))
    k_tbl = max(FT(eng.table(FT(air.mach), FT(alt) * FT(eng.altitude_scale))), zero(FT))
    T_mag = δ_t * FT(eng.T_max_sl) * k_tbl
    F_b = T_mag * Vec3{FT}(eng.direction)
    r_arm = Vec3{FT}(eng.position) - Vec3{FT}(cg[1], cg[2], cg[3])
    M_b = cross(r_arm, F_b)
    mdot = T_mag * FT(eng.tsfc)
    return (force_b=F_b, moment_b=M_b, fuel_flow=mdot)
end

function propulsion_wrench(
    eng::RocketMotor,
    throttle::Real,
    air::AirData,
    atm::AtmosphereState,
    alt::Real;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    t::Real=0.0,
)
    FT = float(promote_type(typeof(eng.thrust), typeof(throttle), typeof(t), eltype(cg)))
    active = (FT(t) >= zero(FT)) && (FT(t) <= FT(eng.burn_time))
    δ_t = active ? clamp(FT(throttle), zero(FT), one(FT)) : zero(FT)
    T_mag = δ_t * FT(eng.thrust)
    F_b = T_mag * Vec3{FT}(eng.direction)
    r_arm = Vec3{FT}(eng.position) - Vec3{FT}(cg[1], cg[2], cg[3])
    M_b = cross(r_arm, F_b)
    mdot = T_mag / (FT(eng.isp) * FT(G0))
    return (force_b=F_b, moment_b=M_b, fuel_flow=mdot)
end
