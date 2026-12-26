# Composite Fixed-Wing Aircraft Model & SciML ODE Interface

"""
    AircraftModel{M, A, P, G}

Composite fixed-wing aircraft physical model combining mass, aerodynamics, propulsion,
and optional landing gear (`gear = nothing` for airborne-only models).
"""
struct AircraftModel{M<:MassProperties,A<:AbstractAeroModel,P<:AbstractPropulsionModel,G}
    mass::M
    aero::A
    propulsion::P
    gear::G
end

AircraftModel(mass::MassProperties, aero::AbstractAeroModel, propulsion::AbstractPropulsionModel) =
    AircraftModel(mass, aero, propulsion, nothing)

"""
    aircraft_rhs(u::SVector{13}, model::AircraftModel, ctrl::ControlDeflections,
                 throttle::Real, t::Real=0.0;
                 gear_ctrl=GearControls(), ground_elevation=0.0,
                 wind_n=Vec3(0.0, 0.0, 0.0), delta_T=0.0) -> SVector{13}

Pure, zero-allocation, AD-friendly 6-DOF aircraft ODE right-hand side (with optional landing gear).
"""
function aircraft_rhs(
    u::SVector{13},
    model::AircraftModel,
    ctrl::ControlDeflections,
    throttle::Real,
    t::Real=false;
    gear_ctrl::Union{Nothing,GearControls}=nothing,
    ground_elevation::Union{Nothing,Real}=nothing,
    wind_n::Union{Nothing,AbstractVector}=nothing,
    delta_T::Union{Nothing,Real}=nothing,
)
    FT = float(promote_type(
        eltype(u), typeof(model.mass.mass), typeof(ctrl.elevator),
        typeof(throttle), typeof(t),
        ground_elevation === nothing ? Bool : typeof(ground_elevation),
        wind_n === nothing ? Bool : eltype(wind_n),
        delta_T === nothing ? Bool : typeof(delta_T),
    ))
    ge = ground_elevation === nothing ? zero(FT) : FT(ground_elevation)
    wn = wind_n === nothing ? Vec3{FT}(zero(FT), zero(FT), zero(FT)) : Vec3{FT}(wind_n[1], wind_n[2], wind_n[3])
    dT = delta_T === nothing ? zero(FT) : FT(delta_T)
    gctrl = gear_ctrl === nothing ? GearControls{FT}(zero(FT), zero(FT), zero(FT), false) : gear_ctrl

    s = unpack_state(u)
    alt = -FT(s.pos_n[3])
    agl = alt - ge
    atm = isa_atmosphere(alt; delta_T=dT)

    C_bn = transpose(_dcm_n_from_b_quat(SVector{4,FT}(s.quat)))
    v_air_b = Vec3{FT}(s.vel_b) - C_bn * wn
    air = air_data(v_air_b, atm)

    aero_w = aero_wrench(model.aero, air, s.omega_b, ctrl; cg=model.mass.cg, agl=agl)
    prop_w = propulsion_wrench(model.propulsion, FT(throttle), air, atm, alt; cg=model.mass.cg, t=FT(t))

    F_total = aero_w.force_b + prop_w.force_b
    M_total = aero_w.moment_b + prop_w.moment_b

    if model.gear !== nothing
        gear_w = landing_gear_wrench(model.gear, s, gctrl; cg=model.mass.cg, ground_elevation=ge)
        F_total = F_total + gear_w.force_b
        M_total = M_total + gear_w.moment_b
    end

    ds = rigid_body_rhs(s, F_total, M_total, model.mass)
    return pack_state(ds)
end

"""
    aircraft_rhs!(du, u, p, t)

In-place SciML ODE right-hand side for `ODEProblem`, where `p` has fields
`(model::AircraftModel, control_fn)` and optional `ground_elevation`.
`control_fn(s, t)` may return `(ctrl, throttle)` or `(ctrl, throttle, gear_ctrl)`.
"""
function aircraft_rhs!(du, u, p, t)
    u_sv = SVector{13}(ntuple(i -> @inbounds(u[i]), Val(13)))
    s = unpack_state(u_sv)
    res = p.control_fn(s, t)
    if length(res) == 3
        ctrl, throttle, gctrl = res
    else
        ctrl, throttle = res
        gctrl = GearControls()
    end
    ge = hasproperty(p, :ground_elevation) ? p.ground_elevation : nothing
    wn = hasproperty(p, :wind_n) ? p.wind_n : nothing
    dT = hasproperty(p, :delta_T) ? p.delta_T : nothing
    du_sv = aircraft_rhs(u_sv, p.model, ctrl, throttle, t; gear_ctrl=gctrl, ground_elevation=ge, wind_n=wn, delta_T=dT)
    @inbounds for i in 1:13
        du[i] = du_sv[i]
    end
    return nothing
end
