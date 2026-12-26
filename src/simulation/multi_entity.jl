# Multi-Entity Cooperative & Engagement Simulation (Case 14)

"""
    relative_geometry(s_pursuer::RigidBodyState, s_target::RigidBodyState)
        -> NamedTuple{(:rel_pos_n, :rel_vel_n, :range, :closing_speed, :los_n, :los_rate_n)}

Compute 3D relative geometry in NED frame between pursuer and target:
- `rel_pos_n`: target position minus pursuer position [m]
- `rel_vel_n`: target velocity minus pursuer velocity [m/s]
- `range`: slant range [m]
- `closing_speed`: closing speed ``V_c = -\\dot{R}`` [m/s] (positive when closing)
- `los_n`: unit line-of-sight vector from pursuer to target
- `los_rate_n`: inertial line-of-sight angular velocity vector ``\\vec{\\Omega}_{\\text{LOS}}`` [rad/s]
"""
function relative_geometry(s_pursuer::RigidBodyState, s_target::RigidBodyState)
    C_p = _dcm_n_from_b_quat(s_pursuer.quat)
    C_t = _dcm_n_from_b_quat(s_target.quat)

    v_p_n = C_p * s_pursuer.vel_b
    v_t_n = C_t * s_target.vel_b

    r_rel = s_target.pos_n - s_pursuer.pos_n
    v_rel = v_t_n - v_p_n

    FT = promote_type(eltype(r_rel), eltype(v_rel))
    r2 = dot(r_rel, r_rel)
    if r2 <= eps(FT)^2
        z3 = Vec3{FT}(zero(FT), zero(FT), zero(FT))
        return (rel_pos_n=r_rel, rel_vel_n=v_rel, range=zero(FT),
                closing_speed=zero(FT), los_n=z3, los_rate_n=z3)
    end
    R = sqrt(r2)
    los = r_rel / R
    vc = -dot(v_rel, los)
    omega_los = cross(r_rel, v_rel) / r2
    return (
        rel_pos_n=r_rel,
        rel_vel_n=v_rel,
        range=R,
        closing_speed=vc,
        los_n=los,
        los_rate_n=omega_los,
    )
end

"""
    proportional_navigation_accel(s_pursuer::RigidBodyState, s_target::RigidBodyState;
                                  N::Real=3.5, g_comp::Real=G0) -> Vec3

Compute 3D True Proportional Navigation (TPN) commanded acceleration vector in NED [m/s²]:
``\\vec{a}_{\\text{cmd},n} = N V_c (\\vec{\\Omega}_{\\text{LOS}} \\times \\vec{u}_{\\text{LOS}}) - [0, 0, g_{\\text{comp}}]^T``.
"""
function proportional_navigation_accel(
    s_pursuer::RigidBodyState,
    s_target::RigidBodyState;
    N::Real=3.5,
    g_comp::Real=G0,
)
    rg = relative_geometry(s_pursuer, s_target)
    FT = promote_type(typeof(rg.range), typeof(float(N)), typeof(float(g_comp)))
    Vc_pos = max(FT(rg.closing_speed), zero(FT))
    a_pn = FT(N) * Vc_pos * cross(rg.los_rate_n, rg.los_n)
    return a_pn + Vec3{FT}(zero(FT), zero(FT), -FT(g_comp))
end

"""
    SimEntity{M,T}

Descriptor for one entity in a multi-entity cooperative simulation:
- `name`: identifier symbol (e.g., `:target`, `:interceptor_1`)
- `model`: `AircraftModel`
- `initial_state`: `RigidBodyState{T}`
"""
struct SimEntity{M<:AircraftModel,T<:Real}
    name::Symbol
    model::M
    initial_state::RigidBodyState{T}
end

"""
    entity_state(u::AbstractVector, idx::Integer) -> RigidBodyState

Extract the `RigidBodyState` of entity `idx` (1-based) from a packed multi-entity state vector.
"""
@inline function entity_state(u::AbstractVector{T}, idx::Integer) where {T<:Real}
    off = (idx - 1) * 13
    return RigidBodyState{T}(
        Vec3{T}(u[off+1], u[off+2], u[off+3]),
        Vec3{T}(u[off+4], u[off+5], u[off+6]),
        SVector{4,T}(u[off+7], u[off+8], u[off+9], u[off+10]),
        Vec3{T}(u[off+11], u[off+12], u[off+13]),
    )
end

@inline function _extract_states(u, ::Val{K}) where {K}
    return ntuple(idx -> entity_state(u, idx), Val(K))
end

@inline function _world_rhs_step!(du, states, ::Tuple{}, guidance_fn, ge, t, ::Val{idx}) where {idx}
    return nothing
end

@inline function _world_rhs_step!(du, states, models::Tuple, guidance_fn, ge, t, ::Val{idx}) where {idx}
    u_sv = pack_state(@inbounds(states[idx]))
    res = guidance_fn(states, idx, t)
    if length(res) == 3
        ctrl, throttle, gctrl = res
    else
        ctrl, throttle = res
        gctrl = GearControls()
    end
    du_sv = aircraft_rhs(u_sv, models[1], ctrl, throttle, t; gear_ctrl=gctrl, ground_elevation=ge)
    off = (idx - 1) * 13
    @inbounds for j in 1:13
        du[off + j] = du_sv[j]
    end
    return _world_rhs_step!(du, states, Base.tail(models), guidance_fn, ge, t, Val(idx + 1))
end

@inline function _world_rhs_impl!(du, u, models::Tuple, guidance_fn, ge, t, ::Val{K}) where {K}
    states = _extract_states(u, Val(K))
    return _world_rhs_step!(du, states, models, guidance_fn, ge, t, Val(1))
end

function _world_rhs!(du, u, p, t)
    return _world_rhs_impl!(du, u, p.models, p.guidance_fn, p.ge, t, p.n_entities)
end

"""
    simulate_world(entities::AbstractVector{<:SimEntity}, tspan::Tuple{Real,Real};
                   guidance_fn, ground_elevation=0.0, callback=nothing,
                   reltol=1e-6, abstol=1e-8, saveat=Float64[])

Simulate `K` coupled 6-DOF entities simultaneously in a single ODE integration.
`guidance_fn(states::NTuple{K,RigidBodyState}, idx::Int, t::Real)` returns either
`(ctrl::ControlDeflections, throttle::Real)` or `(ctrl, throttle, gear_ctrl::GearControls)`
using full world awareness (relative geometry, cooperative target assignment, etc.).
"""
function simulate_world(
    entities::AbstractVector{<:SimEntity},
    tspan::Tuple{Real,Real};
    guidance_fn,
    ground_elevation::Real=0.0,
    callback=nothing,
    reltol::Real=1e-6,
    abstol::Real=1e-8,
    saveat=Float64[],
)
    K = length(entities)
    K >= 1 || throw(ArgumentError("At least 1 SimEntity is required"))

    FT = float(promote_type(
        typeof(tspan[1]), typeof(tspan[2]), typeof(ground_elevation),
        (eltype(e.initial_state.pos_n) for e in entities)...,
        (eltype(e.initial_state.vel_b) for e in entities)...,
        (eltype(e.initial_state.quat) for e in entities)...,
        (eltype(e.initial_state.omega_b) for e in entities)...,
    ))
    u0 = Vector{FT}(undef, 13 * K)
    for idx in 1:K
        off = (idx - 1) * 13
        sv = pack_state(entities[idx].initial_state)
        @inbounds for j in 1:13
            u0[off+j] = FT(sv[j])
        end
    end

    models = Tuple(e.model for e in entities)
    ge = FT(ground_elevation)

    p = (models=models, guidance_fn=guidance_fn, ge=ge, n_entities=Val(K))
    prob = ODEProblem(_world_rhs!, u0, (FT(tspan[1]), FT(tspan[2])), p)
    return solve(prob, Tsit5(); callback=callback, reltol=reltol, abstol=abstol, saveat=saveat)
end
