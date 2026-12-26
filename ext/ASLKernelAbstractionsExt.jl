module ASLKernelAbstractionsExt

using ASL
using KernelAbstractions
using StaticArrays

_convert_fp(::Type{T}, m::MassProperties) where {T<:AbstractFloat} =
    MassProperties{T}(T(m.mass), Vec3{T}(m.cg), Mat3{T}(m.inertia), Mat3{T}(m.inv_inertia))

_convert_fp(::Type{T}, g::AeroGeometry) where {T<:AbstractFloat} =
    AeroGeometry{T}(T(g.S), T(g.b), T(g.c_bar), Vec3{T}(g.aero_ref))

_convert_fp(::Type{T}, a::LinearAeroModel) where {T<:AbstractFloat} = LinearAeroModel{T}(
    _convert_fp(T, a.geom),
    T(a.CL0), T(a.CLa), T(a.CLq), T(a.CLde), T(a.CLdf),
    T(a.CD0), T(a.k_ind), T(a.CDsb),
    T(a.CYb), T(a.CYp), T(a.CYr), T(a.CYda), T(a.CYdr),
    T(a.Clb), T(a.Clp), T(a.Clr), T(a.Clda), T(a.Cldr),
    T(a.Cm0), T(a.Cma), T(a.Cmq), T(a.Cmde),
    T(a.Cnb), T(a.Cnp), T(a.Cnr), T(a.Cnda), T(a.Cndr),
)

_convert_fp(::Type{T}, e::SimpleJetEngine) where {T<:AbstractFloat} =
    SimpleJetEngine{T}(T(e.T_max_sl), T(e.n_rho), T(e.k_mach), T(e.tsfc), Vec3{T}(e.position), Vec3{T}(e.direction))

_convert_fp(::Type{T}, e::RocketMotor) where {T<:AbstractFloat} =
    RocketMotor{T}(T(e.thrust), T(e.isp), T(e.burn_time), Vec3{T}(e.position), Vec3{T}(e.direction))

_convert_fp(::Type{T}, x) where {T<:AbstractFloat} = x

_convert_fp(::Type{T}, c::ControlDeflections) where {T<:AbstractFloat} =
    ControlDeflections{T}(T(c.aileron), T(c.elevator), T(c.rudder), T(c.flaps), T(c.speedbrake))

_convert_fp(::Type{T}, g::GearStrut) where {T<:AbstractFloat} = GearStrut{T}(
    Vec3{T}(g.position),
    T(g.spring_k), T(g.damping_c), T(g.mu_roll), T(g.mu_brake), T(g.mu_side), T(g.cornering_gain),
    g.steerable, g.braked, g.side,
)

_convert_fp(::Type{T}, gs::LandingGearSet{N}) where {T<:AbstractFloat,N} =
    LandingGearSet{N,T}(ntuple(i -> _convert_fp(T, gs.struts[i]), Val(N)))

_convert_fp(::Type{T}, m::AircraftModel) where {T<:AbstractFloat} =
    AircraftModel(_convert_fp(T, m.mass), _convert_fp(T, m.aero), _convert_fp(T, m.propulsion), _convert_fp(T, m.gear))

@kernel function _mc_rk4_kernel!(
    final_states,
    @Const(init_states),
    model,
    ctrl,
    throttle::T,
    t0::T,
    dt::T,
    n_steps::Int,
) where {T<:AbstractFloat}
    idx = @index(Global)
    x = SVector{13,T}(init_states[idx])
    t = t0
    half = T(0.5)
    sixth = T(1) / T(6)
    two = T(2)
    z = zero(T)
    wn = Vec3{T}(z, z, z)
    for _ in 1:n_steps
        k1 = SVector{13,T}(aircraft_rhs(x, model, ctrl, throttle, t; ground_elevation=z, wind_n=wn, delta_T=z))
        k2 = SVector{13,T}(aircraft_rhs(x + half * dt * k1, model, ctrl, throttle, t + half * dt; ground_elevation=z, wind_n=wn, delta_T=z))
        k3 = SVector{13,T}(aircraft_rhs(x + half * dt * k2, model, ctrl, throttle, t + half * dt; ground_elevation=z, wind_n=wn, delta_T=z))
        k4 = SVector{13,T}(aircraft_rhs(x + dt * k3, model, ctrl, throttle, t + dt; ground_elevation=z, wind_n=wn, delta_T=z))
        x = x + (dt * sixth) * (k1 + two * k2 + two * k3 + k4)
        # Re-normalize quaternion to prevent numerical drift (reset if degenerate)
        qn = sqrt(x[7]*x[7] + x[8]*x[8] + x[9]*x[9] + x[10]*x[10])
        if qn > T(1e-12)
            inv_qn = one(T) / qn
            x = SVector{13,T}(
                x[1], x[2], x[3], x[4], x[5], x[6],
                x[7]*inv_qn, x[8]*inv_qn, x[9]*inv_qn, x[10]*inv_qn,
                x[11], x[12], x[13],
            )
        else
            x = SVector{13,T}(
                x[1], x[2], x[3], x[4], x[5], x[6],
                one(T), zero(T), zero(T), zero(T),
                x[11], x[12], x[13],
            )
        end
        t += dt
    end
    final_states[idx] = x
end

"""
    ASL.run_monte_carlo_ka(model::AircraftModel, s0::RigidBodyState,
                           tspan::Tuple{Real,Real}, perturbations::AbstractVector;
                           backend=CPU(), ctrl=ControlDeflections(), throttle::Real=0.5,
                           dt::Real=0.02, T::Type{<:AbstractFloat}=Float64)

Parallelized 6-DOF Monte Carlo ensemble integration using `KernelAbstractions.jl`
(`CPU()` or any GPU backend such as CUDA/AMDGPU/Metal). Supports configurable scalar
precision `T` (e.g. `Float32` for Apple Metal).
"""
function ASL.run_monte_carlo_ka(
    model::AircraftModel,
    s0::RigidBodyState,
    tspan::Tuple{Real,Real},
    perturbations::AbstractVector;
    backend=CPU(),
    ctrl::ControlDeflections=ControlDeflections(),
    throttle::Real=0.5,
    dt::Real=0.02,
    T::Type{<:AbstractFloat}=Float64,
)
    n = length(perturbations)
    n >= 1 || throw(ArgumentError("perturbations must be non-empty"))
    t0 = T(tspan[1])
    tf = T(tspan[2])
    dt_f = T(dt)
    dt_f > zero(T) || throw(ArgumentError("dt must be > 0, got $dt"))
    tf > t0 || throw(ArgumentError("tspan[2] must be > tspan[1], got $tspan"))
    if !(backend isa CPU) && !isbitstype(typeof(model))
        throw(ArgumentError(
            "Model of type $(typeof(model)) is not isbitstype and cannot be passed to GPU backend $(typeof(backend)). " *
            "Use bitstype aerodynamics (e.g. LinearAeroModel) and bitstype landing gear for GPU execution."
        ))
    end

    n_steps = max(1, round(Int, (tf - t0) / dt_f))
    dt_eff = (tf - t0) / T(n_steps)

    x0_raw = pack_state(s0)
    x0 = SVector{13,T}(ntuple(k -> T(@inbounds(x0_raw[k])), Val(13)))
    host_init = Vector{SVector{13,T}}(undef, n)
    for i in 1:n
        p = perturbations[i]
        length(p) == 13 || throw(DimensionMismatch("perturbation[$i] must have length 13, got $(length(p))"))
        xi = x0 + SVector{13,T}(ntuple(k -> T(@inbounds(p[k])), Val(13)))
        qn = sqrt(xi[7]*xi[7] + xi[8]*xi[8] + xi[9]*xi[9] + xi[10]*xi[10])
        if qn > T(1e-12)
            inv_qn = one(T) / qn
            xi = SVector{13,T}(
                xi[1], xi[2], xi[3], xi[4], xi[5], xi[6],
                xi[7]*inv_qn, xi[8]*inv_qn, xi[9]*inv_qn, xi[10]*inv_qn,
                xi[11], xi[12], xi[13],
            )
        else
            xi = SVector{13,T}(
                xi[1], xi[2], xi[3], xi[4], xi[5], xi[6],
                one(T), zero(T), zero(T), zero(T),
                xi[11], xi[12], xi[13],
            )
        end
        host_init[i] = xi
    end

    model_T = _convert_fp(T, model)
    ctrl_T = _convert_fp(T, ctrl)

    dev_init = KernelAbstractions.allocate(backend, SVector{13,T}, n)
    dev_out = KernelAbstractions.allocate(backend, SVector{13,T}, n)
    KernelAbstractions.copyto!(backend, dev_init, host_init)

    kern = _mc_rk4_kernel!(backend)
    kern(dev_out, dev_init, model_T, ctrl_T, T(throttle), t0, dt_eff, n_steps; ndrange=n)
    KernelAbstractions.synchronize(backend)

    host_out = Vector{SVector{13,T}}(undef, n)
    KernelAbstractions.copyto!(backend, host_out, dev_out)

    pos_ned = [Vec3{T}(x[1], x[2], x[3]) for x in host_out]
    speeds = [sqrt(x[4]^2 + x[5]^2 + x[6]^2) for x in host_out]
    return (final_states=host_out, pos_ned=pos_ned, speeds=speeds)
end

end # module ASLKernelAbstractionsExt
