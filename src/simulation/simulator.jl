# Hybrid Continuous-Discrete Flight Simulation Engine
# Separates continuous 6-DOF ODE integration from fixed-rate discrete flight control.

using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, DiscreteCallback, ContinuousCallback, CallbackSet, solve, ReturnCode

"""
    HybridSimParams{M, F, S}

Mutable parameter container bridging continuous 6-DOF dynamics with a fixed-rate
discrete flight-control law:
- `model`: `AircraftModel`
- `step_control`: `(ctrl_state, s::RigidBodyState, t, dt) -> (ctrl, throttle, gear_ctrl, next_ctrl_state)`
- `dt_ctrl`: discrete control sample period [s]
- `ground_elevation`: runway/terrain elevation [m]
- `ctrl`: current held `ControlDeflections`
- `throttle`: current held throttle command in `[0, 1]`
- `gear_ctrl`: current held `GearControls`
- `ctrl_state`: current discrete controller state
"""
mutable struct HybridSimParams{M<:AircraftModel,F,S,T<:Real}
    model::M
    step_control::F
    dt_ctrl::T
    ground_elevation::T
    ctrl::ControlDeflections{T}
    throttle::T
    gear_ctrl::GearControls{T}
    ctrl_state::S
end

function _hybrid_rhs!(du, u, p::HybridSimParams, t)
    u_sv = SVector{13}(ntuple(i -> @inbounds(u[i]), Val(13)))
    du_sv = aircraft_rhs(
        u_sv,
        p.model,
        p.ctrl,
        p.throttle,
        t;
        gear_ctrl=p.gear_ctrl,
        ground_elevation=p.ground_elevation,
    )
    @inbounds for i in 1:13
        du[i] = du_sv[i]
    end
    return nothing
end

"""
    simulate_aircraft(model::AircraftModel, s0::RigidBodyState, tspan::Tuple{Real,Real};
                      step_control, ctrl_state0=nothing, dt_ctrl=0.01,
                      ground_elevation=0.0, callback=nothing,
                      reltol=1e-6, abstol=1e-8, saveat=Float64[])

Run a hybrid continuous-discrete 6-DOF flight simulation:
- Continuous plant (`model`) is integrated with `Tsit5()`.
- Discrete flight control `step_control(ctrl_state, s, t, dt_ctrl)` is sampled at
  exact multiples of `dt_ctrl` via `DiscreteCallback`, holding zero-order-hold actuator
  commands between sample instants.
"""
function simulate_aircraft(
    model::AircraftModel,
    s0::RigidBodyState,
    tspan::Tuple{Real,Real};
    step_control,
    ctrl_state0=nothing,
    dt_ctrl::Real=0.01,
    ground_elevation::Real=false,
    callback=nothing,
    reltol::Real=1e-6,
    abstol::Real=1e-8,
    saveat=nothing,
)
    dt_f = float(dt_ctrl)
    dt_f > 0 || throw(ArgumentError("dt_ctrl must be positive, got $dt_ctrl"))
    t0_raw, tf_raw = tspan[1], tspan[2]

    # Initial control sample at t0 (preserve ForwardDiff.Dual / Float32 element types)
    ctrl0, thr0, gctrl0, cs0 = step_control(ctrl_state0, s0, t0_raw, dt_f)
    FT = float(promote_type(
        eltype(s0.pos_n), eltype(s0.vel_b), eltype(s0.quat), eltype(s0.omega_b),
        typeof(dt_f), typeof(t0_raw), typeof(tf_raw), typeof(ground_elevation),
        typeof(ctrl0.aileron), typeof(ctrl0.elevator), typeof(ctrl0.rudder),
        typeof(ctrl0.flaps), typeof(ctrl0.speedbrake),
        typeof(thr0), typeof(gctrl0.steering), typeof(gctrl0.brake_left), typeof(gctrl0.brake_right),
    ))
    dt = FT(dt_f)
    t0, tf = FT(t0_raw), FT(tf_raw)
    ge = FT(ground_elevation)

    p = HybridSimParams(
        model,
        step_control,
        dt,
        ge,
        ControlDeflections{FT}(
            FT(ctrl0.aileron),
            FT(ctrl0.elevator),
            FT(ctrl0.rudder),
            FT(ctrl0.flaps),
            FT(ctrl0.speedbrake),
        ),
        FT(thr0),
        GearControls{FT}(
            FT(gctrl0.steering),
            FT(gctrl0.brake_left),
            FT(gctrl0.brake_right),
            Bool(gctrl0.deployed),
        ),
        cs0,
    )

    ctrl_init = p.ctrl
    thr_init = p.throttle
    gctrl_init = p.gear_ctrl
    cs_init = deepcopy(p.ctrl_state)

    sample_times = collect(t0 + dt:dt:tf)
    last_k = Ref(-1)
    t0_ref = Ref(t0)

    ctrl_cb = DiscreteCallback(
        (u, t, integrator) -> begin
            hp = integrator.p
            elapsed = t - t0_ref[]
            elapsed > FT(1e-12) || return false
            k = round(Int, elapsed / hp.dt_ctrl)
            tol_t = min(FT(0.25) * hp.dt_ctrl, max(FT(1e-9), FT(64) * eps(real(FT))) * max(one(elapsed), abs(elapsed)))
            k >= 1 && k > last_k[] && abs(elapsed - k * hp.dt_ctrl) <= tol_t
        end,
        integrator -> begin
            hp = integrator.p
            elapsed = integrator.t - t0_ref[]
            k = round(Int, elapsed / hp.dt_ctrl)
            last_k[] = k
            u_sv = SVector{13}(ntuple(i -> @inbounds(integrator.u[i]), Val(13)))
            s = unpack_state(u_sv)
            c, th, gc, cs_next = hp.step_control(hp.ctrl_state, s, integrator.t, hp.dt_ctrl)
            T_hp = typeof(hp.dt_ctrl)
            hp.ctrl = ControlDeflections{T_hp}(
                T_hp(c.aileron), T_hp(c.elevator), T_hp(c.rudder),
                T_hp(c.flaps), T_hp(c.speedbrake),
            )
            hp.throttle = T_hp(th)
            hp.gear_ctrl = GearControls{T_hp}(
                T_hp(gc.steering), T_hp(gc.brake_left),
                T_hp(gc.brake_right), Bool(gc.deployed),
            )
            hp.ctrl_state = cs_next
        end;
        initialize=(c, u, t, integrator) -> begin
            last_k[] = -1
            t0_ref[] = t
            hp = integrator.p
            hp.ctrl = ctrl_init
            hp.throttle = thr_init
            hp.gear_ctrl = gctrl_init
            hp.ctrl_state = deepcopy(cs_init)
        end,
        save_positions=(false, false),
    )

    cb_set = isnothing(callback) ? ctrl_cb : CallbackSet(ctrl_cb, callback)
    prob = ODEProblem(_hybrid_rhs!, collect(FT, pack_state(s0)), (t0, tf), p; callback=cb_set, tstops=sample_times)
    saveat_eff = isnothing(saveat) ? FT[] : saveat
    sol = solve(
        prob,
        Tsit5();
        reltol=reltol,
        abstol=abstol,
        saveat=saveat_eff,
    )
    return sol
end
