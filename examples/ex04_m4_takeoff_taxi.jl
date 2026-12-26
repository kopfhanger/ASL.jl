# M4 Showcase: Ground Takeoff (Case 11) & Steered Ground Taxiing (Case 12)
# Run: julia --project=. examples/ex04_m4_takeoff_taxi.jl

using OrdinaryDiffEqTsit5
using ASL

function make_trainer_aircraft()
    mp = MassProperties(1000.0, 800.0, 1400.0, 1900.0)
    aero = LinearAeroModel(
        AeroGeometry(; S=16.0, b=10.5, c_bar=1.55);
        CL0=0.35, CLa=5.2, CLde=0.45, CD0=0.028, k_ind=0.05,
        Cm0=0.02, Cma=-0.65, Cmq=-14.0, Cmde=-1.1,
    )
    eng = SimpleJetEngine(; T_max_sl=4_500.0)
    gear = tricycle_gear(;
        nose_pos=Vec3(2.0, 0.0, 1.2),
        main_x=-0.5, main_y=1.5, main_z=1.2,
        nose_k=60_000.0, nose_c=6_000.0,
        main_k=100_000.0, main_c=10_000.0,
    )
    return AircraftModel(mp, aero, eng, gear)
end

function run_takeoff_demo()
    println("=== 1. Ground Takeoff Simulation (Case 11) ===")
    model = make_trainer_aircraft()
    s0 = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -1.16), vel_b=Vec3(1.0, 0.0, 0.0))

    liftoff_t = Ref(NaN)
    liftoff_x = Ref(NaN)
    cb = ContinuousCallback(
        (u, t, integrator) -> gear_min_clearance(model.gear, unpack_state(u)),
        integrator -> begin
            liftoff_t[] = integrator.t
            liftoff_x[] = integrator.u[1]
        end,
        nothing,
    )

    function takeoff_ctrl(s::RigidBodyState, t::Real)
        V = hypot(s.vel_b[1], s.vel_b[2], s.vel_b[3])
        δe = V > 30.0 ? deg2rad(-8.0) : 0.0
        return ControlDeflections(; elevator=δe), 1.0, GearControls()
    end

    prob = ODEProblem(aircraft_rhs!, collect(pack_state(s0)), (0.0, 18.0), (model=model, control_fn=takeoff_ctrl))
    sol = solve(prob, Tsit5(); callback=cb, reltol=1e-6, abstol=1e-8)
    sf = unpack_state(sol.u[end])
    println("Liftoff detected at t = $(round(liftoff_t[]; digits=2)) s, runway roll = $(round(liftoff_x[]; digits=1)) m")
    println("At t = 18.0 s: Alt = $(round(-sf.pos_n[3]; digits=2)) m, V = $(round(hypot(sf.vel_b...); digits=2)) m/s")
end

function run_taxi_demo()
    println("\n=== 2. Steered Ground Taxiing Simulation (Case 12) ===")
    model = make_trainer_aircraft()
    s0 = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -1.16), vel_b=Vec3(8.0, 0.0, 0.0))

    function taxi_ctrl(s::RigidBodyState, t::Real)
        # Gentle right turn for 6 seconds, then straighten and brake
        steer = t < 6.0 ? deg2rad(8.0) : 0.0
        brk = t > 8.0 ? 0.6 : 0.0
        thr = t > 8.0 ? 0.0 : 0.15
        return ControlDeflections(), thr, GearControls(; steering=steer, brake=brk)
    end

    prob = ODEProblem(aircraft_rhs!, collect(pack_state(s0)), (0.0, 12.0), (model=model, control_fn=taxi_ctrl))
    sol = solve(prob, Tsit5(); reltol=1e-6, abstol=1e-8)
    sf = unpack_state(sol.u[end])
    ef = state_euler(sf)
    println("After 12 s taxi + braking: N = $(round(sf.pos_n[1]; digits=1)) m, E = $(round(sf.pos_n[2]; digits=1)) m, " *
            "heading = $(round(rad2deg(ef.psi); digits=1))°, V = $(round(hypot(sf.vel_b...); digits=2)) m/s")
end

run_takeoff_demo()
run_taxi_demo()
