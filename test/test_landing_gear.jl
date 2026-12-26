@testset "Landing Gear & Ground Dynamics (M4)" begin
    gear = tricycle_gear(;
        nose_pos=Vec3(2.0, 0.0, 1.2),
        main_x=-0.5, main_y=1.5, main_z=1.2,
        nose_k=60_000.0, nose_c=6_000.0,
        main_k=100_000.0, main_c=10_000.0,
    )

    # Airborne -> zero ground wrench and positive clearance
    s_air = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -5.0), vel_b=Vec3(40.0, 0.0, 0.0))
    w_air = landing_gear_wrench(gear, s_air)
    @test !w_air.weight_on_wheels
    @test w_air.force_b == Vec3(0.0, 0.0, 0.0)
    @test w_air.moment_b == Vec3(0.0, 0.0, 0.0)
    @test isapprox(gear_min_clearance(gear, s_air), 3.8; atol=1e-12)

    # Compressed on runway (CG at altitude 1.15 m => 0.05 m compression on all 3 struts)
    s_gnd = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -1.15), vel_b=Vec3(15.0, 0.0, 0.0))
    w_roll = landing_gear_wrench(gear, s_gnd, GearControls())
    @test w_roll.weight_on_wheels
    @test isapprox(w_roll.max_compression, 0.05; atol=1e-12)
    # Upward normal force (-z in FRD) and rearward rolling drag (-x in FRD)
    @test w_roll.force_b[3] < 0.0
    @test w_roll.force_b[1] < 0.0
    @test isapprox(gear_min_clearance(gear, s_gnd), -0.05; atol=1e-12)

    # Braking significantly increases rearward drag force
    w_brk = landing_gear_wrench(gear, s_gnd, GearControls(; brake=1.0))
    @test w_brk.force_b[1] < 5.0 * w_roll.force_b[1]

    # Right nose-wheel steering produces positive yaw moment (+Mz in FRD)
    w_steer = landing_gear_wrench(gear, s_gnd, GearControls(; steering=deg2rad(15.0)))
    @test w_steer.moment_b[3] > 0.0

    # Retracted gear produces zero force even below wheel height
    w_ret = landing_gear_wrench(gear, s_gnd, GearControls(; deployed=false))
    @test !w_ret.weight_on_wheels && w_ret.force_b == Vec3(0.0, 0.0, 0.0)

    # Zero-allocation checks
    gc = GearControls(; steering=0.05, brake=0.2)
    assert_zero_alloc(landing_gear_wrench, gear, s_gnd, gc)
    assert_zero_alloc(gear_min_clearance, gear, s_gnd)

    # Full 6-DOF takeoff run with ContinuousCallback detecting exact liftoff instant
    mp = MassProperties(1000.0, 800.0, 1400.0, 1900.0)
    aero = LinearAeroModel(
        AeroGeometry(; S=16.0, b=10.5, c_bar=1.55);
        CL0=0.35, CLa=5.2, CLde=0.45, CD0=0.028, k_ind=0.05,
        Cm0=0.02, Cma=-0.65, Cmq=-14.0, Cmde=-1.1,
    )
    eng = SimpleJetEngine(; T_max_sl=4_500.0)
    model = AircraftModel(mp, aero, eng, gear)

    s0 = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -1.16), vel_b=Vec3(1.0, 0.0, 0.0))
    assert_zero_alloc(aircraft_rhs, pack_state(s0), model, ControlDeflections(), 1.0, 0.0)

    liftoff_t = Ref(NaN)
    cb_liftoff = ContinuousCallback(
        (u, t, integrator) -> gear_min_clearance(gear, unpack_state(u)),
        integrator -> (liftoff_t[] = integrator.t),
        nothing; # only trigger on upward crossing (negative -> positive clearance)
    )

    function takeoff_ctrl(s::RigidBodyState, t::Real)
        V = hypot(s.vel_b[1], s.vel_b[2], s.vel_b[3])
        # Rotate smoothly once airspeed exceeds 30 m/s
        δe = V > 30.0 ? deg2rad(-8.0) : 0.0
        return ControlDeflections(; elevator=δe), 1.0, GearControls()
    end

    p = (model=model, control_fn=takeoff_ctrl)
    prob = ODEProblem(aircraft_rhs!, collect(pack_state(s0)), (0.0, 20.0), p)
    sol = solve(prob, Tsit5(); callback=cb_liftoff, reltol=1e-6, abstol=1e-8)
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test isfinite(liftoff_t[]) && 5.0 < liftoff_t[] < 19.0
    @test -sol.u[end][3] > 5.0 # climbed cleanly above runway
end
