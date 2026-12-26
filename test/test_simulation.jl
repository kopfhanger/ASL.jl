using OrdinaryDiffEqTsit5

@testset "Hybrid & Multi-Entity Simulation (M5)" begin
    @testset "Hybrid Continuous-Discrete Flight Simulation" begin
        mp = MassProperties(25.0, 2.2, 3.5, 4.8; Ixz=0.15)
        aero = LinearAeroModel(
            AeroGeometry(; S=0.85, b=2.8, c_bar=0.32);
            CL0=0.25, CLa=5.2, CLq=4.5, CLde=0.45,
            CD0=0.032, k_ind=0.045,
            Cm0=0.04, Cma=-0.75, Cmq=-14.0, Cmde=-1.2,
            Clb=-0.09, Clp=-0.50, Clda=0.20,
            Cnb=0.10, Cnr=-0.16, Cndr=-0.08,
        )
        eng = SimpleJetEngine(; T_max_sl=120.0)
        model = AircraftModel(mp, aero, eng)

        s0 = RigidBodyState(;
            pos_n=Vec3(0.0, 0.0, -500.0),
            vel_b=Vec3(35.0, 0.0, 1.0),
            euler=EulerAngles(deg2rad(8.0), deg2rad(2.0), 0.0),
        )

        pitch_pid = PIDController(; kp=1.5, ki=0.2, kd=0.3, u_min=deg2rad(-20.0), u_max=deg2rad(20.0))
        sample_count = Ref(0)

        function step_ctrl(cs, s::RigidBodyState, t::Real, dt::Real)
            sample_count[] += 1
            e = state_euler(s)
            alt = -s.pos_n[3]
            θ_cmd = clamp(0.004 * (540.0 - alt), deg2rad(-10.0), deg2rad(10.0))
            u_e, cs_next = step_pid(pitch_pid, cs, θ_cmd - e.theta, dt; measurement_rate=s.omega_b[2])
            δa = clamp(-1.5 * e.phi - 0.3 * s.omega_b[1], deg2rad(-20.0), deg2rad(20.0))
            return ControlDeflections(; aileron=δa, elevator=-u_e), 0.7, GearControls(), cs_next
        end

        sol = simulate_aircraft(
            model, s0, (0.0, 10.0);
            step_control=step_ctrl,
            ctrl_state0=PIDState(),
            dt_ctrl=0.02,
            saveat=2.0,
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        # 1 initial + 500 samples at 50 Hz over 10 s
        @test sample_count[] == 501
        sf = unpack_state(sol.u[end])
        @test -sf.pos_n[3] > 505.0
        @test abs(state_euler(sf).phi) < deg2rad(5.0)

        # B5-P1-19: DiscreteCallback reentrancy guard with ContinuousCallback near sample instant
        cnt_re = Ref(0)
        cc_near = ContinuousCallback((u, t, integrator) -> t - 0.09999999995, integrator -> nothing)
        sol_re = simulate_aircraft(
            model, s0, (0.0, 0.2);
            step_control=(cs, s, t, dt) -> (cnt_re[] += 1; (ControlDeflections(), 0.5, GearControls(), cs)),
            dt_ctrl=0.1,
            callback=cc_near,
        )
        @test sol_re.retcode == SciMLBase.ReturnCode.Success
        @test cnt_re[] == 3

        # B5-P1-19: ForwardDiff.derivative passes through simulate_aircraft
        d_sim = ASL.ForwardDiff.derivative(
            th -> simulate_aircraft(
                model, s0, (0.0, 0.1);
                step_control=(cs, s, t, dt) -> (ControlDeflections(), th, GearControls(), cs),
                dt_ctrl=0.05,
            ).u[end][4],
            0.5,
        )
        @test isfinite(d_sim) && d_sim > 0.0

        # Batch 5D: Genuine Float32 AircraftModel stays strictly Float32 in simulate_aircraft and aircraft_rhs
        s0_32 = RigidBodyState{Float32}(
            Vec3{Float32}(0f0, 0f0, -500f0),
            Vec3{Float32}(35f0, 0f0, 1f0),
            SVector{4,Float32}(1f0, 0f0, 0f0, 0f0),
            Vec3{Float32}(0f0, 0f0, 0f0),
        )
        J_32 = Mat3{Float32}(2.2f0, 0f0, -0.15f0, 0f0, 3.5f0, 0f0, -0.15f0, 0f0, 4.8f0)
        mp_32 = MassProperties{Float32}(25.0f0, Vec3{Float32}(0f0, 0f0, 0f0), J_32, inv(J_32))
        geom_32 = AeroGeometry{Float32}(0.85f0, 2.8f0, 0.32f0, Vec3{Float32}(0f0, 0f0, 0f0))
        aero_32 = LinearAeroModel{Float32}(
            geom_32, 0.25f0, 5.2f0, 0f0, 0f0, 0f0, 0.032f0, 0.045f0, 0f0,
            0f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0,
            -0.75f0, -14.0f0, -1.2f0, 0f0, 0f0, 0f0, 0f0, 0f0,
        )
        eng_32 = SimpleJetEngine{Float32}(120.0f0, 0.7f0, 0f0, 0f0, Vec3{Float32}(0f0, 0f0, 0f0), Vec3{Float32}(1f0, 0f0, 0f0))
        model_32 = AircraftModel(mp_32, aero_32, eng_32)
        cnt_32 = Ref(0)
        sol_32 = simulate_aircraft(
            model_32, s0_32, (0.0f0, 1.0f0);
            step_control=(cs, s, t, dt) -> (cnt_32[] += 1; (ControlDeflections{Float32}(0f0, 0f0, 0f0, 0f0, 0f0), 0.5f0, GearControls{Float32}(0f0, 0f0, 0f0, false), cs)),
            dt_ctrl=0.1f0,
        )
        @test eltype(sol_32.t) == Float32
        @test cnt_32[] == 11 # 1 initial + 10 steps (including t = 0.9f0 and 1.0f0)
        cnt_orig = cnt_32[]
        cnt_32[] = 0
        sol_rem = solve(remake(sol_32.prob; u0=sol_32.prob.u0), Tsit5())
        @test sol_rem.retcode == SciMLBase.ReturnCode.Success
        @test cnt_32[] == cnt_orig - 1 # callback fires at all 10 tstops on remake

        # Batch 5D: Float32 landing_gear_wrench & aircraft_rhs with gear stay strictly Float32
        gear_32 = LandingGearSet{1,Float32}((GearStrut(Vec3{Float32}(0f0, 0f0, 1.5f0); spring_k=10000f0, damping_c=1000f0, mu_roll=0.02f0, mu_brake=0.5f0, mu_side=0.6f0, cornering_gain=4f0),))
        model_g32 = AircraftModel(mp_32, aero_32, eng_32, gear_32)
        s_g32 = RigidBodyState{Float32}(Vec3{Float32}(0f0, 0f0, -1.0f0), Vec3{Float32}(10f0, 0f0, 0f0), SVector{4,Float32}(1f0, 0f0, 0f0, 0f0), Vec3{Float32}(0f0, 0f0, 0f0))
        gw32 = landing_gear_wrench(gear_32, s_g32)
        @test eltype(gw32.force_b) == Float32
        du_g32 = aircraft_rhs(pack_state(s_g32), model_g32, ControlDeflections{Float32}(0f0, 0f0, 0f0, 0f0, 0f0), 0.5f0, 0.0f0)
        @test eltype(du_g32) == Float32

        # Batch 5E: Stateful controller remake reproduces exact initial trajectory
        sol_st = simulate_aircraft(
            model, s0, (0.0, 0.5);
            step_control=(cs, s, t, dt) -> (
                ControlDeflections(elevator=-0.01 * cs),
                0.5,
                GearControls(deployed=false),
                cs + 1,
            ),
            ctrl_state0=0,
            dt_ctrl=0.1,
            saveat=0.1,
        )
        sol_st_rem = solve(remake(sol_st.prob), Tsit5(); reltol=1e-6, abstol=1e-8, saveat=0.1)
        @test length(sol_st_rem.u) == length(sol_st.u)
        @test sol_st_rem.u == sol_st.u
    end

    @testset "Relative Geometry & 3D Proportional Navigation" begin
        s_p = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -1000.0), vel_b=Vec3(250.0, 0.0, 0.0))
        s_t = RigidBodyState(;
            pos_n=Vec3(2000.0, 500.0, -1000.0),
            vel_b=Vec3(120.0, 0.0, 0.0),
            euler=EulerAngles(0.0, 0.0, deg2rad(90.0)), # flying East
        )

        rg = relative_geometry(s_p, s_t)
        @test isapprox(rg.range, hypot(2000.0, 500.0); atol=1e-9)
        @test rg.closing_speed > 0.0
        @test norm(rg.los_rate_n) > 0.0

        a_cmd = proportional_navigation_accel(s_p, s_t; N=4.0)
        # Target moving East (+E), so PN lateral acceleration should command +East
        @test a_cmd[2] > 0.0

        assert_zero_alloc(relative_geometry, s_p, s_t)
        assert_zero_alloc(proportional_navigation_accel, s_p, s_t)
    end

    @testset "Multi-Entity Cooperative Intercept Simulation (Case 14)" begin
        # Target UAV cruising straight North at 40 m/s
        mp_t = MassProperties(30.0, 2.5, 4.0, 5.5)
        aero_t = LinearAeroModel(AeroGeometry(; S=1.0, b=3.0, c_bar=0.35); CLa=5.0, Cma=-0.7, Cmq=-12.0, Cmde=-1.1)
        model_t = AircraftModel(mp_t, aero_t, SimpleJetEngine(; T_max_sl=120.0))
        s_t0 = RigidBodyState(; pos_n=Vec3(600.0, 120.0, -500.0), vel_b=Vec3(40.0, 0.0, 0.0))

        # Agile interceptor starting behind and west, closing in via 3D PN
        mp_i = MassProperties(20.0, 1.2, 2.5, 2.5)
        aero_i = LinearAeroModel(
            AeroGeometry(; S=0.45, b=1.6, c_bar=0.28);
            CL0=0.05, CLa=5.5, CLde=0.6, CD0=0.025, k_ind=0.04,
            Cm0=0.0, Cma=-0.8, Cmq=-10.0, Cmde=-1.8,
            Clp=-0.6, Clda=0.35, Cnb=0.05, Cnr=-0.35, Cndr=-0.5,
        )
        model_i = AircraftModel(mp_i, aero_i, SimpleJetEngine(; T_max_sl=220.0))
        s_i0 = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -500.0), vel_b=Vec3(110.0, 0.0, 0.0))

        entities = [
            SimEntity(:target, model_t, s_t0),
            SimEntity(:interceptor, model_i, s_i0),
        ]

        function coop_guidance(states, idx::Int, t::Real)
            s = states[idx]
            e = state_euler(s)
            if idx == 1
                # Target holds level flight
                δe = clamp(-1.2 * (0.02 - e.theta) + 0.3 * s.omega_b[2], deg2rad(-15.0), deg2rad(15.0))
                δa = clamp(-1.5 * e.phi - 0.3 * s.omega_b[1], deg2rad(-15.0), deg2rad(15.0))
                return ControlDeflections(; aileron=δa, elevator=δe), 0.35
            else
                # Interceptor tracks target via 3D PN converted to body angular-rate commands
                a_cmd_n = proportional_navigation_accel(s, states[1]; N=4.0, g_comp=G0)
                C_bn = dcm_b_from_n(e)
                a_cmd_b = C_bn * a_cmd_n
                V = max(s.vel_b[1], 30.0)
                q_cmd = -a_cmd_b[3] / V
                r_cmd = a_cmd_b[2] / V
                δa = clamp(-1.2 * e.phi - 0.25 * s.omega_b[1], deg2rad(-25.0), deg2rad(25.0))
                δr = clamp(-0.5 * (r_cmd - s.omega_b[3]), deg2rad(-25.0), deg2rad(25.0))
                δe = clamp(-0.5 * (q_cmd - s.omega_b[2]), deg2rad(-25.0), deg2rad(25.0))
                return ControlDeflections(; aileron=δa, elevator=δe, rudder=δr), 1.0
            end
        end

        min_range = Ref(Inf)
        cb_intercept = ContinuousCallback(
            (u, t, integrator) -> begin
                rg = relative_geometry(entity_state(u, 2), entity_state(u, 1))
                min_range[] = min(min_range[], rg.range)
                rg.range - 15.0
            end,
            integrator -> terminate!(integrator),
        )

        sol = simulate_world(entities, (0.0, 20.0); guidance_fn=coop_guidance, callback=cb_intercept)
        @test sol.retcode == SciMLBase.ReturnCode.Terminated || min_range[] < 25.0
        @test min_range[] < 25.0

        # B5-P2-04: Heterogeneous SimEntity models tuple-unrolled _world_rhs! allocates 0 B
        model_t_tbl = f16_nonlinear_table_model()
        p_het = (
            models=(model_t_tbl, model_i),
            guidance_fn=(states, idx, t) -> (ControlDeflections(), 0.5),
            ge=0.0,
            n_entities=Val(2),
        )
        u_het = zeros(26); u_het[4] = 150.0; u_het[7] = 1.0; u_het[17] = 110.0; u_het[20] = 1.0
        du_het = similar(u_het)
        assert_zero_alloc(ASL._world_rhs!, du_het, u_het, p_het, 0.0)
    end
end
