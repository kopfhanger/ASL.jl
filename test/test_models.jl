using OrdinaryDiffEqTsit5

@testset "Flight Physics Models & 6-DOF Dynamics (M3)" begin
    @testset "US Standard Atmosphere 1976 (ISA)" begin
        sl = isa_atmosphere(0.0)
        @test isapprox(sl.temperature, 288.15; atol=1e-12)
        @test isapprox(sl.pressure, 101_325.0; atol=1e-9)
        @test isapprox(sl.density, 1.2250; atol=1e-4)
        @test isapprox(sl.speed_of_sound, 340.294; atol=1e-2)
        @test isapprox(sl.viscosity, 1.7894e-5; atol=1e-8)

        # Tropopause (11 km geopotential ≈ 11,019 m geometric)
        tp = isa_atmosphere(11_019.0)
        @test isapprox(tp.temperature, 216.65; atol=0.1)
        @test isapprox(tp.pressure, 22_632.0; rtol=1e-3)

        # Stratosphere (20 km) & hot day delta_T
        s20 = isa_atmosphere(20_000.0)
        @test isapprox(s20.temperature, 216.65; atol=0.1)
        @test s20.density < tp.density
        hot = isa_atmosphere(0.0; delta_T=15.0)
        @test isapprox(hot.temperature, 303.15; atol=1e-12)
        @test hot.density < sl.density

        ad = air_data(Vec3(170.147, 0.0, 0.0), sl)
        @test isapprox(ad.mach, 0.5; atol=1e-3)
        @test isapprox(ad.qbar, 0.5 * sl.density * 170.147^2; rtol=1e-12)

        assert_zero_alloc(isa_atmosphere, 5000.0)
        assert_zero_alloc(air_data, Vec3(150.0, 2.0, 5.0), sl)
    end

    @testset "Mass Properties & Actuators" begin
        mp_empty = MassProperties(800.0, 600.0, 1100.0, 1500.0; Ixz=40.0, cg=Vec3(0.0, 0.0, 0.0))
        mp_full  = MassProperties(1200.0, 900.0, 1500.0, 2100.0; Ixz=60.0, cg=Vec3(0.1, 0.0, 0.0))
        @test isapprox(mp_empty.inertia * mp_empty.inv_inertia, Mat3(I); atol=1e-13)

        vm = VariableMassModel(mp_empty, mp_full)
        mp_mid = mass_properties(vm, 0.5)
        @test isapprox(mp_mid.mass, 1000.0; atol=1e-12)
        @test isapprox(mp_mid.cg[1], 0.05; atol=1e-12)
        assert_zero_alloc(mass_properties, vm, 0.5)

        act1 = FirstOrderActuator(; tau=0.05, pos_min=-0.4, pos_max=0.4, rate_max=2.0)
        @test isapprox(actuator_derivative(act1, 0.0, 0.05), 1.0; atol=1e-12)
        @test isapprox(actuator_derivative(act1, 0.0, 0.4), 2.0; atol=1e-12) # rate limited
        @test actuator_derivative(act1, 0.4, 0.5) == 0.0 # upper stop
        assert_zero_alloc(actuator_derivative, act1, 0.1, 0.2)

        act2 = SecondOrderActuator(; wn=30.0, zeta=0.7, pos_min=-0.4, pos_max=0.4, rate_max=3.0)
        r_dot, a_dot = actuator_derivative(act2, 0.0, 0.0, 0.1)
        @test r_dot == 0.0 && isapprox(a_dot, 90.0; atol=1e-12)
        assert_zero_alloc(actuator_derivative, act2, 0.05, 0.1, 0.2)
    end

    @testset "Propulsion & Aerodynamics" begin
        atm = isa_atmosphere(1000.0)
        air = air_data(velocity_from_air_angles(120.0, 0.05, 0.0), atm)

        jet = SimpleJetEngine(; T_max_sl=15_000.0, n_rho=0.7, tsfc=2.0e-5, position=Vec3(-1.5, 0.0, 0.2))
        pw = propulsion_wrench(jet, 0.8, air, atm, 1000.0)
        @test pw.force_b[1] > 0.0 && pw.fuel_flow > 0.0
        # Thrust below CG (z > 0) produces nose-up pitching moment (+My)
        @test pw.moment_b[2] > 0.0
        assert_zero_alloc(propulsion_wrench, jet, 0.8, air, atm, 1000.0)

        rkt = RocketMotor(; thrust=50_000.0, isp=260.0, burn_time=10.0)
        @test isapprox(propulsion_wrench(rkt, 1.0, air, atm, 1000.0; t=5.0).force_b[1], 50_000.0; atol=1e-9)
        @test propulsion_wrench(rkt, 1.0, air, atm, 1000.0; t=12.0).force_b[1] == 0.0

        geom = AeroGeometry(; S=16.0, b=10.0, c_bar=1.6)
        aero = LinearAeroModel(geom)
        ctrl = ControlDeflections(; elevator=-0.05)
        aw = aero_wrench(aero, air, Vec3(0.0, 0.0, 0.0), ctrl)
        # Positive alpha => upward lift (-z in FRD) and rearward drag (-x in FRD)
        @test aw.force_b[3] < 0.0
        @test aw.force_b[1] < 0.0
        assert_zero_alloc(aero_wrench, aero, air, Vec3(0.0, 0.0, 0.0), ctrl)
    end

    @testset "6-DOF Rigid-Body Conservation Laws" begin
        # Torque-free, gravity-free asymmetric rigid body:
        # Both kinetic energy T and inertial angular momentum H_n MUST be conserved!
        mp = MassProperties(100.0, 10.0, 20.0, 30.0)
        s0 = RigidBodyState(;
            pos_n=Vec3(0.0, 0.0, -1000.0),
            vel_b=Vec3(50.0, -10.0, 5.0),
            euler=EulerAngles(0.2, -0.1, 0.5),
            omega_b=Vec3(0.8, -0.5, 0.3),
        )
        u0 = pack_state(s0)

        function free_rhs(u, p, t)
            s = unpack_state(u)
            ds = rigid_body_rhs(s, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), p; g=0.0, k_quat=10.0)
            return pack_state(ds)
        end

        prob = ODEProblem(free_rhs, u0, (0.0, 5.0), mp)
        sol = solve(prob, Tsit5(); reltol=1e-10, abstol=1e-12)
        sf = unpack_state(sol.u[end])

        # Kinetic energy conservation
        T0 = 0.5 * mp.mass * dot(s0.vel_b, s0.vel_b) + 0.5 * dot(s0.omega_b, mp.inertia * s0.omega_b)
        Tf = 0.5 * mp.mass * dot(sf.vel_b, sf.vel_b) + 0.5 * dot(sf.omega_b, mp.inertia * sf.omega_b)
        @test isapprox(Tf, T0; rtol=1e-9)

        # Inertial angular momentum conservation
        H0_n = dcm_n_from_b(state_euler(s0)) * (mp.inertia * s0.omega_b)
        Hf_n = dcm_n_from_b(state_euler(sf)) * (mp.inertia * sf.omega_b)
        @test isapprox(Hf_n, H0_n; rtol=1e-8)

        # Quaternion unit norm preserved
        @test isapprox(norm(sf.quat), 1.0; atol=1e-10)
    end

    @testset "6-DOF Aircraft RHS & Spherical Earth RHS Zero-Alloc" begin
        mp = MassProperties(1200.0, 900.0, 1500.0, 2100.0; Ixz=40.0)
        aero = LinearAeroModel(AeroGeometry(; S=16.0, b=10.0, c_bar=1.6))
        jet = SimpleJetEngine(; T_max_sl=12_000.0)
        model = AircraftModel(mp, aero, jet)
        ctrl = ControlDeflections(; elevator=-0.02)
        s0 = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -1000.0), vel_b=Vec3(80.0, 0.0, 2.0), euler=EulerAngles(0.0, 0.03, 0.0))
        u0 = pack_state(s0)

        assert_zero_alloc(aircraft_rhs, u0, model, ctrl, 0.5, 0.0)

        # In-place aircraft_rhs! zero-alloc & @inferred redline (P0-08)
        p = (model=model, control_fn=(s, t) -> (ctrl, 0.5))
        u_vec = collect(Float64, u0)
        du_vec = similar(u_vec)
        assert_zero_alloc(aircraft_rhs!, du_vec, u_vec, p, 0.0)

        # Integrate 2 seconds of flight cleanly with Tsit5
        prob = ODEProblem(aircraft_rhs!, collect(u0), (0.0, 2.0), p)
        sol = solve(prob, Tsit5(); reltol=1e-8, abstol=1e-10)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test length(sol.t) > 2

        # Spherical Earth RHS zero-alloc check
        pos_geo = GeodeticPosition(deg2rad(40.0), deg2rad(116.0), 5000.0)
        assert_zero_alloc(
            spherical_earth_rhs,
            pos_geo, s0.vel_b, s0.quat, s0.omega_b,
            Vec3(1000.0, 0.0, -12000.0), Vec3(0.0, 0.0, 0.0), mp,
        )

        # Spherical Earth RHS quantitative physics verification (P0-02)
        # 1. Equatorial northward circular orbit free-fall: no spurious ~1g Coriolis doubling
        pos_eq = GeodeticPosition(0.0, 0.0, 0.0)
        g_eq = gravity_wgs84(0.0, 0.0)
        rc_eq = radii_of_curvature(0.0)
        V_circ = sqrt(g_eq * WGS84_A)
        q_id = SVector{4,Float64}(1.0, 0.0, 0.0, 0.0)
        # ω_nb_b = 0 => ω_b = ω_ie_n + ω_en_n
        lat_dot_c = V_circ / rc_eq.R_M
        ω_ie_eq = Vec3(WGS84_OMEGA, 0.0, 0.0)
        ω_en_eq = Vec3(0.0, -lat_dot_c, 0.0)
        res_orb = spherical_earth_rhs(
            pos_eq, Vec3(V_circ, 0.0, 0.0), q_id, ω_ie_eq + ω_en_eq,
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), mp,
        )
        # Theory: v_dot_D = g_eq - V_circ^2 / R_M (small negative curvature difference ~ -0.066 m/s²)
        @test isapprox(res_orb.vel_dot[3], g_eq - V_circ^2 / rc_eq.R_M; atol=1e-3)

        # 2. Stationary rigid body on rotating Earth: F_b/m = -C_bn * g_n => v_dot ≈ 0, p_dot ≈ 0
        pos_mid = GeodeticPosition(deg2rad(45.0), deg2rad(10.0), 0.0)
        g_mid = gravity_wgs84(pos_mid.lat, 0.0)
        ω_ie_mid = Vec3(WGS84_OMEGA * cos(pos_mid.lat), 0.0, -WGS84_OMEGA * sin(pos_mid.lat))
        res_stat = spherical_earth_rhs(
            pos_mid, Vec3(0.0, 0.0, 0.0), q_id, ω_ie_mid,
            Vec3(0.0, 0.0, -mp.mass * g_mid), Vec3(0.0, 0.0, 0.0), mp,
        )
        @test norm(res_stat.vel_dot) < 1e-12
        @test abs(res_stat.pos_dot.lat) < 1e-15 && abs(res_stat.pos_dot.lon) < 1e-15 && abs(res_stat.pos_dot.alt) < 1e-15
        @test norm(res_stat.quat_dot) < 1e-12
    end
end
