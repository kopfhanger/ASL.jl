using Test
using LinearAlgebra
using Random
using StaticArrays
using ASL

@testset "Batch 4 Coverage: Untested Exports, Disk I/O & Exception Paths" begin
    @testset "Coordinate & Geodesy Helpers" begin
        e = EulerAngles(0.25, -0.15, 0.7)
        v_b = ASL.Vec3(10.0, -3.0, 2.0)
        v_n = body_to_ned(e, v_b)
        @test v_n ≈ dcm_n_from_b(e) * v_b atol=1e-12
        @test ned_to_body(e, v_n) ≈ v_b atol=1e-12
        assert_zero_alloc(body_to_ned, e, v_b)
        assert_zero_alloc(ned_to_body, e, v_n)

        C_bw = dcm_b_from_w(0.12, -0.05)
        @test C_bw * transpose(C_bw) ≈ I atol=1e-12
        @test det(C_bw) ≈ 1.0 atol=1e-12
        @test C_bw ≈ transpose(dcm_w_from_b(0.12, -0.05)) atol=1e-12
        assert_zero_alloc(dcm_b_from_w, 0.12, -0.05)

        C_en = dcm_e_from_n(deg2rad(38.9), deg2rad(-77.4))
        @test C_en * transpose(C_en) ≈ I atol=1e-12
        @test C_en ≈ transpose(dcm_n_from_e(deg2rad(38.9), deg2rad(-77.4))) atol=1e-12
        assert_zero_alloc(dcm_e_from_n, deg2rad(38.9), deg2rad(-77.4))

        # gravity_j2_j3_ecef direct check (J3 introduces ~ -3.72e-5 m/s² z-asymmetry at equator) & zero-alloc
        r_eq = ASL.Vec3(WGS84_A, 0.0, 0.0)
        g_eq = gravity_j2_j3_ecef(r_eq)
        @test g_eq[1] < -9.78 && abs(g_eq[2]) < 1e-12 && abs(g_eq[3]) < 1e-4
        assert_zero_alloc(gravity_j2_j3_ecef, r_eq)
    end

    @testset "State/Euler-12 Round-Trip & Control Re-Exports" begin
        s = RigidBodyState(
            pos_n=ASL.Vec3(120.0, -45.0, -1500.0),
            vel_b=ASL.Vec3(85.0, 2.0, -4.0),
            euler=EulerAngles(0.12, 0.08, -0.5),
            omega_b=ASL.Vec3(0.01, -0.02, 0.03),
        )
        x12 = state_to_euler12(s)
        @test length(x12) == 12
        s2 = euler12_to_state(x12)
        @test s2.pos_n ≈ s.pos_n atol=1e-12
        @test s2.vel_b ≈ s.vel_b atol=1e-12
        @test s2.omega_b ≈ s.omega_b atol=1e-12
        @test abs(dot(s2.quat, s.quat)) ≈ 1.0 atol=1e-12
        assert_zero_alloc(state_to_euler12, s)
        assert_zero_alloc(euler12_to_state, x12)

        # ControlSystemsBase re-exports: ss, series, parallel, c2d, bode, lsim, tzeros
        sys1 = ss([-2.0;;], [2.0;;], [1.0;;], [0.0;;])
        sys2 = ss([-5.0;;], [5.0;;], [1.0;;], [0.0;;])
        sys_ser = ASL.series(sys1, sys2)
        sys_par = ASL.parallel(sys1, sys2)
        @test size(sys_ser.A) == (2, 2)
        @test size(sys_par.A) == (2, 2)

        sys_d = c2d(sys1, 0.05)
        @test sys_d.Ts ≈ 0.05
        @test abs(sys_d.A[1, 1] - exp(-2.0 * 0.05)) < 1e-12

        mag, phase, w = bode(sys1, [0.1, 2.0, 20.0])
        @test length(w) == 3
        @test mag[1, 1, 1] > mag[1, 1, 2] > mag[1, 1, 3]

        t_vec = collect(0.0:0.05:2.0)
        u_vec = ones(1, length(t_vec))
        sim_out = lsim(sys1, u_vec, t_vec)
        @test sim_out.y[1, end] ≈ 1.0 - exp(-4.0) atol=1e-2

        # System with a known zero at s = -3: (s + 3) / (s + 2) => A=[-2], B=[1], C=[1], D=[1]
        sys_z = ss([-2.0;;], [1.0;;], [1.0;;], [1.0;;])
        zs = tzeros(sys_z)
        @test length(zs) == 1 && isapprox(real(zs[1]), -3.0; atol=1e-10)

        # lqg_observer_rhs
        A_o = [0.0 1.0; -4.0 -2.0]
        B_o = [0.0; 1.0;;]
        C_o = [1.0 0.0]
        K_o = [1.0 0.5]
        L_o = [2.0; 1.0;;]
        lqg = LQGController(A_o, B_o, C_o, K_o, L_o)
        x_hat = [0.5, -0.2]
        u_c = [-0.3]
        y_m = [0.6]
        dx_hat = lqg_observer_rhs(lqg, x_hat, u_c, y_m)
        @test dx_hat ≈ A_o * x_hat + B_o * u_c + L_o * (y_m - C_o * x_hat) atol=1e-12
    end

    @testset "Propulsion, Sensors, Gear, Projectile & Codegen Exports" begin
        # TableJetEngine (table axes: Mach, Altitude)
        mach_ax = [0.0, 0.5, 1.0]
        alt_ax = [0.0, 5000.0, 10000.0]
        t_grid = [1.0 0.65 0.35; 0.95 0.62 0.33; 0.90 0.58 0.30]
        tbl_eng = LookupTable((mach_ax, alt_ax), t_grid; axis_names=("mach", "alt"))
        eng = TableJetEngine(20_000.0, tbl_eng; tsfc=2.0e-5)
        atm5 = isa_atmosphere(5000.0)
        air5 = AirData(0.5 * atm5.speed_of_sound, 0.0, 0.0, 0.5, 0.5 * atm5.density * (0.5 * atm5.speed_of_sound)^2)
        w_eng = propulsion_wrench(eng, 0.8, air5, atm5, 5000.0)
        @test w_eng.force_b[1] ≈ 20_000.0 * 0.8 * 0.62 atol=1e-6

        # AirDataSensor & sample_air_data
        ads = AirDataSensor(; airspeed_noise_std=0.2, angle_noise_std=0.002)
        air_true = AirData(120.0, 0.05, -0.02, 0.35, 0.5 * 1.225 * 120.0^2)
        rng = MersenneTwister(2026)
        air_meas = sample_air_data(ads, air_true; rng=rng)
        @test abs(air_meas.airspeed - air_true.airspeed) < 2.0
        @test abs(air_meas.alpha - air_true.alpha) < 0.02
        @test abs(air_meas.beta - air_true.beta) < 0.02

        # strut_wrench (compressed vs airborne)
        strut = GearStrut(ASL.Vec3(0.0, 0.0, 1.5); spring_k=40_000.0, damping_c=3_000.0)
        s_ground = RigidBodyState(pos_n=ASL.Vec3(0.0, 0.0, -1.2), vel_b=ASL.Vec3(20.0, 0.0, 0.5))
        s_air = RigidBodyState(pos_n=ASL.Vec3(0.0, 0.0, -50.0), vel_b=ASL.Vec3(20.0, 0.0, 0.0))
        gc = GearControls(deployed=true, brake_left=0.3, brake_right=0.3)
        w_gnd = strut_wrench(strut, s_ground, gc)
        w_air = strut_wrench(strut, s_air, gc)
        @test w_gnd.force_b[3] < 0.0 # upward normal force in FRD
        @test norm(w_air.force_b) == 0.0 && norm(w_air.moment_b) == 0.0

        # projectile_wrench
        m_ax = [0.0, 1.0, 2.5]
        proj = ProjectileModel(
            MassProperties(40.0, 0.15, 1.8, 1.8),
            0.155;
            CD_table=LookupTable(m_ax, [0.15, 0.35, 0.28]; axis_names=("mach",)),
            CL_alpha_table=LookupTable(m_ax, [1.8, 2.2, 2.0]; axis_names=("mach",)),
            CM_alpha_table=LookupTable(m_ax, [3.0, 3.5, 3.2]; axis_names=("mach",)),
        )
        v_air_b = ASL.Vec3(500.0, 5.0, 15.0)
        air_p = air_data(v_air_b, isa_atmosphere(0.0))
        w_p = projectile_wrench(proj, air_p, v_air_b, ASL.Vec3(800.0, 0.2, -0.1))
        @test w_p.force_b[1] < 0.0 # axial drag opposes forward velocity
        @test all(isfinite, w_p.force_b) && all(isfinite, w_p.moment_b)

        # mavlink_crc16
        crc1 = mavlink_crc16(UInt8[0x09, 0x00, 0x00, 0x01, 0x01, 0x00]; crc_extra=UInt8(50))
        crc2 = mavlink_crc16(UInt8[0x09, 0x00, 0x00, 0x01, 0x01, 0x00]; crc_extra=UInt8(51))
        @test crc1 isa UInt16 && crc1 != crc2

        # export_c_ekf
        mktempdir() do tmpdir
            ekf = ErrorStateEKF(INSState(pos_n=ASL.Vec3(0.0, 0.0, -100.0), vel_n=ASL.Vec3(30.0, 0.0, 0.0)))
            ekf_res = export_c_ekf(ekf, tmpdir; model_name="test_ekf")
            @test isfile(ekf_res.source_path) && isfile(ekf_res.header_path)
            c_ekf_txt = read(ekf_res.source_path, String)
            @test occursin("asl_ekf_init", c_ekf_txt) && occursin("asl_ekf_predict", c_ekf_txt)
        end
    end

    @testset "Self-Contained Disk I/O (load_table, load_jsbsim_xml, load_flight_log)" begin
        mktempdir() do tmpdir
            # load_table (whitespace-delimited) with Throw() extrapolation
            txt_tbl = joinpath(tmpdir, "cl_1d.txt")
            write(txt_tbl, "alpha CL\n-0.1 -0.3\n0.0 0.2\n0.1 0.7\n")
            tbl = load_table(txt_tbl; extrapolation=Throw())
            @test tbl(0.05) ≈ 0.45 atol=1e-12
            @test_throws BoundsError tbl(0.25)

            # load_jsbsim_xml
            xml_path = joinpath(tmpdir, "mini_ac.xml")
            write(xml_path, """
            <?xml version="1.0"?>
            <fdm_config name="mini_ac" version="2.0">
              <metrics>
                <wingarea unit="M2">16.0</wingarea>
                <wingspan unit="M">10.0</wingspan>
                <chord unit="M">1.6</chord>
              </metrics>
              <mass_balance>
                <emptywt unit="KG">1000.0</emptywt>
                <ixx unit="KG*M2">900.0</ixx>
                <iyy unit="KG*M2">1400.0</iyy>
                <izz unit="KG*M2">2000.0</izz>
                <ixz unit="KG*M2">25.0</ixz>
              </mass_balance>
              <aerodynamics>
                <axis name="LIFT">
                  <function name="aero/coefficient/CLalpha">
                    <table>
                      <independentVar lookup="row">aero/alpha-rad</independentVar>
                      <tableData>
                        -0.1  -0.3
                         0.0   0.2
                         0.2   1.2
                      </tableData>
                    </table>
                  </function>
                </axis>
                <axis name="DRAG">
                  <function name="aero/coefficient/CD0">
                    <table>
                      <independentVar lookup="row">aero/alpha-rad</independentVar>
                      <tableData>
                        -0.1  0.03
                         0.0  0.02
                         0.2  0.06
                      </tableData>
                    </table>
                  </function>
                </axis>
              </aerodynamics>
            </fdm_config>
            """)
            ac_xml = load_jsbsim_xml(xml_path)
            @test ac_xml.aircraft.mass.mass ≈ 1000.0
            @test ac_xml.aircraft.aero.geom.S ≈ 16.0

            # load_flight_log
            log_path = joinpath(tmpdir, "flight.csv")
            write(log_path, "time_s,airspeed,alpha,beta\n0.0,60.0,0.04,0.0\n0.1,60.5,0.05,0.01\n")
            flog = load_flight_log(log_path)
            @test length(flog.times) == 2
            @test flog.columns[:airspeed] ≈ [60.0, 60.5]
        end
    end

    @testset "Exception Paths (@test_throws)" begin
        # Out-of-bounds Throw() on LookupTable
        t_throw = LookupTable([0.0, 1.0], [10.0, 20.0]; extrapolation=Throw())
        @test_throws BoundsError t_throw(1.5)
        @test_throws BoundsError t_throw(-0.1)

        # Invalid LookupTable axes / dimensions
        @test_throws ArgumentError LookupTable([1.0, 0.0], [1.0, 2.0])
        @test_throws DimensionMismatch LookupTable([0.0, 1.0, 2.0], [1.0, 2.0])

        # Invalid pack/unpack or euler12 vector length
        @test_throws ArgumentError euler12_to_state(zeros(10))
        @test_throws BoundsError unpack_state(zeros(10))

        # Invalid MassProperties (non-positive mass / inertia)
        @test_throws ArgumentError MassProperties(-10.0, 100.0, 100.0, 100.0)
        @test_throws ArgumentError MassProperties(100.0, -1.0, 100.0, 100.0)

        # Invalid CSV / XML / missing files
        @test_throws SystemError load_table("/nonexistent/asl_missing_table.txt")
        @test_throws SystemError load_jsbsim_xml("/nonexistent/asl_missing_ac.xml")
        @test_throws SystemError load_flight_log("/nonexistent/asl_missing_log.csv")

        # Invalid C model identifier in export_c_model / export_c_ekf
        mktempdir() do tmpdir
            @test_throws ArgumentError export_c_model(f16_benchmark_model(), tmpdir; model_name="bad;name")
            @test_throws ArgumentError export_c_ekf(ErrorStateEKF(INSState()), tmpdir; model_name="123invalid")
        end

        # Invalid MAVLink UDP port
        @test_throws ArgumentError open_mavlink_udp(; local_host="127.0.0.1", local_port=-1)
    end
end
