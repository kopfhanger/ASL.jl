using Test
using LinearAlgebra
using StaticArrays
using ForwardDiff
using ASL

struct _B3ScaleDyn
    a::Float64
end
(f::_B3ScaleDyn)(x) = f.a .* x

@testset "Batch 3 Audit Regressions (P0-14..16, P1-07..17, P2-01..18)" begin
    @testset "P0-14: FMI 2.0 XML & C99 Codegen Guards" begin
        model = cessna172_benchmark_model()
        mktempdir() do dir
            @test_throws ArgumentError export_c_model(model, dir; model_name="bad-name;rm")
            out = export_c_model(model, dir; model_name="c172_b3")
            xml = read(out.xml_path, String)
            @test occursin("<Derivatives>", xml)
            @test occursin("der(pos_N)", xml)
            @test occursin("der(omega_r)", xml)
            csrc = read(out.source_path, String)
            @test occursin("fmi2GetTypesPlatform", csrc)
            @test occursin("fmi2GetVersion", csrc)
            @test occursin("fmi2SetDebugLogging", csrc)
            @test occursin("fmi2FreeInstance", csrc)
            @test occursin("fmi2Reset", csrc)
            @test occursin("ASL_FMI_EXPORT", csrc)
        end
    end

    @testset "P1-07 & P2-13: Landing Gear Enum, Friction Ellipse & Compressed Arm" begin
        @test ASL.GEAR_CENTER isa ASL.GearSide
        @test ASL.GEAR_LEFT isa ASL.GearSide
        @test ASL.GEAR_RIGHT isa ASL.GearSide
        g = GearStrut(ASL.Vec3(1.0, 0.0, 1.0); side=:center)
        @test g.side === ASL.GEAR_CENTER
        @test isbitstype(typeof(g))
        @test_throws ArgumentError GearStrut(ASL.Vec3(1.0, 0.0, 1.0); side=:invalid)

        # ForwardDiff through landing_gear_wrench
        lg = tricycle_gear()
        mp = cessna172_benchmark_model().mass
        df_dz = ForwardDiff.derivative(
            z -> landing_gear_wrench(
                lg,
                RigidBodyState(pos_n=ASL.Vec3(0.0, 0.0, z), vel_b=ASL.Vec3(15.0, 1.0, 0.2)),
                GearControls(brake_left=0.5, brake_right=0.5);
                cg=mp.cg,
            ).force_b[3],
            -1.1,
        )
        @test isfinite(df_dz)
    end

    @testset "P1-08: analyze_modes Retains All Unique Modes" begin
        # 1 complex pair + 2 real modes (one unstable +0.5) -> must keep all 3 longitudinal modes
        A_lon = Float64[
            -0.5  2.0  0.0  0.0;
            -2.0 -0.5  0.0  0.0;
             0.0  0.0 -1.0  0.0;
             0.0  0.0  0.0  0.5
        ]
        A_lat = Float64[
            -0.3  1.5  0.0  0.0;
            -1.5 -0.3  0.0  0.0;
             0.0  0.0 -2.0  0.0;
             0.0  0.0  0.0 -0.02
        ]
        lin = LinearizedModel(
            zeros(12, 12), zeros(12, 4), Matrix{Float64}(I, 12, 12), zeros(12, 4), nothing,
            A_lon, zeros(4, 2), nothing,
            A_lat, zeros(4, 2), nothing,
            zeros(SVector{12,Float64}), zeros(SVector{4,Float64}),
            ASL.LINEAR_STATE_NAMES, ASL.LINEAR_INPUT_NAMES, collect(ASL.LINEAR_STATE_NAMES), nothing,
        )
        modes = analyze_modes(lin)
        # 3 longitudinal + 3 lateral = 6 unique modes, including the +0.5 unstable pole
        @test length(modes.all_modes) == 6
        @test any(m -> real(m.eigenvalue) > 0.4, modes.all_modes)
    end

    @testset "P1-09: SysID Validation & Scaled Ridge" begin
        m = cessna172_benchmark_model()
        @test_throws ArgumentError estimate_aero_derivatives(
            m.aero.geom, AirData{Float64}[], ASL.Vec3{Float64}[], ControlDeflections{Float64}[],
            ASL.Vec3{Float64}[], ASL.Vec3{Float64}[],
        )
        @test_throws ArgumentError estimate_frequency_response(Float64[1.0, 2.0], Float64[1.0, 2.0], 0.0, [1.0, 2.0])
    end

    @testset "P1-11 & P2-18: Trim Wind & Envelope Kwargs" begin
        m = cessna172_benchmark_model()
        tr_calm = trim_aircraft(m, TrimCondition(airspeed=55.0, altitude=1000.0))
        tr_wind = trim_aircraft(m, TrimCondition(airspeed=55.0, altitude=1000.0); wind_n=ASL.Vec3(10.0, 0.0, 0.0))
        @test tr_calm.converged && tr_wind.converged
        # With 10 m/s tailwind, ground-referenced body u should be ~10 m/s higher for same airspeed
        @test isapprox(tr_wind.state.vel_b[1] - tr_calm.state.vel_b[1], 10.0; atol=1.0)
    end

    @testset "P1-12: SystemGraph Duplicate Input Check & Dual Support" begin
        g1 = GainLawBlock(:g1, (u, t) -> [1.0], 0, 1)
        g2 = GainLawBlock(:g2, (u, t) -> [2.0], 0, 1)
        g3 = GainLawBlock(:g3, (u, t) -> [3.0 * u[1]], 1, 1)
        g_dup = SystemGraph(
            [g1, g2, g3],
            [SignalConnection(:g1, 1, :g3, 1), SignalConnection(:g2, 1, :g3, 1)],
        )
        @test_throws ArgumentError compile_system(g_dup)
    end

    @testset "P1-14 & P1-15: JSBSim XML & Flight Log Hardening" begin
        bad_xml = "<fdm_config name=\"bad\"><mass_balance></metrics></fdm_config>"
        @test_throws ArgumentError parse_jsbsim_xml(bad_xml)

        non_mono_csv = "time,u,v,w\n0.0,10,0,0\n0.2,10,0,0\n0.1,10,0,0\n"
        mktemp() do path, io
            write(io, non_mono_csv)
            close(io)
            @test_throws ArgumentError load_flight_log(path)
        end
    end

    @testset "P1-16 & P1-17: ForwardDiff AD Smoke Tests Across Core & Physics" begin
        # Coordinates & geodesy with ForwardDiff.Dual
        d_dcm = ForwardDiff.derivative(θ -> dcm_b_from_n(EulerAngles(0.0, θ, 0.0))[1, 3], 0.1)
        @test isapprox(d_dcm, -cos(0.1); atol=1e-10)
        d_grav = ForwardDiff.derivative(h -> gravity_wgs84(0.5, h), 1000.0)
        @test d_grav < 0.0

        # INS propagate Dual
        s_ins = INSState(pos_n=ASL.Vec3(0.0, 0.0, -100.0), vel_n=ASL.Vec3(50.0, 0.0, 0.0))
        d_v = ForwardDiff.derivative(
            ax -> ins_propagate(s_ins, ASL.Vec3(ax, 0.0, -G0), ASL.Vec3(0.0, 0.0, 0.0), 0.01).vel_n[1],
            1.0,
        )
        @test isapprox(d_v, 0.01; atol=1e-10)

        # Sensors Dual & MagnetometerModel normalize_field=false default + Vector quat
        mag = MagnetometerModel(field_n=ASL.Vec3(20.0, 0.0, 40.0), noise_std=0.0)
        @test isapprox(norm(mag.field_n), hypot(20.0, 40.0); rtol=1e-12)
        m_vec = sample_magnetometer(mag, [1.0, 0.0, 0.0, 0.0])
        @test m_vec ≈ ASL.Vec3(20.0, 0.0, 40.0)
        d_baro = ForwardDiff.derivative(
            z -> sample_baro(BaroAltimeter(noise_std=0.0), ASL.Vec3(0.0, 0.0, z)),
            -500.0,
        )
        @test isapprox(d_baro, -1.0; atol=1e-10)

        # Wind turbulence Dual
        d_ws = ForwardDiff.derivative(h -> wind_shear_ned(WindShearModel(), h)[1], 50.0)
        @test isfinite(d_ws)

        # Guidance & formation Dual
        d_form = ForwardDiff.derivative(
            kp -> formation_guidance_accel(
                ASL.Vec3(0.0, 0.0, -100.0), ASL.Vec3(20.0, 0.0, 0.0),
                ASL.Vec3(30.0, 0.0, -100.0), ASL.Vec3(20.0, 0.0, 0.0),
                FormationSlot(ASL.Vec3(-20.0, 20.0, 0.0); kp=kp),
            )[1],
            0.6,
        )
        @test isfinite(d_form)

        # Environment physics Dual
        rwy = RunwaySurfaceModel(condition=:wet)
        @test isfinite(ForwardDiff.derivative(x -> runway_elevation_profile(rwy, x), 10.0))
        @test isfinite(ForwardDiff.derivative(s -> tire_mu_slip(rwy, s), 0.1))
        slosh = FuelSloshModel()
        st_slosh = FuelSloshState(slosh)
        @test isfinite(ForwardDiff.derivative(fy -> fuel_slosh_rhs(slosh, st_slosh, ASL.Vec3(0.0, fy, -G0), 1000.0).force_b[2], 1.0))

        # NDI Dual
        m = cessna172_benchmark_model()
        s_rb = RigidBodyState(vel_b=ASL.Vec3(50.0, 0.0, 0.0), pos_n=ASL.Vec3(0.0, 0.0, -500.0))
        ndi = NDIController()
        d_ndi = ForwardDiff.derivative(
            qcmd -> ndi_rate_control(ndi, m, s_rb, ASL.Vec3(0.0, qcmd, 0.0)).elevator,
            0.1,
        )
        @test isfinite(d_ndi)

        # Quadrotor Dual & reaction torque sign (P2-14)
        qr = quadrotor_x(mass=1.5, arm_length=0.25)
        w_qr = multirotor_wrench(qr, [300.0, 300.0, 0.0, 0.0]) # CW rotors (+1 spin -> reaction torque along -z_b)
        @test w_qr.moment_b[3] < 0.0
        @test isfinite(ForwardDiff.derivative(om -> multirotor_wrench(qr, [om, 200.0, 200.0, 200.0]).force_b[3], 250.0))
    end

    @testset "P2-01..18: Edge Cases & Validation" begin
        # P2-01: LookupTable strict monotonicity
        @test_throws ArgumentError LookupTable(([0.0, 1.0, 1.0],), [1.0, 2.0, 3.0])

        # P2-02: Ground effect continuous at AGL <= 0
        c172 = cessna172_benchmark_model()
        air = air_data(ASL.Vec3(50.0, 0.0, 0.0), isa_atmosphere(0.0))
        w0 = aero_wrench(c172.aero, air, ASL.Vec3(0.0, 0.0, 0.0), ControlDeflections(); agl=0.0)
        wneg = aero_wrench(c172.aero, air, ASL.Vec3(0.0, 0.0, 0.0), ControlDeflections(); agl=-0.5)
        @test w0.force_b ≈ wneg.force_b

        # P2-04: MassProperties SPD check
        @test_throws ArgumentError MassProperties(100.0, ASL.Mat3(-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0))

        # P2-05: ASEModel validation & flutter immediate instability (negative aero damping)
        @test_throws ArgumentError ASEModel(AeroElasticMode[], zeros(0, 0), zeros(0, 0))
        m_unstab = [AeroElasticMode("u", 10.0, 0.0; gen_mass=1.0)]
        ase_u = ASEModel(m_unstab, zeros(1, 1), [-0.5;;])
        fl = flutter_eigenvalue_sweep(ase_u, [50.0, 100.0])
        @test fl.flutter_detected && fl.flutter_speed == 50.0

        # P2-06 / B5-P1-02: Arrestor & Catapult runway heading in NED
        hook = ArrestorHookModel(wire_x=100.0, max_runout=80.0)
        f_east = arrestor_force(hook, ASL.Vec3(0.0, 120.0, 0.0), ASL.Vec3(0.0, 40.0, 0.0); runway_heading=π/2)
        @test abs(f_east[1]) < 1e-9 && f_east[2] < 0.0

        # B5-P1-15: ins_propagate / _rotvec_to_quat ForwardDiff.jacobian finite at zero angular rate
        ins_z = INSState()
        J_ins = ForwardDiff.jacobian(w -> Vector(ins_propagate(ins_z, ASL.Vec3(0.0, 0.0, -G0), w, 0.01).quat), zeros(3))
        @test all(isfinite, J_ins)
        eps_w = 1e-6
        J_ins_fd = zeros(4, 3)
        for j in 1:3
            dw = zeros(3); dw[j] = eps_w
            J_ins_fd[:, j] = (Vector(ins_propagate(ins_z, ASL.Vec3(0.0, 0.0, -G0), dw, 0.01).quat) -
                              Vector(ins_propagate(ins_z, ASL.Vec3(0.0, 0.0, -G0), -dw, 0.01).quat)) / (2eps_w)
        end
        @test isapprox(J_ins, J_ins_fd; atol=1e-8)

        # P2-07: simulate_aircraft dt_ctrl validation
        @test_throws ArgumentError simulate_aircraft(
            c172, RigidBodyState(vel_b=ASL.Vec3(50.0, 0.0, 0.0)), (0.0, 0.1);
            step_control=(cs, s, t, dt) -> (ControlDeflections(), 0.5, GearControls(), cs),
            dt_ctrl=0.0,
        )

        # P2-09: GeometricAttitudeController positive gain check
        @test_throws ArgumentError GeometricAttitudeController(k_R=-1.0)
        @test_throws ArgumentError GeometricAttitudeController(k_omega=0.0)

        # P2-10: Golden comparison spike detection & empty check
        @test_throws ArgumentError compare_golden_arrays(zeros(0, 2), zeros(0, 2))
        ref_mat = fill(100.0, 1000, 1)
        cand_mat = copy(ref_mat)
        cand_mat[500, 1] += 10.0 # large single-point spike (10% peak)
        rep = compare_golden_arrays(ref_mat, cand_mat; tol=GoldenTolerance(atol=1e-4, rtol=1e-2))
        @test !rep.passed

        # P2-12: Zero-quat guard in kinematics
        s_zq = RigidBodyState(quat=SVector(0.0, 0.0, 0.0, 0.0), vel_b=ASL.Vec3(10.0, 0.0, 0.0))
        ds_zq = rigid_body_rhs(s_zq, ASL.Vec3(0.0, 0.0, 0.0), ASL.Vec3(0.0, 0.0, 0.0), c172.mass)
        @test all(isfinite, ds_zq.pos_n) && all(isfinite, ds_zq.vel_b)

        # P2-15: Dubins airplane zero-distance zero-altitude -> gamma == 0
        dp0 = plan_dubins_airplane(ASL.Vec3(0.0, 0.0, -100.0), 0.0, ASL.Vec3(0.0, 0.0, -100.0), 0.0, 50.0, deg2rad(15.0))
        @test dp0.gamma == 0.0

        # P2-16: UKF accepts callable struct
        ukf = UnscentedKalmanFilter([1.0], fill(0.1, 1, 1))
        ukf_predict!(ukf, _B3ScaleDyn(0.9), fill(0.01, 1, 1))
        @test isapprox(ukf.x[1], 0.9; atol=1e-6)
    end
end
