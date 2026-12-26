using Test
using LinearAlgebra
using StaticArrays
using ForwardDiff
using ASL

@testset "Long-Term Batch A & B: Environment Physics & GNC Depth" begin
    @testset "IGRF-13 Geomagnetic Model" begin
        # Washington D.C. area (~39°N, -77.5°E)
        pos_va = GeodeticPosition(deg2rad(39.0), deg2rad(-77.5), 100.0)
        res = igrf_magnetic_field(pos_va; year=2025.0)
        @test res isa GeomagneticFieldResult{Float64}
        @test 45_000.0 < res.total_intensity_nT < 60_000.0
        @test res.ned_nT[3] > 0.0 # positive downward in Northern Hemisphere
        @test isapprox(res.ned_gauss, res.ned_nT * 1e-5; atol=1e-12)
        # Verify geocentric->geodetic rotation sign at 45°N (P0-05):
        # For a radial-down geocentric unit vector (X_gc=0, Z_gc=1), geodetic NED is dcm_n_from_e * (-r_hat_e)
        pos_45 = GeodeticPosition(deg2rad(45.0), 0.0, 0.0)
        r_e45 = lla_to_ecef(pos_45)
        r_hat_e45 = r_e45 / norm(r_e45)
        d_gc_in_ned = dcm_n_from_e(pos_45.lat, pos_45.lon) * (-r_hat_e45)
        ϕ_c45 = asin(r_hat_e45[3])
        ψ_45 = pos_45.lat - ϕ_c45
        @test isapprox(d_gc_in_ned[1], sin(ψ_45); atol=1e-12)
        @test isapprox(d_gc_in_ned[3], cos(ψ_45); atol=1e-12)
        res_45 = igrf_magnetic_field(pos_45; year=2020.0)
        @test 57.0 < rad2deg(res_45.inclination) < 62.5
        # Equator check: Gulf of Guinea (0°, 0°) is south of magnetic equator
        pos_eq = GeodeticPosition(0.0, 0.0, 0.0)
        res_eq = igrf_magnetic_field(pos_eq; year=2025.0)
        @test abs(rad2deg(res_eq.inclination)) < 35.0
        @test res_eq.horizontal_intensity_nT > 20_000.0
        assert_zero_alloc(p -> igrf_magnetic_field(p; year=2025.0), pos_va)
        # Batch 5D: ForwardDiff at poles lat = ±π/2 must be finite (no NaN from asin)
        for pole_lat in (π / 2, -π / 2)
            d_pole = ForwardDiff.derivative(lat -> igrf_magnetic_field(GeodeticPosition(lat, 0.3, 1000.0)).ned_nT, pole_lat)
            @test all(isfinite, d_pole)
        end
    end

    @testset "J2 / J3 Zonal Harmonic Gravity & Spherical Earth RHS" begin
        pos_eq = GeodeticPosition(0.0, 0.0, 0.0)
        pos_pole = GeodeticPosition(deg2rad(89.9), 0.0, 0.0)
        g_eq = gravity_j2_j3_ned(pos_eq)
        g_pole = gravity_j2_j3_ned(pos_pole)
        @test 9.75 < g_eq[3] < 9.81
        @test 9.81 < g_pole[3] < 9.86
        @test g_pole[3] > g_eq[3]
        assert_zero_alloc(gravity_j2_j3_ned, pos_eq)

        # P0-04: Verify gravity_j2_j3_ecef == +∇U (conservative, curl-free field)
        U_j2_j3(r) = begin
            x, y, z = r[1], r[2], r[3]
            rmag = sqrt(x*x + y*y + z*z)
            zr = z / rmag
            Re_r = WGS84_A / rmag
            (WGS84_GM / rmag) * (
                1.0 -
                0.5 * WGS84_J2 * Re_r^2 * (3.0 * zr^2 - 1.0) -
                0.5 * WGS84_J3 * Re_r^3 * (5.0 * zr^3 - 3.0 * zr)
            )
        end
        for pt in ([WGS84_A, 0.0, 0.0], [4.5e6, 2.0e6, 4.0e6], [1.0e6, -3.0e6, -5.5e6])
            g_num = gravity_j2_j3_ecef(pt)
            g_ad = ForwardDiff.gradient(U_j2_j3, pt)
            @test isapprox(g_num, g_ad; atol=1e-12, rtol=1e-12)
            J_g = ForwardDiff.jacobian(gravity_j2_j3_ecef, pt)
            @test isapprox(J_g, transpose(J_g); atol=1e-16)
        end

        # spherical_earth_rhs with include_j2_j3=true vs false
        pos = GeodeticPosition(deg2rad(35.0), deg2rad(-115.0), 50_000.0)
        vel_e = ASL.Vec3(0.0, 1500.0, 0.0)
        quat = SVector{4}(1.0, 0.0, 0.0, 0.0)
        omega_b = ASL.Vec3(0.0, 0.0, 0.0)
        F_b = ASL.Vec3(0.0, 0.0, 0.0)
        M_b = ASL.Vec3(0.0, 0.0, 0.0)
        mass = MassProperties(100.0, Mat3(100.0 * I))
        du_std = spherical_earth_rhs(pos, vel_e, quat, omega_b, F_b, M_b, mass; include_j2_j3=false)
        du_j23 = spherical_earth_rhs(pos, vel_e, quat, omega_b, F_b, M_b, mass; include_j2_j3=true)
        @test norm(du_std.vel_dot - du_j23.vel_dot) > 1e-4
        @test norm(du_std.vel_dot - du_j23.vel_dot) < 0.1
    end

    @testset "Multi-Mode ASE & Flutter Eigenvalue Sweep" begin
        modes = [
            AeroElasticMode("bend1", 25.0, 0.02; gen_mass=1.0),
            AeroElasticMode("tors1", 55.0, 0.02; gen_mass=1.0),
        ]
        # Coupling stiffness/damping that induces coalescence flutter at high qbar
        K_aero = [0.05 0.18; -0.14 -0.04]
        C_aero = [0.01 0.0; 0.0 0.01]
        ase = ASEModel(modes, K_aero, C_aero)
        ss0 = ase_state_space(ase, 0.0, 100.0)
        @test size(ss0.A) == (4, 4)
        @test all(real.(eigvals(ss0.A)) .< 0.0)

        flut = flutter_eigenvalue_sweep(ase, 50.0:25.0:450.0; altitude=0.0)
        @test flut isa FlutterResult{Float64}
        @test flut.flutter_detected
        @test 50.0 < flut.flutter_speed < 450.0
        @test flut.flutter_frequency_rad > 0.0
        @test_throws ArgumentError AeroElasticMode("bad_w", 0.0, 0.02)
        @test_throws ArgumentError AeroElasticMode("bad_z", 10.0, -0.01)
        @test_throws ArgumentError AeroElasticMode("bad_m", 10.0, 0.02; gen_mass=0.0)
        @test_throws ArgumentError AeroElasticMode("bad4", 10.0, -0.05, 1.0)
        @test_throws ArgumentError AeroElasticMode{Float64}("bad4t", 10.0, -0.05, 1.0)
    end

    @testset "Fuel Slosh Pendulum & Variable-CG" begin
        slosh = FuelSloshModel(; tank_pos_b=ASL.Vec3(0.5, 0.0, 0.1), pendulum_length=0.4, damping_ratio=0.1, initial_fuel_mass=150.0, mass_flow_rate=0.5)
        st = FuelSloshState(0.05, -0.03, 0.0, 0.0, 150.0)
        res = fuel_slosh_rhs(slosh, st, ASL.Vec3(0.2, 0.5, -9.81), 850.0)
        @test res.state_dot.fuel_mass == -0.5
        @test norm(res.force_b) > 0.0
        @test norm(res.moment_b) > 0.0
        @test res.cg_shift_b[3] > 0.0
        assert_zero_alloc((s, x, f, m) -> fuel_slosh_rhs(s, x, f, m), slosh, st, ASL.Vec3(0.2, 0.5, -9.81), 850.0)

        # P0-07: Steady forward acceleration f_x = +5 m/s² => equilibrium θ_y = -f_x / g < 0
        slosh_eq = FuelSloshModel(; pendulum_length=0.5, damping_ratio=0.1, initial_fuel_mass=100.0, mass_flow_rate=0.0)
        θy_eq = -5.0 / G0
        st_eq = FuelSloshState(0.0, θy_eq, 0.0, 0.0, 100.0)
        res_eq = fuel_slosh_rhs(slosh_eq, st_eq, ASL.Vec3(5.0, 0.0, -G0), 500.0)
        @test abs(res_eq.state_dot.omega_y) < 1e-12
        # At zero deflection under forward acceleration f_x = +5, transient reaction force is +m_f * f_x
        st_zero = FuelSloshState(0.0, 0.0, 0.0, 0.0, 100.0)
        res_tr = fuel_slosh_rhs(slosh_eq, st_zero, ASL.Vec3(5.0, 0.0, -G0), 500.0)
        @test isapprox(res_tr.force_b[1], 500.0; atol=1e-10)
    end

    @testset "Runway Surface, Tire mu-Slip, Arrestor & Catapult" begin
        dry = RunwaySurfaceModel(; condition=:dry)
        wet = RunwaySurfaceModel(; condition=:wet)
        icy = RunwaySurfaceModel(; condition=:icy)
        @test abs(runway_elevation_profile(dry, 12.3)) <= dry.roughness_amp
        @test tire_mu_slip(dry, 0.15) > tire_mu_slip(wet, 0.15) > tire_mu_slip(icy, 0.15) > 0.0

        hook = ArrestorHookModel(; wire_x=100.0, max_runout=80.0, stiffness=40_000.0, damping=10_000.0)
        @test arrestor_force(hook, ASL.Vec3(95.0, 0.0, 0.0), ASL.Vec3(50.0, 0.0, 0.0)) == ASL.Vec3(0.0, 0.0, 0.0)
        f_arr = arrestor_force(hook, ASL.Vec3(120.0, 0.0, 0.0), ASL.Vec3(50.0, 0.0, 0.0))
        @test f_arr[1] < -1.0e6

        cat = CatapultModel(; stroke_length=90.0, thrust_force=300_000.0)
        @test catapult_force(cat, ASL.Vec3(40.0, 0.0, 0.0))[1] == 300_000.0
        @test catapult_force(cat, ASL.Vec3(95.0, 0.0, 0.0))[1] == 0.0

        # B5-P1-02: Unified NED velocity projection & force direction
        v_crab = ASL.Vec3(50.0 * cos(deg2rad(30.0)), 50.0 * sin(deg2rad(30.0)), 0.0)
        f_crab = arrestor_force(hook, ASL.Vec3(120.0, 0.0, 0.0), v_crab; runway_heading=0.0)
        @test isapprox(f_crab[1], -(hook.stiffness * 20.0 + hook.damping * v_crab[1]); atol=1e-9)
        @test dot(f_crab, v_crab) < 0.0
        @test arrestor_force(hook, ASL.Vec3(120.0, 0.0, 0.0), ASL.Vec3(-10.0, 0.0, 0.0)) == ASL.Vec3(0.0, 0.0, 0.0)
        f_cat_e = catapult_force(cat, ASL.Vec3(0.0, 40.0, 0.0); runway_heading=π/2)
        @test abs(f_cat_e[1]) < 1e-9 && isapprox(f_cat_e[2], 300_000.0; atol=1e-9)
    end

    @testset "L1 Adaptive & MRAC Controllers" begin
        A_m = [-2.0 0.0; 0.0 -3.0]
        B_m = [1.0 0.0; 0.0 1.5]
        l1 = L1AdaptiveController(A_m, B_m; omega_c=20.0)
        x = [0.0, 0.0]
        r = [1.0, -0.5]
        dt = 0.01
        d_unc = [0.4, -0.3]
        for _ in 1:300
            out = step_l1_adaptive!(l1, x, r, dt)
            x = x + dt * (A_m * x + B_m * (out.u + d_unc))
        end
        @test norm(x - r) < 0.15

        # P0-13: Constant matched disturbance σ = 2.0 converges accurately (no 11% K_sp/A_m mismatch)
        l1_d = L1AdaptiveController([-2.0;;], [1.0;;]; K_sp=[10.0;;], omega_c=20.0)
        xd = [0.0]
        rd = [1.0]
        for _ in 1:400
            out_d = step_l1_adaptive!(l1_d, xd, rd, dt)
            xd = xd .+ dt .* (-2.0 .* xd .+ (out_d.u[1] + 2.0))
        end
        @test abs(l1_d.sigma_hat[1] - 2.0) < 0.05

        # P0-13: Singular A_m (pure integrator, nx=2, nu=1) with C=[1 0] does not throw
        A_int = [0.0 1.0; 0.0 -2.0]
        B_int = [0.0; 1.0;;]
        l1_int = L1AdaptiveController(A_int, B_int; C=[1.0 0.0])
        @test size(l1_int.K_g) == (1, 1)
        out_int = step_l1_adaptive!(l1_int, [0.1, 0.0], [1.0], 0.01)
        @test all(isfinite, out_int.u)

        # B5-P0-02: Oscillatory Hurwitz 2nd-order system (ω_n=20, ζ=0.1, K_sp=0.1I, dt=0.05) converges without diverging
        ωn, ζ = 20.0, 0.1
        A_osc = [0.0 1.0; -ωn^2 -2*ζ*ωn]
        B_osc = Matrix{Float64}(I, 2, 2)
        l1_osc = L1AdaptiveController(A_osc, B_osc; K_sp=0.1 * Matrix{Float64}(I, 2, 2), omega_c=20.0)
        σ_osc = [0.5, -0.8]
        x_osc = [0.0, 0.0]
        r_osc = [0.0, 0.0]
        Φ_osc, Γ_osc = ASL._l1_zoh_matrices(A_osc, 0.05)
        for _ in 1:200
            out_o = step_l1_adaptive!(l1_osc, x_osc, r_osc, 0.05)
            x_osc = Φ_osc * x_osc + Γ_osc * (B_osc * (out_o.u + σ_osc))
        end
        @test all(isfinite, l1_osc.sigma_hat)
        @test norm(l1_osc.sigma_hat - σ_osc) < 0.05

        # B5-P0-02: Real pole A_s = -2, dt = 0.01, σ = 1.0 -> overshoot < 10%, ss error < 1e-2
        A_rp = [-2.0;;]
        B_rp = [1.0;;]
        l1_rp = L1AdaptiveController(A_rp, B_rp; K_sp=[0.0;;], omega_c=25.0)
        x_rp = [0.0]
        max_sigma = -Inf
        for _ in 1:200
            out_r = step_l1_adaptive!(l1_rp, x_rp, [0.0], 0.01)
            max_sigma = max(max_sigma, out_r.sigma_hat[1])
            x_rp = exp(-2.0 * 0.01) .* x_rp .+ ((1.0 - exp(-2.0 * 0.01)) / 2.0) .* (out_r.u .+ 1.0)
        end
        @test max_sigma <= 1.10
        @test abs(l1_rp.sigma_hat[1] - 1.0) < 1e-2

        # Batch 5D: Default K_sp=10*I at dt=0.2 (exact ZOH predictor, no exponential blowup)
        l1_def = L1AdaptiveController([-2.0;;], [1.0;;]; omega_c=20.0)
        x_def = [0.0]
        Φ_def, Γ_def = ASL._l1_zoh_matrices([-2.0;;], 0.2)
        for _ in 1:80
            out_df = step_l1_adaptive!(l1_def, x_def, [0.0], 0.2)
            x_def = Φ_def * x_def + Γ_def * ([1.0;;] * (out_df.u .+ 1.5))
        end
        @test all(isfinite, l1_def.sigma_hat)
        @test abs(l1_def.sigma_hat[1] - 1.5) < 1e-2

        # Batch 5D: Oscillatory system with default K_sp=10*I has no 100x spike
        l1_osc_def = L1AdaptiveController(A_osc, B_osc; omega_c=20.0)
        x_od = [0.0, 0.0]
        max_od = 0.0
        for _ in 1:100
            out_od = step_l1_adaptive!(l1_osc_def, x_od, [0.0, 0.0], 0.05)
            max_od = max(max_od, norm(out_od.sigma_hat))
            x_od = Φ_osc * x_od + Γ_osc * (B_osc * (out_od.u + σ_osc))
        end
        @test all(isfinite, l1_osc_def.sigma_hat)
        @test max_od < 5.0 * norm(σ_osc)
        @test norm(l1_osc_def.sigma_hat - σ_osc) < 0.05

        mrac = MRACController(A_m, B_m; gamma_x=15.0, gamma_r=15.0)
        x2 = [0.0, 0.0]
        r2 = [1.0, 0.5]
        for _ in 1:400
            out = step_mrac!(mrac, x2, r2, dt)
            # Plant with slightly degraded control effectiveness
            x2 = x2 + dt * (A_m * x2 + 0.8 * B_m * out.u)
        end
        @test norm(x2 - mrac.x_m) < 0.1

        # P0-13 / B5-P1-13: MRAC rejects mismatched nr != nu, unstable A_m, and mismatched dims; sigma_mod bounds drift
        @test_throws ArgumentError MRACController(A_m, B_m; nr=1)
        @test_throws ArgumentError MRACController([1.0;;], [1.0;;])
        @test_throws DimensionMismatch MRACController(A_m, [1.0; 2.0; 3.0;;])
        @test_throws DimensionMismatch MRACController(A_m, B_m; Q=Matrix{Float64}(I, 3, 3))
        mrac_s = MRACController(A_m, B_m; gamma_x=5.0, gamma_r=5.0, sigma_mod=0.5)
        for k in 1:300
            noise = [0.05 * sin(k), -0.05 * cos(k)]
            step_mrac!(mrac_s, mrac_s.x_m + noise, [1.0, 0.5], dt)
        end
        @test norm(mrac_s.K_x) < 10.0 && norm(mrac_s.K_r) < 10.0
    end

    @testset "UKF & RTS Fixed-Interval Smoother" begin
        dt = 0.05
        F = [1.0 dt; 0.0 1.0]
        H = [1.0 0.0]
        Q = Diagonal([1e-4, 1e-3])
        R = fill(0.05^2, 1, 1)
        f_dyn(x) = F * x
        h_meas(x) = [x[1]]

        # P1-04: invalid kappa <= -n throws ArgumentError
        @test_throws ArgumentError UnscentedKalmanFilter([0.0, 0.0], Matrix{Float64}(I, 2, 2); kappa=-2.0)

        N = 40
        x_true = Vector{Vector{Float64}}(undef, N)
        x_true[1] = [0.0, 2.0]
        for k in 2:N
            x_true[k] = f_dyn(x_true[k - 1])
        end

        # Use deterministic synthetic noise to verify RTS strictly improves over forward filter
        ukf = UnscentedKalmanFilter([0.5, 1.5], Matrix(Diagonal([1.0, 1.0])))
        x_filt = Vector{Vector{Float64}}(undef, N)
        P_filt = Vector{Matrix{Float64}}(undef, N)
        x_pred = Vector{Vector{Float64}}(undef, N)
        P_pred = Vector{Matrix{Float64}}(undef, N)
        F_mats = [F for _ in 1:N]

        for k in 1:N
            if k > 1
                ukf_predict!(ukf, f_dyn, Q)
            end
            x_pred[k] = copy(ukf.x)
            P_pred[k] = copy(ukf.P)
            z_noisy = [x_true[k][1] + 0.04 * sin(1.7 * k)]
            ukf_update!(ukf, h_meas, z_noisy, R)
            x_filt[k] = copy(ukf.x)
            P_filt[k] = copy(ukf.P)
        end
        @test norm(x_filt[end] - x_true[end]) < 0.2

        sm = rts_smooth(x_filt, P_filt, x_pred, P_pred, F_mats)
        err_filt = sum(norm(x_filt[k] - x_true[k]) for k in 1:N) / N
        err_smooth = sum(norm(sm.x_smooth[k] - x_true[k]) for k in 1:N) / N
        @test err_smooth < err_filt
        @test_throws DimensionMismatch rts_smooth(x_filt, P_filt[1:end-1], x_pred, P_pred, F_mats)
    end

    @testset "Optical Flow, TERCOM & Tightly-Coupled GNSS EKF Updates" begin
        ins0 = INSState(pos_n=ASL.Vec3(10.0, -5.0, -100.0), vel_n=ASL.Vec3(20.0, 2.0, 0.0))
        ekf = ErrorStateEKF(ins0)

        # Optical flow update pulls velocity toward measured body velocity (with gyro derotation)
        of = OpticalFlowMeasurement(25.0 / 100.0 + 0.1, -0.05, 100.0)
        ekf_update_optical_flow!(ekf, of; omega_b=ASL.Vec3(0.05, 0.1, 0.0), sigma_vel=0.2)
        @test ekf.state.vel_n[1] > 20.5

        # P1-02: TERCOM update with sloped DEM updates horizontal position (p_N, p_E)
        ekf_t = ErrorStateEKF(INSState(pos_n=ASL.Vec3(5.0, 0.0, -100.0)))
        dem_slope(n, e) = 0.2 * n + 0.1 * e
        # True position (0, 0, -100) => terrain = 0, radar_agl = 100
        ekf_update_tercom!(ekf_t, 100.0, dem_slope; sigma_alt=0.5)
        @test abs(ekf_t.state.pos_n[1]) < 5.0

        # P1-03: Tightly-coupled GNSS pseudorange + Doppler update improves both pos and vel
        ref_lla = GeodeticPosition(deg2rad(37.0), deg2rad(-122.0), 0.0)
        true_pos_n = ASL.Vec3(15.0, -2.0, -105.0)
        true_vel_n = ASL.Vec3(25.0, -3.0, 1.0)
        C_en = dcm_e_from_n(ref_lla.lat, ref_lla.lon)
        r_rx_true = lla_to_ecef(ned_to_lla(true_pos_n, ref_lla))
        v_rx_true_e = C_en * true_vel_n
        sat_dirs = [ASL.Vec3(1.0, 0.2, 0.8), ASL.Vec3(-0.7, 0.6, 0.5), ASL.Vec3(0.1, -0.8, 0.6), ASL.Vec3(-0.3, -0.4, 0.9)]
        obs = map(sat_dirs) do d
            u_d = normalize(d)
            sat_pos = r_rx_true + 2.0e7 * u_d
            sat_vel = ASL.Vec3(100.0, -200.0, 50.0)
            pr = norm(sat_pos - r_rx_true)
            dp = dot(u_d, sat_vel - v_rx_true_e)
            TightGNSSObservation(sat_pos, sat_vel, pr, dp)
        end
        err_p_before = norm(ekf.state.pos_n - true_pos_n)
        err_v_before = norm(ekf.state.vel_n - true_vel_n)
        ekf_update_tight_gnss!(ekf, obs, ref_lla; sigma_pr=1.0, sigma_doppler=0.2)
        @test norm(ekf.state.pos_n - true_pos_n) < err_p_before
        @test norm(ekf.state.vel_n - true_vel_n) < err_v_before
    end
end
