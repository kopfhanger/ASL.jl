using Test
using LinearAlgebra
using Random
using StaticArrays
using ASL

const _NavVec3 = ASL.Vec3

@testset "Track 2 & Track 3: Sensors, Strapdown INS/ES-EKF & System Identification" begin
    @testset "Sensor Models & Zero-Alloc INS Propagation" begin
        rng = MersenneTwister(42)
        imu = IMUModel(;
            accel_bias_init=_NavVec3(0.05, -0.04, 0.03),
            gyro_bias_init=_NavVec3(0.002, -0.001, 0.0015),
            accel_noise_std=0.01,
            gyro_noise_std=0.0005,
            accel_rw_std=0.0,
            gyro_rw_std=0.0,
        )
        ist = IMUState(imu)
        meas, ist2 = sample_imu(imu, _NavVec3(0.0, 0.0, -G0), _NavVec3(0.0, 0.0, 0.0), ist, 0.01; rng=rng)
        @test abs(meas.accel_b[3] + G0) < 0.2

        # Saturation test
        meas_sat, _ = sample_imu(imu, _NavVec3(500.0, 0.0, 0.0), _NavVec3(100.0, 0.0, 0.0), ist, 0.01; rng=rng)
        @test meas_sat.accel_b[1] == imu.accel_limit
        @test meas_sat.gyro_b[1] == imu.gyro_limit

        # Baro, Magnetometer, GNSS, AirData
        baro = BaroAltimeter(; bias=1.0, noise_std=0.0)
        @test sample_baro(baro, _NavVec3(0.0, 0.0, -100.0); rng=rng) == 101.0

        mag = MagnetometerModel(; noise_std=0.0)
        q_id = SVector(1.0, 0.0, 0.0, 0.0)
        @test isapprox(sample_magnetometer(mag, q_id; rng=rng), mag.field_n; atol=1e-12)

        gnss = GNSSReceiver(; outage_start=5.0, outage_end=8.0)
        g_ok = sample_gnss(gnss, _NavVec3(10.0, 20.0, -30.0), _NavVec3(1.0, 0.0, 0.0), 2.0; rng=rng)
        @test g_ok.valid
        g_out = sample_gnss(gnss, _NavVec3(10.0, 20.0, -30.0), _NavVec3(1.0, 0.0, 0.0), 6.0; rng=rng)
        @test !g_out.valid

        # Zero-alloc INS propagation
        ins0 = INSState(; pos_n=_NavVec3(0.0, 0.0, -100.0), vel_n=_NavVec3(20.0, 0.0, 0.0))
        assert_zero_alloc(ins_propagate, ins0, _NavVec3(0.0, 0.0, -G0), _NavVec3(0.0, 0.0, 0.0), 0.01)
    end

    @testset "15-State Error-State EKF (INS + GNSS + Baro + Mag)" begin
        rng = MersenneTwister(123)
        dt = 0.02
        T_total = 15.0
        n_steps = Int(T_total / dt)

        # True biases
        ba_true = _NavVec3(0.15, -0.10, 0.08)
        bg_true = _NavVec3(0.008, -0.006, 0.005)
        imu = IMUModel(;
            accel_bias_init=ba_true,
            gyro_bias_init=bg_true,
            accel_noise_std=0.02,
            gyro_noise_std=0.001,
            accel_rw_std=0.0,
            gyro_rw_std=0.0,
        )
        ist = IMUState(imu)
        gnss = GNSSReceiver(; pos_noise_std=_NavVec3(0.5, 0.5, 0.8), vel_noise_std=_NavVec3(0.05, 0.05, 0.08), outage_start=7.0, outage_end=10.0)
        baro = BaroAltimeter(; bias=0.0, noise_std=0.3)
        mag = MagnetometerModel(; noise_std=0.005)

        # Initial true state: level flight + gentle banked turn
        pos_true = _NavVec3(0.0, 0.0, -500.0)
        vel_true = _NavVec3(40.0, 0.0, 0.0)
        eul_true = EulerAngles(0.0, 0.0, 0.0)
        qr0 = quat_n_from_b(eul_true)
        quat_true = SVector{4,Float64}(qr0.q.s, qr0.q.v1, qr0.q.v2, qr0.q.v3)

        # Perturbed initial EKF estimate
        init_est = INSState(;
            pos_n=pos_true + _NavVec3(3.0, -2.0, 1.5),
            vel_n=vel_true + _NavVec3(-0.5, 0.4, 0.2),
            euler=EulerAngles(deg2rad(1.5), deg2rad(-1.0), deg2rad(2.0)),
        )
        ekf = ErrorStateEKF(init_est; sigma_pos=5.0, sigma_vel=1.5, sigma_att=deg2rad(4.0), sigma_ba=0.3, sigma_bg=0.02)

        pos_err_outage = 0.0
        for k in 1:n_steps
            t = k * dt
            # Smooth banked turn trajectory
            omega_true = _NavVec3(0.05 * cos(0.4 * t), 0.03 * sin(0.5 * t), 0.12)
            C_nb = dcm_n_from_b(euler_from_quat_n_from_b(ASL.QuatRotation(quat_true[1], quat_true[2], quat_true[3], quat_true[4])))
            # Centripetal + gravity specific force in body frame
            a_n_true = _NavVec3(-2.0 * sin(0.2 * t), 2.0 * cos(0.2 * t), 0.0)
            f_true_b = transpose(C_nb) * (a_n_true - _NavVec3(0.0, 0.0, G0))

            # Advance truth
            quat_true = ASL._quat_mul_vec(quat_true, ASL._rotvec_to_quat(omega_true * dt))
            vel_true = vel_true + a_n_true * dt
            pos_true = pos_true + vel_true * dt

            # Sample IMU & predict
            meas_imu, ist = sample_imu(imu, f_true_b, omega_true, ist, dt; rng=rng)
            ekf_predict!(ekf, meas_imu.accel_b, meas_imu.gyro_b, dt)

            # 10 Hz GNSS + Baro + Mag updates
            if k % 5 == 0
                g_meas = sample_gnss(gnss, pos_true, vel_true, t; rng=rng)
                if g_meas.valid
                    ekf_update_gnss!(ekf, g_meas.pos_n, g_meas.vel_n;
                        R_pos=Diagonal([0.25, 0.25, 0.64]),
                        R_vel=Diagonal([0.0025, 0.0025, 0.0064]))
                end
                b_alt = sample_baro(baro, pos_true; rng=rng)
                ekf_update_baro!(ekf, b_alt; R_baro=0.09)
                m_b = sample_magnetometer(mag, quat_true; rng=rng)
                ekf_update_magnetometer!(ekf, m_b, mag.field_n; R_mag=1e-4 * I(3))
            end

            if isapprox(t, 9.8; atol=dt/2)
                pos_err_outage = norm(ekf.state.pos_n - pos_true)
            end
        end

        final_pos_err = norm(ekf.state.pos_n - pos_true)
        final_vel_err = norm(ekf.state.vel_n - vel_true)
        @test final_pos_err < 1.5
        @test final_vel_err < 0.3
        @test norm(ekf.state.gyro_bias - bg_true) < 0.004
        @test pos_err_outage < 25.0 # bounded INS coasting during 3s GNSS outage
        @test issymmetric(ekf.P)
        @test minimum(eigvals(Symmetric(ekf.P))) > 0.0

        rb = ins_to_rigid_body(ekf.state, _NavVec3(0.0, 0.0, 0.0))
        @test rb isa RigidBodyState{Float64}
    end

    @testset "System Identification (Equation-Error, Output-Error & Frequency Response)" begin
        # 1. Equation-Error Aero SysID on Cessna 172
        c172 = cessna172_benchmark_model()
        rng = MersenneTwister(99)
        atm = isa_atmosphere(1500.0)
        n_samp = 120
        air_seq = Vector{AirData{Float64}}(undef, n_samp)
        omega_seq = Vector{_NavVec3{Float64}}(undef, n_samp)
        ctrl_seq = Vector{ControlDeflections{Float64}}(undef, n_samp)
        F_seq = Vector{_NavVec3{Float64}}(undef, n_samp)
        M_seq = Vector{_NavVec3{Float64}}(undef, n_samp)

        for i in 1:n_samp
            t = 0.05 * i
            V = 55.0 + 3.0 * sin(0.7 * t)
            α = deg2rad(3.0) + deg2rad(4.0) * sin(1.3 * t)
            β = deg2rad(3.5) * cos(1.1 * t)
            v_b = velocity_from_air_angles(V, α, β)
            ad = air_data(v_b, atm)
            om = _NavVec3(0.3 * sin(1.7 * t), 0.25 * cos(1.4 * t), 0.2 * sin(0.9 * t))
            ct = ControlDeflections(0.08 * sin(1.9 * t), -0.05 + 0.07 * cos(1.2 * t), 0.06 * sin(0.8 * t), 0.0, 0.0)
            w = aero_wrench(c172.aero, ad, om, ct; cg=c172.mass.cg)
            air_seq[i] = ad
            omega_seq[i] = om
            ctrl_seq[i] = ct
            F_seq[i] = w.force_b + 0.5 * _NavVec3(randn(rng), randn(rng), randn(rng))
            M_seq[i] = w.moment_b + 0.2 * _NavVec3(randn(rng), randn(rng), randn(rng))
        end

        sysid = estimate_aero_derivatives(c172.aero.geom, air_seq, omega_seq, ctrl_seq, F_seq, M_seq; cg=c172.mass.cg, ridge=1e-8)
        @test sysid.r2.CL > 0.99
        @test sysid.r2.Cm > 0.99
        @test sysid.r2.Cl > 0.99
        @test isapprox(sysid.aero.CLa, c172.aero.CLa; rtol=0.05)
        @test isapprox(sysid.aero.Cmde, c172.aero.Cmde; rtol=0.05)
        @test isapprox(sysid.aero.Clda, c172.aero.Clda; rtol=0.05)

        # 2. Output-Error Nonlinear Parameter Estimation (2nd-order pitch dynamics)
        ts = collect(0.0:0.05:5.0)
        theta_true = [4.5, 0.65, 2.2] # [wn, zeta, dc_gain]
        function sim_second_order(th)
            wn, zeta, k = th[1], th[2], th[3]
            return [k * (1.0 - exp(-zeta * wn * t) * (cos(wn * sqrt(max(1 - zeta^2, 1e-4)) * t))) for t in ts]
        end
        y_obs = sim_second_order(theta_true) .+ 0.01 * randn(rng, length(ts))
        oe = estimate_model_parameters(sim_second_order, [3.0, 0.4, 1.5], y_obs)
        @test oe.converged
        @test isapprox(oe.theta[1], theta_true[1]; rtol=0.05)
        @test isapprox(oe.theta[2], theta_true[2]; rtol=0.08)
        @test isapprox(oe.theta[3], theta_true[3]; rtol=0.02)

        # B5-P1-17: Large initial LM damping lambda0 = 1e8 must not falsely report early convergence
        oe_lam = estimate_model_parameters(th -> [th[1] - 0.0], [1.0], [0.0]; lambda0=1e8, max_iters=80)
        @test abs(oe_lam.theta[1]) < 1e-4
        @test oe_lam.converged

        # 3. Frequency Response Identification (First-order lag: H(s) = 1 / (τ s + 1))
        dt_fr = 0.01
        t_fr = collect(0.0:dt_fr:20.0)
        tau_true = 0.25
        u_fr = [sum(sin(w * t) for w in 0.5:0.5:8.0) for t in t_fr]
        y_fr = zeros(length(t_fr))
        for k in 2:length(t_fr)
            y_fr[k] = y_fr[k - 1] + (dt_fr / tau_true) * (u_fr[k - 1] - y_fr[k - 1])
        end
        w_grid = [1.0, 2.0, 4.0, 6.0]
        fr = estimate_frequency_response(u_fr, y_fr, dt_fr, w_grid)
        # At ω = 1/τ = 4.0 rad/s, |H| ≈ -3.01 dB
        idx4 = findfirst(==(4.0), w_grid)
        @test isapprox(fr.magnitude_db[idx4], -3.01; atol=0.6)
    end
end
