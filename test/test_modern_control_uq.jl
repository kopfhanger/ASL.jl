using Test
using LinearAlgebra
using Random
using Statistics
using StaticArrays
using OrdinaryDiffEqTsit5
using ASL

function _make_m7_aircraft()
    mass = MassProperties(1200.0, 1285.0, 1825.0, 2667.0)
    geom = AeroGeometry(S=16.2, b=11.0, c_bar=1.5)
    aero = LinearAeroModel(
        geom;
        CL0=0.28, CLa=4.8, CLq=3.9, CLde=0.35,
        CD0=0.028, k_ind=0.055,
        CYb=-0.39, CYp=-0.075, CYr=0.21, CYdr=0.19,
        Clb=-0.092, Clp=-0.48, Clr=0.08, Clda=0.23, Cldr=0.015,
        Cm0=0.04, Cma=-0.61, Cmq=-12.4, Cmde=-1.12,
        Cnb=0.065, Cnp=-0.028, Cnr=-0.099, Cnda=-0.021, Cndr=-0.066,
    )
    eng = SimpleJetEngine(T_max_sl=4500.0, n_rho=0.7, k_mach=0.05)
    return AircraftModel(mass, aero, eng)
end

@testset "M7 Modern Control, Advanced Guidance, UQ & Trajectory Opt" begin
    ac = _make_m7_aircraft()

    @testset "LQR & LQG Synthesis on Linearized Longitudinal Plant" begin
        tr = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)
        lin = linearize_aircraft(ac, tr)

        Q = Diagonal([1.0, 1.0, 10.0, 40.0])
        R = Diagonal([5.0, 2.0])
        K = lqr_gain(lin.A_lon, lin.B_lon, Q, R)
        @test size(K) == (2, 4)

        # Closed-loop LQR poles must all be strictly in the left half-plane
        cl_eigs = eigvals(lin.A_lon - lin.B_lon * K)
        @test all(λ -> real(λ) < 0.0, cl_eigs)

        # LQG with partial output y = [q, theta]
        C_obs = [0.0 0.0 1.0 0.0; 0.0 0.0 0.0 1.0]
        W = Matrix(0.5 * I, 4, 4)
        V = Matrix(0.005 * I, 2, 2)
        lqg = lqg_controller(lin.A_lon, lin.B_lon, C_obs, Q, R, W, V)
        @test size(lqg.L) == (4, 2)
        @test all(λ -> real(λ) < 0.0, eigvals(lqg.A - lqg.L * lqg.C))

        # Discrete LQG simulation drives initial pitch perturbation to zero
        x = [0.0, 0.0, 0.0, 0.15]
        x_hat = zeros(4)
        dt = 0.02
        for _ in 1:1000
            y = C_obs * x
            step_res = step_lqg(lqg, x_hat, y, dt)
            u = step_res.u
            x_hat = step_res.x_hat
            x = x + dt * (lin.A_lon * x + lin.B_lon * u)
        end
        @test norm(x) < 1e-2
        @test norm(x - x_hat) < 1e-2

        # B5-P1-12: step_lqg preserves ForwardDiff.Dual on dt and validates dt >= 0 and ref lengths
        d_lqg = ASL.ForwardDiff.derivative(h -> step_lqg(lqg, [0.1, 0.0, 0.0, 0.0], [0.0, 0.0], h).x_hat[1], 0.01)
        @test isfinite(d_lqg)
        @test_throws ArgumentError step_lqg(lqg, x_hat, zeros(2), -0.01)
        @test_throws DimensionMismatch step_lqg(lqg, x_hat, zeros(2), 0.01; x_ref=zeros(2))
        @test_throws DimensionMismatch step_lqg(lqg, x_hat, zeros(2), 0.01; u_ref=zeros(5))
    end

    @testset "Nonlinear Dynamic Inversion (NDI)" begin
        tr = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)
        ndi = NDIController(k_omega=Vec3(6.0, 5.0, 4.0))
        ω_cmd = Vec3(0.3, 0.2, -0.1)

        ctrl = ndi_rate_control(ndi, ac, tr.state, ω_cmd; throttle=tr.throttle)
        # Verify achieved angular acceleration matches desired K_ω * (ω_cmd - ω)
        du = aircraft_rhs(tr.u, ac, ctrl, tr.throttle)
        ω_dot_achieved = Vec3(du[11], du[12], du[13])
        ω_dot_expected = Vec3(
            ndi.k_omega[1] * (ω_cmd[1] - tr.state.omega_b[1]),
            ndi.k_omega[2] * (ω_cmd[2] - tr.state.omega_b[2]),
            ndi.k_omega[3] * (ω_cmd[3] - tr.state.omega_b[3]),
        )
        @test isapprox(ω_dot_achieved, ω_dot_expected; atol=1e-4)

        # Batch 5D: Real ndi_rate_control tests (anisotropic, dead channel reg=0, ultra-low qbar)
        aero_aniso = LinearAeroModel(
            ac.aero.geom;
            CL0=0.2, CLa=4.8, CLq=3.5, CLde=0.35, CD0=0.03, k_ind=0.05,
            Clp=-0.4, Clda=2.0,
            Cma=-0.6, Cmq=-10.0, Cmde=-20.0,
            Cnb=0.05, Cnr=-0.1, Cndr=-0.02,
        )
        ac_aniso = AircraftModel(ac.mass, aero_aniso, ac.propulsion)
        tr_aniso = trim_aircraft(ac_aniso; airspeed=60.0, altitude=1000.0)
        ndi_aniso = NDIController(k_omega=Vec3(2.0, 2.0, 2.0), u_min=Vec3(-10.0, -10.0, -10.0), u_max=Vec3(10.0, 10.0, 10.0), reg=1e-6)
        ω_cmd_a = Vec3(0.05, 0.05, -0.05)
        ctrl_a = ndi_rate_control(ndi_aniso, ac_aniso, tr_aniso.state, ω_cmd_a; throttle=tr_aniso.throttle)
        du_a = aircraft_rhs(tr_aniso.u, ac_aniso, ctrl_a, tr_aniso.throttle)
        ω_dot_exp_a = Vec3(
            ndi_aniso.k_omega[1] * (ω_cmd_a[1] - tr_aniso.state.omega_b[1]),
            ndi_aniso.k_omega[2] * (ω_cmd_a[2] - tr_aniso.state.omega_b[2]),
            ndi_aniso.k_omega[3] * (ω_cmd_a[3] - tr_aniso.state.omega_b[3]),
        )
        @test isapprox(Vec3(du_a[11], du_a[12], du_a[13]), ω_dot_exp_a; rtol=1e-3, atol=1e-4)

        # Dead rudder channel with reg=0 must stay finite (no NaN)
        aero_dead = LinearAeroModel(
            ac.aero.geom;
            CL0=0.2, CLa=4.8, CD0=0.03, k_ind=0.05,
            Clda=0.25, Cmde=-1.0, Cldr=0.0, Cndr=0.0,
        )
        ac_dead = AircraftModel(ac.mass, aero_dead, ac.propulsion)
        ndi_zreg = NDIController(k_omega=Vec3(2.0, 2.0, 2.0), reg=0.0)
        ctrl_dead = ndi_rate_control(ndi_zreg, ac_dead, tr.state, Vec3(0.1, 0.05, 0.1); throttle=tr.throttle)
        @test isfinite(ctrl_dead.aileron) && isfinite(ctrl_dead.elevator) && isfinite(ctrl_dead.rudder)

        # Ultra-low dynamic pressure must not peg controls to ±0.45
        s_loq = RigidBodyState(pos_n=Vec3(0.0, 0.0, -1000.0), vel_b=Vec3(1e-5, 0.0, 0.0))
        ctrl_loq = ndi_rate_control(ndi, ac, s_loq, Vec3(0.1, 0.1, 0.1))
        @test abs(ctrl_loq.aileron) < 0.45 && abs(ctrl_loq.elevator) < 0.45 && abs(ctrl_loq.rudder) < 0.45

        @test_throws ArgumentError NDIController(k_omega=Vec3(0.0, 1.0, 1.0))
        @test_throws ArgumentError NDIController(reg=-1.0)
        @test_throws DimensionMismatch NDIController(k_omega=[1.0, 2.0])
    end

    @testset "Sliding Mode Control (SMC)" begin
        smc = SlidingModeController(lambda=3.0, k_sw=2.0, k_p=1.0, phi=0.05, u_min=-5.0, u_max=5.0)
        assert_zero_alloc((c, e, ed) -> sliding_mode_control(c, e, ed), smc, 0.2, -0.1)

        # Simulate disturbed double integrator ẍ = u + d(t), d(t) = 0.5 sin(t)
        x, v = 1.0, 0.0
        dt = 0.005
        for k in 1:1000
            t = k * dt
            u = sliding_mode_control(smc, x, v)
            a = u + 0.5 * sin(t)
            v += dt * a
            x += dt * v
        end
        @test abs(x) < 0.02
        @test abs(v) < 0.05
    end

    @testset "SO(3) Geometric Attitude Control" begin
        v = Vec3(0.2, -0.5, 0.7)
        @test isapprox(vee_so3(hat_so3(v)), v; atol=1e-14)

        mass = MassProperties(10.0, 0.8, 1.2, 1.5)
        gctrl = GeometricAttitudeController(k_R=15.0, k_omega=8.0)

        # Large-angle attitude tracking (120 deg roll + 40 deg pitch -> level)
        e0 = EulerAngles(deg2rad(120.0), deg2rad(40.0), deg2rad(-30.0))
        R_d = Mat3{Float64}(I)
        s = RigidBodyState(euler=e0, omega_b=Vec3(0.5, -0.3, 0.2))
        u_cur = pack_state(s)

        assert_zero_alloc(
            (c, R, w, Rd, m) -> geometric_attitude_control(c, R, w, Rd, m).moment_b,
            gctrl, dcm_n_from_b(e0), s.omega_b, R_d, mass,
        )

        # Integrate rigid-body attitude under geometric torque
        rhs_geo!(du, u, p, t) = begin
            st = unpack_state(SVector{13}(u))
            R_nb = ASL._dcm_n_from_b_quat(st.quat)
            res = geometric_attitude_control(gctrl, R_nb, st.omega_b, R_d, mass)
            ds = rigid_body_rhs(st, Vec3(0.0, 0.0, 0.0), res.moment_b, mass; g=0.0)
            du .= pack_state(ds)
        end
        prob = ODEProblem(rhs_geo!, collect(u_cur), (0.0, 5.0))
        sol = solve(prob, Tsit5(); reltol=1e-7, abstol=1e-9)
        s_end = unpack_state(SVector{13}(sol.u[end]))
        R_end = ASL._dcm_n_from_b_quat(s_end.quat)
        psi_end = 0.5 * (3.0 - tr(transpose(R_d) * R_end))
        @test psi_end < 1e-4
        @test norm(s_end.omega_b) < 1e-3

        # B5-P0-03: Anisotropic k_R = [1, 10, 100] must conserve energy with zero/tiny damping and decay with positive damping
        kR_aniso = Vec3(1.0, 10.0, 100.0)
        mass_id = MassProperties(1.0, 1.0, 1.0, 1.0)
        e_init = EulerAngles(deg2rad(150.0), 0.0, 0.0)
        w_init = Vec3(3.0, 3.0, 3.0)
        s_a0 = RigidBodyState(euler=e_init, omega_b=w_init)
        gctrl_cons = GeometricAttitudeController(k_R=kR_aniso, k_omega=1e-12)
        energy_fn(st, gc) = begin
            R_nb = ASL._dcm_n_from_b_quat(st.quat)
            res = geometric_attitude_control(gc, R_nb, st.omega_b, R_d, mass_id)
            0.5 * dot(st.omega_b, mass_id.inertia * st.omega_b) + res.psi_error
        end
        E0 = energy_fn(s_a0, gctrl_cons)
        rhs_cons!(du, u, p, t) = begin
            st = unpack_state(SVector{13}(u))
            R_nb = ASL._dcm_n_from_b_quat(st.quat)
            res = geometric_attitude_control(gctrl_cons, R_nb, st.omega_b, R_d, mass_id)
            ds = rigid_body_rhs(st, Vec3(0.0, 0.0, 0.0), res.moment_b, mass_id; g=0.0)
            du .= pack_state(ds)
        end
        sol_cons = solve(ODEProblem(rhs_cons!, collect(pack_state(s_a0)), (0.0, 2.0)), Tsit5(); reltol=1e-9, abstol=1e-11)
        E_vals = [energy_fn(unpack_state(SVector{13}(u)), gctrl_cons) for u in sol_cons.u]
        @test maximum(abs.(E_vals .- E0)) / E0 < 1e-4

        gctrl_damp = GeometricAttitudeController(k_R=kR_aniso, k_omega=0.5)
        E0_d = energy_fn(s_a0, gctrl_damp)
        rhs_damp!(du, u, p, t) = begin
            st = unpack_state(SVector{13}(u))
            R_nb = ASL._dcm_n_from_b_quat(st.quat)
            res = geometric_attitude_control(gctrl_damp, R_nb, st.omega_b, R_d, mass_id)
            ds = rigid_body_rhs(st, Vec3(0.0, 0.0, 0.0), res.moment_b, mass_id; g=0.0)
            du .= pack_state(ds)
        end
        sol_damp = solve(ODEProblem(rhs_damp!, collect(pack_state(s_a0)), (0.0, 8.0)), Tsit5(); reltol=1e-8, abstol=1e-10)
        E_damp_vals = [energy_fn(unpack_state(SVector{13}(u)), gctrl_damp) for u in sol_damp.u]
        @test all(d -> d <= 1e-6, diff(E_damp_vals))
        @test E_damp_vals[end] < E0_d * 0.1
    end

    @testset "Advanced Guidance (APN & ZEM)" begin
        r_rel = Vec3(1000.0, 50.0, -20.0)
        v_rel = Vec3(-200.0, 10.0, 0.0)
        a_t = Vec3(0.0, 20.0, 0.0)

        a_pn = proportional_navigation_accel(r_rel, v_rel; N=4.0)
        a_apn = augmented_pn_accel(r_rel, v_rel, a_t; N=4.0)
        @test norm(a_apn - a_pn) > 30.0 # includes (N/2) * a_{t,perp} ≈ 40 m/s²
        assert_zero_alloc((r, v, at) -> augmented_pn_accel(r, v, at; N=4.0), r_rel, v_rel, a_t)

        a_zem = zero_effort_miss_guidance(r_rel, v_rel, 5.0; a_target=a_t, N=3.0)
        @test isfinite(norm(a_zem))
        assert_zero_alloc((r, v, tg) -> zero_effort_miss_guidance(r, v, tg), r_rel, v_rel, 5.0)
        # Batch 5D: Receding target (v_c <= 0) returns zero acceleration for APN
        a_apn_rec = augmented_pn_accel(r_rel, -v_rel, a_t; N=4.0)
        @test a_apn_rec == Vec3(0.0, 0.0, 0.0)
        @test_throws ArgumentError proportional_navigation_accel(r_rel, v_rel; N=0.0)
        @test_throws ArgumentError augmented_pn_accel(r_rel, v_rel, a_t; N=-1.0)
        @test_throws ArgumentError zero_effort_miss_guidance(r_rel, v_rel, -1.0)
    end

    @testset "Monte Carlo EnsembleProblem, CEP & Sobol Sensitivity" begin
        # 1. Analytical CEP test on isotropic Gaussian N(0, σ²I): CEP50 ≈ 1.1774 σ
        rng = Xoshiro(123)
        σ = 10.0
        dx = σ .* randn(rng, 4000)
        dy = σ .* randn(rng, 4000)
        cep = cep_statistics(dx, dy)
        @test isapprox(cep.cep50, 1.17741 * σ; rtol=0.05)
        @test cep.r95 > cep.r90 > cep.cep50
        @test isapprox(cep.cep50_analytic, 1.1774 * σ; rtol=0.05)

        # 2. EnsembleProblem Monte Carlo ballistic dispersion
        ballistic_rhs!(du, u, p, t) = begin
            cd_m = p[1]
            vx, vy, vz = u[4], u[5], u[6]
            v = hypot(vx, vy, vz)
            du[1] = vx; du[2] = vy; du[3] = vz
            du[4] = -cd_m * v * vx
            du[5] = -cd_m * v * vy
            du[6] = -cd_m * v * vz + G0
        end
        base_prob = ODEProblem(ballistic_rhs!, [0.0, 0.0, -500.0, 100.0, 0.0, 0.0], (0.0, 10.0), [1e-4])
        mc_rng = Xoshiro(7)
        perturbs = [(100.0 + 2.0 * randn(mc_rng), 1.5 * randn(mc_rng), 1e-4 * (1 + 0.1 * randn(mc_rng))) for _ in 1:40]
        prob_func = (prob, i, repeat) -> begin
            vx0, vy0, cd = perturbs[i]
            remake(prob; u0=[0.0, 0.0, -500.0, vx0, vy0, 0.0], p=[cd])
        end
        mc = run_monte_carlo(base_prob, prob_func, (sol, i) -> (sol.u[end][1], sol.u[end][2]);
            trajectories=40, ensemble_alg=EnsembleSerial())
        @test mc.trajectories == 40
        @test length(mc.outputs) == 40
        cep_mc = cep_statistics([o[1] for o in mc.outputs], [o[2] for o in mc.outputs];
            target=(mean(o[1] for o in mc.outputs), mean(o[2] for o in mc.outputs)))
        @test cep_mc.cep50 > 0.0

        # P0-09: Verify run_monte_carlo docstring, thread-safe safetycopy=true, and deterministic seed
        @test Base.Docs.hasdoc(ASL, :run_monte_carlo)
        u0_orig = copy(base_prob.u0)
        p_orig = copy(base_prob.p)
        mut_prob_func = (prob, i, repeat, rng) -> begin
            prob.u0[4] = 100.0 + 2.0 * randn(rng)
            prob.p[1] = 1e-4 * (1.0 + 0.05 * randn(rng))
            return prob
        end
        mc_a = run_monte_carlo(base_prob, mut_prob_func, (sol, i) -> sol.u[end][1];
            trajectories=16, seed=2026)
        mc_b = run_monte_carlo(base_prob, mut_prob_func, (sol, i) -> sol.u[end][1];
            trajectories=16, seed=2026)
        @test base_prob.u0 == u0_orig
        @test base_prob.p == p_orig
        @test mc_a.outputs == mc_b.outputs

        # 3. Sobol sensitivity on additive function y = 3 x1 + 1 x2 + 0.1 x3 on [0,1]^3
        # Exact first-order & total indices: S1 = [9, 1, 0.01] / 10.01 ≈ [0.8991, 0.0999, 0.001]
        sob = sobol_sensitivity(
            x -> 3.0 * x[1] + 1.0 * x[2] + 0.1 * x[3],
            [(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)];
            n_samples=1024, param_names=[:p1, :p2, :p3], threaded=false,
        )
        @test isapprox(sob.S1[1], 0.8991; atol=0.06)
        @test isapprox(sob.S1[2], 0.0999; atol=0.05)
        @test sob.ST[1] > sob.ST[2] > sob.ST[3]
        @test sob.ST[3] < 0.02
    end

    @testset "Direct-Collocation Trajectory Optimization (Energy & Obstacle Avoidance)" begin
        # 2D double-integrator point-mass UAV navigating around a circular obstacle
        dyn2d(x, u, t) = SVector(x[3], x[4], u[1], u[2])
        obs = [SphericalObstacle([5.0, 0.2], 1.5; margin=0.2)]
        prob = TrajectoryOptProblem(
            dynamics=dyn2d,
            x0=[0.0, 0.0, 0.0, 0.0],
            xf=[10.0, 0.0, 0.0, 0.0],
            u_min=[-5.0, -5.0],
            u_max=[5.0, 5.0],
            n_nodes=17,
            tf=6.0,
            obstacles=obs,
            pos_indices=(1, 2),
        )
        res = solve_trajectory_opt(prob; n_outer=5, inner_iters=120)
        @test res.converged
        @test res.defect_norm < 1e-2
        @test res.terminal_error < 5e-2
        @test res.min_obstacle_clearance >= -1e-2
        # Trajectory must detour laterally around the obstacle at (5.0, 0.2)
        @test maximum(abs, res.states[2, :]) > 1.2

        # B5-P1-18: Grazing obstacle (margin = 0.0) completes cleanly with non-negative clearance
        obs_graze = [SphericalObstacle([5.0, 0.1], 1.2; margin=0.0)]
        prob_g = TrajectoryOptProblem(
            dynamics=dyn2d, x0=[0.0, 0.0, 0.0, 0.0], xf=[10.0, 0.0, 0.0, 0.0],
            u_min=[-5.0, -5.0], u_max=[5.0, 5.0], n_nodes=17, tf=6.0,
            obstacles=obs_graze, pos_indices=(1, 2),
        )
        res_g = solve_trajectory_opt(prob_g; n_outer=5, inner_iters=120)
        @test res_g.min_obstacle_clearance >= -1e-2
    end
end
