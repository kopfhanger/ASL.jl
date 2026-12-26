using Test
using Random
using LinearAlgebra
using StaticArrays
using ASL

@testset "Medium-Term 1: Online Constrained NMPC & 3D Dubins-RRT*" begin
    @testset "Online Constrained NMPC (Nonlinear Unicycle + Box & State Constraints)" begin
        # Nonlinear unicycle: x = [N, E, psi], u = [V, omega]
        dyn(x, u) = SVector{3}(u[1] * cos(x[3]), u[1] * sin(x[3]), u[2])

        ctrl = NMPCController(
            dyn, 3, 2;
            horizon=10,
            dt=0.1,
            continuous=true,
            Q=Diagonal([4.0, 4.0, 0.5]),
            R=Diagonal([0.05, 0.1]),
            Qf=Diagonal([15.0, 15.0, 2.0]),
            R_du=Diagonal([0.02, 0.05]),
            u_min=[0.0, -1.2],
            u_max=[12.0, 1.2],
            x_min=[-Inf, -5.0, -Inf],
            x_max=[Inf, 5.0, Inf],
            state_penalty=200.0,
            sqp_iters=2,
            qp_iters=60,
        )

        x = [0.0, 0.0, 0.0]
        x_ref = [10.0, 3.0, 0.0]
        u_prev = [5.0, 0.0]

        for _ in 1:45
            res = step_nmpc!(ctrl, x, x_ref; u_prev=u_prev)
            @test all(ctrl.u_min .<= res.u .<= ctrl.u_max)
            @test size(res.X_pred) == (3, 11)
            @test size(res.U_pred) == (2, 10)
            # Propagate plant with RK4
            h = ctrl.dt
            k1 = dyn(x, res.u)
            k2 = dyn(x .+ 0.5 * h .* k1, res.u)
            k3 = dyn(x .+ 0.5 * h .* k2, res.u)
            k4 = dyn(x .+ h .* k3, res.u)
            x = collect(x .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4))
            u_prev = res.u
        end

        @test norm(x[1:2] - x_ref[1:2]) < 0.6
        @test x[2] <= 5.2

        # P0-11: Soft state constraint must pull state toward x_max (5.0), NOT x_ref + x_max (15.0)
        dyn_1d(x, u) = SVector{1}(u[1])
        ctrl_sc = NMPCController(
            dyn_1d, 1, 1;
            horizon=6,
            dt=0.1,
            continuous=true,
            Q=fill(1.0, 1, 1),
            R=fill(0.01, 1, 1),
            Qf=fill(1.0, 1, 1),
            R_du=fill(0.1, 1, 1),
            u_min=[-100.0],
            u_max=[100.0],
            x_min=[-Inf],
            x_max=[5.0],
            state_penalty=1000.0,
            sqp_iters=3,
            qp_iters=120,
        )
        res_sc = step_nmpc!(ctrl_sc, [6.0], [10.0]; u_prev=[0.0])
        @test res_sc.u[1] < 0.0
        @test res_sc.X_pred[1, end] < 5.5

        # Verify NMPCResult.cost includes Q, R, R_du, and soft state penalty terms
        cost_manual = 0.0
        for k in 1:ctrl_sc.horizon
            dx = res_sc.X_pred[1, k + 1] - 10.0
            uk = res_sc.U_pred[1, k]
            up = k == 1 ? 0.0 : res_sc.U_pred[1, k - 1]
            cost_manual += 0.5 * (1.0 * dx^2 + 0.01 * uk^2 + 0.1 * (uk - up)^2)
            if res_sc.X_pred[1, k + 1] > 5.0
                cost_manual += 0.5 * 1000.0 * (res_sc.X_pred[1, k + 1] - 5.0)^2
            end
        end
        @test isapprox(res_sc.cost, cost_manual; atol=1e-10, rtol=1e-10)

        # B5-P0-04: Rejected line search must never overwrite U_seq with exploding candidate
        dyn_exp(x, u) = SVector{1}(x[1]^3 + u[1])
        ctrl_exp = NMPCController(
            dyn_exp, 1, 1;
            horizon=4, dt=0.1, continuous=true,
            Q=fill(1.0, 1, 1), R=fill(1e-4, 1, 1), Qf=fill(1.0, 1, 1),
            u_min=[-100.0], u_max=[100.0], sqp_iters=3, qp_iters=60,
        )
        ctrl_exp.U_warm .= 0.0
        X0_exp = zeros(1, 5)
        ASL._nmpc_rollout!(ctrl_exp, X0_exp, [1.2], ctrl_exp.U_warm)
        cost_init = ASL._nmpc_eval_cost(ctrl_exp, X0_exp, ctrl_exp.U_warm, zeros(1, 5), [0.0])
        res_exp = step_nmpc!(ctrl_exp, [1.2], [0.0]; u_prev=[0.0])
        @test isfinite(res_exp.cost)
        @test res_exp.cost <= cost_init + 1e-9

        # B5-P0-05: One-sided soft state constraints (no feasible-region blindness, no boundary pinning)
        ctrl_soft1 = NMPCController(
            dyn_1d, 1, 1;
            horizon=6, dt=0.1, continuous=true,
            Q=fill(1.0, 1, 1), R=fill(0.01, 1, 1), Qf=fill(1.0, 1, 1),
            u_min=[-100.0], u_max=[100.0], x_min=[-Inf], x_max=[1.0],
            state_penalty=1000.0, sqp_iters=2, qp_iters=150,
        )
        res_s1 = step_nmpc!(ctrl_soft1, [0.0], [2.0]; u_prev=[0.0])
        @test maximum(res_s1.X_pred) <= 1.05

        ctrl_soft2 = NMPCController(
            dyn_1d, 1, 1;
            horizon=6, dt=0.1, continuous=true,
            Q=fill(1.0, 1, 1), R=fill(0.01, 1, 1), Qf=fill(1.0, 1, 1),
            u_min=[-100.0], u_max=[100.0], x_min=[-Inf], x_max=[1.0],
            state_penalty=1000.0, sqp_iters=1, qp_iters=150,
        )
        res_s2 = step_nmpc!(ctrl_soft2, [1.5], [0.0]; u_prev=[0.0])
        @test res_s2.X_pred[1, end] < 0.5

        # B5-P1-07: Ill-conditioned Hessian diagonal preconditioning & KKT stop
        H_ill = diagm([1e8, 0.5])
        g_ill = -H_ill * [1.0, 1.0]
        z_ill = ASL._solve_box_qp(H_ill, g_ill, [-10.0, -10.0], [10.0, 10.0], [0.0, 0.0]; max_iters=80)
        @test isapprox(z_ill, [1.0, 1.0]; atol=1e-4)

        # Batch 5D: Narrow box with ill-conditioned Hessian reaches constrained optimum
        z_nb = ASL._solve_box_qp(H_ill, g_ill, [-0.5, -0.5], [0.5, 0.5], [0.0, 0.0]; max_iters=80)
        @test isapprox(z_nb, [0.5, 0.5]; atol=1e-4)

        # Batch 5D: _solve_box_qp_soft diagonal Jacobi preconditioning handles Q=diag(1e6, 1.0)
        H_sill = diagm([1e6, 1.0])
        g_sill = -H_sill * [0.8, 0.8]
        z_sill = ASL._solve_box_qp_soft(
            H_sill, g_sill, Matrix{Float64}(I, 2, 2), zeros(2),
            [-Inf, -Inf], [1.0, 0.5], 1e3, [-5.0, -5.0], [5.0, 5.0], [0.0, 0.0]; max_iters=120,
        )
        @test isapprox(z_sill[1], 0.8; atol=1e-3)
        @test 0.45 < z_sill[2] < 0.55

        # Batch 5D: Poisoned U_warm (NaN) self-heals cleanly
        ctrl_soft1.U_warm .= NaN
        res_heal = step_nmpc!(ctrl_soft1, [0.0], [1.0]; u_prev=[0.0])
        @test isfinite(res_heal.cost) && all(isfinite, res_heal.u) && all(isfinite, ctrl_soft1.U_warm)

        # Batch 5E: End-to-end step_nmpc! with ill-conditioned Q=Qf=diag(1e6, 1.0) & soft state bound
        dyn_2d_int(x, u) = SVector{2}(u[1], u[2])
        ctrl_s2e = NMPCController(
            dyn_2d_int, 2, 2;
            horizon=6, dt=0.1, continuous=true,
            Q=diagm([1e6, 1.0]), Qf=diagm([1e6, 1.0]), R=1e-2 * Matrix{Float64}(I, 2, 2),
            u_min=[-10.0, -10.0], u_max=[10.0, 10.0],
            x_min=[-Inf, -Inf], x_max=[10.0, 1.0],
            state_penalty=1e3, sqp_iters=2, qp_iters=80,
        )
        res_s2e = step_nmpc!(ctrl_s2e, [0.0, 0.0], [1.0, 2.0]; u_prev=[0.0, 0.0])
        @test isapprox(res_s2e.X_pred[1, end], 1.0; atol=5e-2)
        @test 0.85 < res_s2e.X_pred[2, end] < 1.15
        @test isfinite(res_s2e.cost) && res_s2e.cost > 0.0
    end

    @testset "3D Dubins Airplane (Helical Climb & Descent)" begin
        p0 = ASL.Vec3(0.0, 0.0, -100.0)
        p1 = ASL.Vec3(300.0, 100.0, -120.0)
        γ_max = deg2rad(15.0)
        path_flat = plan_dubins_airplane(p0, 0.0, p1, 0.3, 50.0, γ_max)
        @test path_flat.loiter_turns == 0
        @test abs(path_flat.gamma) <= γ_max + 1e-12
        @test isapprox(sample_dubins_airplane(path_flat, 0.0).pos_n, p0; atol=1e-6)
        @test isapprox(sample_dubins_airplane(path_flat, path_flat.total_length_3d).pos_n, p1; atol=1e-6)

        # Steep climb requiring helical loiter turns
        p1_high = ASL.Vec3(150.0, 0.0, -400.0) # +300 m climb over ~150 m horizontal
        path_helix = plan_dubins_airplane(p0, 0.0, p1_high, 0.0, 40.0, γ_max)
        @test path_helix.loiter_turns >= 1
        @test abs(path_helix.gamma) <= γ_max + 1e-12
        @test isapprox(sample_dubins_airplane(path_helix, 0.0).pos_n, p0; atol=1e-6)
        @test isapprox(sample_dubins_airplane(path_helix, path_helix.total_length_3d).pos_n, p1_high; atol=1e-6)
    end

    @testset "3D Dubins-RRT* Obstacle-Avoidance Replanner" begin
        p_start = ASL.Vec3(0.0, 0.0, -200.0)
        p_goal = ASL.Vec3(600.0, 0.0, -220.0)
        obstacles = [
            SphericalObstacle(ASL.Vec3(250.0, 0.0, -210.0), 80.0; margin=15.0),
            SphericalObstacle(ASL.Vec3(430.0, 40.0, -215.0), 70.0; margin=15.0),
        ]
        res = plan_dubins_rrt_star(
            p_start, 0.0, p_goal, 0.0, obstacles;
            bounds=((-100.0, 700.0), (-350.0, 350.0), (-300.0, -100.0)),
            turn_radius=40.0,
            max_climb_angle=deg2rad(20.0),
            max_iters=450,
            step_len=140.0,
            rewire_radius=260.0,
            goal_bias=0.25,
            check_ds=10.0,
            rng=MersenneTwister(42),
        )
        @test res.solved
        @test length(res.segments) >= 2
        @test isapprox(res.waypoints[1], p_start; atol=1e-6)
        @test isapprox(res.waypoints[end], p_goal; atol=1e-6)
        @test res.total_length > norm(p_goal - p_start)

        # Verify every sampled point along every segment clears all obstacles
        for seg in res.segments
            for s in range(0.0, seg.total_length_3d; length=25)
                pt = sample_dubins_airplane(seg, s).pos_n
                for obs in obstacles
                    @test norm(pt - obs.center) > obs.radius + obs.margin - 1e-6
                end
            end
        end

        # P1-05: Multi-seed consistency of total_length, no duplicate goal nodes, and climb angle bound
        γ_lim = deg2rad(20.0)
        n_solved = 0
        for seed in 1:10
            r_s = plan_dubins_rrt_star(
                p_start, 0.0, p_goal, 0.0, obstacles;
                bounds=((-100.0, 700.0), (-350.0, 350.0), (-300.0, -100.0)),
                turn_radius=40.0,
                max_climb_angle=γ_lim,
                max_iters=350,
                step_len=140.0,
                rewire_radius=260.0,
                goal_bias=0.25,
                check_ds=10.0,
                rng=MersenneTwister(seed),
            )
            if r_s.solved
                n_solved += 1
                seg_sum = sum(s.total_length_3d for s in r_s.segments)
                @test isapprox(r_s.total_length, seg_sum; atol=1e-9, rtol=1e-9)
                # B5-P1-08: Terminal heading must match goal heading
                dpsi = abs(atan(sin(r_s.headings[end] - 0.0), cos(r_s.headings[end] - 0.0)))
                @test dpsi < 1e-2
                for s in r_s.segments
                    @test s.total_length_3d > 1e-6
                    @test abs(s.gamma) <= γ_lim + 1e-12
                end
            end
        end
        @test n_solved >= 5
        # B5-P1-08: Non-zero goal heading pi/2
        r_nz = plan_dubins_rrt_star(
            p_start, 0.0, p_goal, π / 2, obstacles;
            bounds=((-100.0, 700.0), (-350.0, 350.0), (-300.0, -100.0)),
            turn_radius=40.0, max_climb_angle=γ_lim, max_iters=450,
            step_len=140.0, rewire_radius=260.0, goal_bias=0.25,
            check_ds=10.0, rng=MersenneTwister(7),
        )
        if r_nz.solved
            @test abs(atan(sin(r_nz.headings[end] - π / 2), cos(r_nz.headings[end] - π / 2))) < 1e-2
            @test isapprox(r_nz.total_length, sum(s.total_length_3d for s in r_nz.segments); atol=1e-9, rtol=1e-9)
        end
        @test_throws ArgumentError plan_dubins_rrt_star(p_start, 0.0, p_goal, 0.0, obstacles; max_iters=0)
        @test_throws ArgumentError plan_dubins_rrt_star(p_start, 0.0, p_goal, 0.0, obstacles; step_len=0.0)
        @test_throws ArgumentError plan_dubins_rrt_star(p_start, 0.0, p_goal, 0.0, obstacles; goal_bias=1.5)
        @test_throws ArgumentError plan_dubins_rrt_star(p_start, 0.0, p_goal, 0.0, obstacles; bounds=((100.0, 0.0), (-1.0, 1.0), (-10.0, -1.0)))
    end
end
