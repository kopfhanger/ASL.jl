using Test
using LinearAlgebra
using StaticArrays
using ForwardDiff
using OrdinaryDiffEqTsit5
using ASL
const _Vec3 = ASL.Vec3

@testset "Track 1 & Track 4: Nonlinear Table Aero, Ballistics/Multirotor & Golden Tests" begin
    @testset "TableAeroModel & F-16 Nonlinear Table Benchmark" begin
        f16_nl = f16_nonlinear_table_model()
        @test f16_nl.aero isa TableAeroModel

        atm = isa_atmosphere(3000.0)
        v_air_b = _Vec3(180.0, 2.0, 8.0)
        air = air_data(v_air_b, atm)
        omega_b = _Vec3(0.05, -0.02, 0.01)
        ctrl = ControlDeflections(0.02, -0.05, 0.01, 0.0, 0.0)

        assert_zero_alloc(
            (a, ad, w, c, cg) -> aero_wrench(a, ad, w, c; cg=cg),
            f16_nl.aero, air, omega_b, ctrl, f16_nl.mass.cg,
        )

        # P0-03: Verify CY_table evaluates on beta, not alpha
        z_ctrl = ControlDeflections()
        z_omega = _Vec3(0.0, 0.0, 0.0)
        V_t = 150.0
        α_10 = deg2rad(10.0)
        air_a10_b0 = air_data(_Vec3(V_t * cos(α_10), 0.0, V_t * sin(α_10)), atm)
        w_a10_b0 = aero_wrench(f16_nl.aero, air_a10_b0, z_omega, z_ctrl; cg=f16_nl.mass.cg)
        @test abs(w_a10_b0.force_b[2]) < 1e-9

        β_5 = deg2rad(5.0)
        air_a0_b5 = air_data(_Vec3(V_t * cos(β_5), V_t * sin(β_5), 0.0), atm)
        w_a0_b5 = aero_wrench(f16_nl.aero, air_a0_b5, z_omega, z_ctrl; cg=f16_nl.mass.cg)
        F_w_b5 = transpose(dcm_b_from_w(air_a0_b5.alpha, air_a0_b5.beta)) * w_a0_b5.force_b
        expected_Fy = f16_nl.aero.CY_table(β_5) * air_a0_b5.qbar * f16_nl.aero.geom.S
        @test isapprox(F_w_b5[2], expected_Fy; rtol=1e-12)
        @test abs(expected_Fy) > 1000.0

        # ForwardDiff compatibility through 1D/2D/3D LookupTables
        f_aero_x = x -> begin
            va = _Vec3(x[1], x[2], x[3])
            ad = air_data(va, atm)
            w = aero_wrench(f16_nl.aero, ad, omega_b, ctrl; cg=f16_nl.mass.cg)
            vcat(w.force_b, w.moment_b)
        end
        x0 = [180.0, 2.0, 8.0]
        J_ad = ForwardDiff.jacobian(f_aero_x, x0)
        eps = 1e-6
        J_fd = zeros(6, 3)
        for j in 1:3
            dx = zeros(3)
            dx[j] = eps
            J_fd[:, j] = (f_aero_x(x0 .+ dx) - f_aero_x(x0 .- dx)) / (2eps)
        end
        @test isapprox(J_ad, J_fd; rtol=1e-5, atol=1e-5)

        # Trim & Linearize nonlinear F-16
        trim_res = trim_aircraft(f16_nl, TrimCondition(airspeed=180.0, altitude=3000.0))
        @test trim_res.converged
        @test trim_res.residual_norm < 1e-6

        lin = linearize_aircraft(f16_nl, trim_res.state, trim_res.controls, trim_res.throttle)
        modes = analyze_modes(lin)
        @test length(modes.all_modes) >= 4
        @test all(isfinite, real.(eigvals(lin.A)))
    end

    @testset "ProjectileModel, TVC & Multirotor" begin
        machs = [0.2, 0.8, 1.2, 2.0]
        cd_tbl = LookupTable((machs,), [0.15, 0.22, 0.38, 0.30]; axis_names=("mach",))
        cla_tbl = LookupTable((machs,), [1.8, 2.1, 2.4, 2.0]; axis_names=("mach",))
        cma_tbl = LookupTable((machs,), [2.5, 2.8, 2.4, 2.0]; axis_names=("mach",))

        mp_proj = MassProperties(43.5, 0.145, 1.85, 1.85)
        proj = ProjectileModel(mp_proj, 0.155; CD_table=cd_tbl, CL_alpha_table=cla_tbl, CM_alpha_table=cma_tbl)

        s0 = RigidBodyState(;
            pos_n=_Vec3(0.0, 0.0, -100.0),
            vel_b=_Vec3(450.0, 0.0, -5.0),
            euler=EulerAngles(0.0, 0.35, 0.0),
            omega_b=_Vec3(1200.0, 0.0, 0.0),
        )
        u0 = pack_state(s0)
        assert_zero_alloc(projectile_rhs, u0, proj)

        # P0-06: Overturning/restoring moment sign verification
        atm0 = isa_atmosphere(0.0)
        v_pos_alpha = _Vec3(500.0, 0.0, 25.0) # w > 0 => positive alpha
        w_ov = projectile_wrench(proj, air_data(v_pos_alpha, atm0), v_pos_alpha, _Vec3(0.0, 0.0, 0.0))
        @test w_ov.moment_b[2] > 0.0 # CMa > 0 overturning pitch-up moment
        cma_stab_tbl = LookupTable((machs,), [-2.5, -2.8, -2.4, -2.0]; axis_names=("mach",))
        proj_stab = ProjectileModel(mp_proj, 0.155; CD_table=cd_tbl, CL_alpha_table=cla_tbl, CM_alpha_table=cma_stab_tbl)
        w_st_a = projectile_wrench(proj_stab, air_data(v_pos_alpha, atm0), v_pos_alpha, _Vec3(0.0, 0.0, 0.0))
        @test w_st_a.moment_b[2] < 0.0 # CMa < 0 restoring pitch-down moment for w > 0
        v_pos_beta = _Vec3(500.0, 25.0, 0.0) # v > 0 => positive beta
        w_st_b = projectile_wrench(proj_stab, air_data(v_pos_beta, atm0), v_pos_beta, _Vec3(0.0, 0.0, 0.0))
        @test w_st_b.moment_b[3] > 0.0 # CMa < 0 weathercock restoring yaw-right moment for v > 0

        # B5-P1-01: At alpha=15 deg, lift must be strictly orthogonal to v_hat and no +CLa*sin^2(alpha) drag double-count
        α15 = deg2rad(15.0)
        v15 = _Vec3(500.0 * cos(α15), 0.0, 500.0 * sin(α15))
        ad15 = air_data(v15, atm0)
        w15 = projectile_wrench(proj, ad15, v15, _Vec3(0.0, 0.0, 0.0))
        v_hat15 = v15 / norm(v15)
        qS15 = ad15.qbar * proj.S_ref
        CD_eff = -dot(w15.force_b, v_hat15) / qS15
        CD_expected = proj.CD_table(ad15.mach) + proj.CD_alpha2 * sin(α15)^2
        @test isapprox(CD_eff, CD_expected; atol=1e-10)
        F_lift_v = dot(w15.force_b + qS15 * CD_expected * v_hat15, v_hat15)
        @test abs(F_lift_v) < 1e-10

        J_proj = ForwardDiff.jacobian(u -> projectile_rhs(u, proj), u0)
        @test size(J_proj) == (13, 13)
        @test all(isfinite, J_proj)

        # Magnus drift test: spinning vs non-spinning
        prob_spin = ODEProblem((u, p, t) -> projectile_rhs(u, p), u0, (0.0, 2.0), proj)
        sol_spin = solve(prob_spin, Tsit5(); reltol=1e-7, abstol=1e-7)

        s0_nospin = RigidBodyState(s0.pos_n, s0.vel_b, s0.quat, _Vec3(0.0, 0.0, 0.0))
        prob_nospin = ODEProblem((u, p, t) -> projectile_rhs(u, p), pack_state(s0_nospin), (0.0, 2.0), proj)
        sol_nospin = solve(prob_nospin, Tsit5(); reltol=1e-7, abstol=1e-7)

        y_spin = sol_spin.u[end][2]
        y_nospin = sol_nospin.u[end][2]
        @test abs(y_spin) > 1e-2
        @test abs(y_nospin) < 1e-6

        # Gimbaled TVC wrench
        motor = RocketMotor(; thrust=5000.0, isp=260.0, burn_time=10.0, position=_Vec3(-2.5, 0.0, 0.0))
        w_tvc = tvc_wrench(motor, 1.0, 0.08, 0.0; t=2.0)
        @test w_tvc.force_b[1] > 4900.0
        @test w_tvc.force_b[3] < 0.0
        @test abs(w_tvc.moment_b[2]) > 500.0
        @test w_tvc.fuel_flow > 0.0

        w_burnout = tvc_wrench(motor, 1.0, 0.08, 0.0; t=12.0)
        @test w_burnout.force_b == _Vec3(0.0, 0.0, 0.0)
        @test w_burnout.fuel_flow == 0.0

        # Multirotor X-quadrotor
        quad = quadrotor_x(; mass=1.6, k_thrust=1.0, k_torque=0.02, drag_linear=0.0)
        T_hover = 1.6 * G0 / 4.0
        w_hover = multirotor_wrench(quad, SVector(T_hover, T_hover, T_hover, T_hover))
        @test isapprox(w_hover.force_b[3], -1.6 * G0; atol=1e-10)
        @test isapprox(norm(w_hover.moment_b), 0.0; atol=1e-12)

        # Roll torque check (increase right rotors 1 & 4, decrease left rotors 2 & 3)
        w_roll = multirotor_wrench(quad, SVector(T_hover + 0.5, T_hover - 0.5, T_hover - 0.5, T_hover + 0.5))
        @test w_roll.moment_b[1] < 0.0
        @test isapprox(w_roll.moment_b[2], 0.0; atol=1e-12)
        @test isapprox(w_roll.moment_b[3], 0.0; atol=1e-12)
    end

    @testset "Golden Test Regression Pipeline" begin
        # 1. Analytical vacuum projectile benchmark
        mp = MassProperties(10.0, 1.0, 1.0, 1.0)
        v0_n = _Vec3(50.0, 0.0, -40.0)
        s0 = RigidBodyState(; pos_n=_Vec3(0.0, 0.0, 0.0), vel_b=v0_n, euler=EulerAngles(0.0, 0.0, 0.0), omega_b=_Vec3(0.0, 0.0, 0.0))
        rhs_vac = (u, p, t) -> pack_state(rigid_body_rhs(unpack_state(u), _Vec3(0.0, 0.0, 0.0), _Vec3(0.0, 0.0, 0.0), mp))
        times = collect(0.0:0.1:4.0)
        sol = solve(ODEProblem(rhs_vac, pack_state(s0), (0.0, 4.0)), Tsit5(); saveat=times, reltol=1e-10, abstol=1e-10)

        cand = Matrix{Float64}(undef, length(times), 3)
        ref = Matrix{Float64}(undef, length(times), 3)
        for (i, t) in enumerate(times)
            cand[i, :] .= sol.u[i][1:3]
            ref[i, 1] = 50.0 * t
            ref[i, 2] = 0.0
            ref[i, 3] = -40.0 * t + 0.5 * G0 * t^2
        end

        rep_vac = compare_golden_arrays(ref, cand; col_names=[:x_n, :y_n, :z_n], tol=GoldenTolerance(atol=1e-7, rtol=1e-7))
        @test rep_vac.passed

        # 2. ISA 1976 geometric-altitude benchmark + CSV round-trip
        alts = [0.0, 11000.0, 20000.0]
        isa_ref = [
            288.15 101325.0;
            216.77351270445553 22699.936837004112;
            216.65 5529.30640742968
        ]
        isa_cand = hcat([isa_atmosphere(h).temperature for h in alts], [isa_atmosphere(h).pressure for h in alts])

        mktempdir() do dir
            ref_csv = joinpath(dir, "isa_ref.csv")
            cand_csv = joinpath(dir, "isa_cand.csv")
            bad_csv = joinpath(dir, "isa_bad.csv")
            save_golden_csv(ref_csv, alts, isa_ref; col_names=[:T, :p])
            save_golden_csv(cand_csv, alts, isa_cand; col_names=[:T, :p])
            save_golden_csv(bad_csv, alts, isa_cand .+ 50.0; col_names=[:T, :p])

            rep_csv = compare_golden_csv(ref_csv, cand_csv; tol=GoldenTolerance(atol=1e-4, rtol=1e-6))
            @test rep_csv.passed
            @test rep_csv.n_rows == 3

            rep_bad = compare_golden_csv(ref_csv, bad_csv; tol=GoldenTolerance(atol=1e-4, rtol=1e-6))
            @test !rep_bad.passed
        end
    end
end
