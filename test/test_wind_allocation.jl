using Test
using LinearAlgebra
using Random
using Statistics
using ForwardDiff
using StaticArrays
using ASL

const _WVec3 = ASL.Vec3

@testset "Short-Term 1: Dryden Turbulence, Wind Shear, Microburst & Control Allocation" begin
    @testset "Dryden Turbulence, Wind Shear & Microburst" begin
        dry = DrydenTurbulence(; W20=15.4, wingspan=10.0, sigma_high=1.5)
        st = DrydenState()
        rng = MersenneTwister(77)

        # Zero-alloc step_dryden
        assert_zero_alloc((m, s, V, h, dt, r) -> step_dryden(m, s, V, h, dt; rng=r), dry, st, 60.0, 150.0, 0.02, rng)

        # Statistical variance check over 2000 steps
        ws_vals = Float64[]
        st_run = st
        for _ in 1:2000
            out = step_dryden(dry, st_run, 60.0, 100.0, 0.02; rng=rng)
            st_run = out.next_state
            push!(ws_vals, out.v_turb_b[3])
        end
        @test 0.5 < std(ws_vals) < 3.0

        # Wind shear
        ws = WindShearModel(; wind_ref_n=_WVec3(10.0, 0.0, 0.0), h_ref=100.0)
        @test isapprox(wind_shear_ned(ws, 100.0), _WVec3(10.0, 0.0, 0.0); atol=1e-12)
        @test wind_shear_ned(ws, 200.0)[1] > 10.0
        @test wind_shear_ned(ws, 10.0)[1] < 10.0

        # Microburst: downdraft near center, radial outflow at r = R
        mb = MicroburstModel(; center_n=_WVec3(500.0, 0.0, 0.0), radius=400.0, height_scale=250.0, w_peak=15.0)
        w_center = microburst_wind_ned(mb, _WVec3(500.0, 0.0, -200.0))
        @test w_center[3] > 5.0
        @test isapprox(hypot(w_center[1], w_center[2]), 0.0; atol=1e-10)
        w_out = microburst_wind_ned(mb, _WVec3(900.0, 0.0, -10.0))
        @test w_out[1] > 5.0
        assert_zero_alloc(microburst_wind_ned, mb, _WVec3(700.0, 100.0, -50.0))

        # Batch 5D (B5-P1-03): True stationary Lyapunov covariance accuracy & 0 B alloc for small alpha
        for (FT, α_raw) in ((Float64, 5e-6), (Float32, 2e-3))
            α = FT(α_raw)
            τ = FT(100.0)
            V_g = FT(60.0)
            L_g = τ * V_g
            dt_g = α * τ
            st0 = SVector{2,FT}(zero(FT), zero(FT))
            _, col1 = ASL._step_so_gust(st0, L_g, one(FT), V_g, dt_g, one(FT), zero(FT))
            _, col2 = ASL._step_so_gust(st0, L_g, one(FT), V_g, dt_g, zero(FT), one(FT))
            L_chol = Float64[col1[1] col2[1]; col1[2] col2[2]]
            a_d = exp(-Float64(α))
            F_d = [a_d a_d * Float64(α); 0.0 a_d]
            # Solve discrete Lyapunov P = F * P * F' + L * L' via vectorization
            Q_d = L_chol * transpose(L_chol)
            P_vec = (Matrix{Float64}(I, 4, 4) - kron(F_d, F_d)) \ vec(Q_d)
            P_mat = reshape(P_vec, 2, 2)
            c_out = [1.0 - sqrt(3.0), sqrt(3.0)]
            var_y = dot(c_out, P_mat * c_out)
            @test abs(var_y - 1.0) < 1e-4

            dry_t = DrydenTurbulence(; W20=FT(15.4), wingspan=FT(10.0), sigma_high=FT(1.5))
            st_t = DrydenState(FT)
            assert_zero_alloc((m, s, V, h, dt, r) -> step_dryden(m, s, V, h, dt; rng=r), dry_t, st_t, V_g, FT(500.0), dt_g, rng)
        end

        # Batch 5D (B5-P1-04): Empirical Dryden roll gust std matches MIL-F-8785C sigma_p
        dry_lo = DrydenTurbulence(; W20=15.4, wingspan=10.0, sigma_high=1.5)
        L_u, L_v, L_w, σ_u, σ_v, σ_w = ASL._dryden_params(dry_lo, 500.0)
        b_d = 10.0
        expected_σp = σ_w * sqrt(0.8 / max(L_w * b_d, 1.0)) * (π * L_w / (4.0 * b_d))^(1/6) * 0.35
        st_p = DrydenState()
        pg_vals = Float64[]
        rng_p = MersenneTwister(1234)
        for _ in 1:6000
            out_p = step_dryden(dry_lo, st_p, 60.0, 500.0, 0.05; rng=rng_p)
            st_p = out_p.next_state
            push!(pg_vals, out_p.omega_turb_b[1])
        end
        @test 0.65 * expected_σp < std(pg_vals) < 1.35 * expected_σp

        # B5-P1-06: Smooth microburst Jacobian at center [500, 0, -100] matches central differences
        p_c = [500.0, 0.0, -100.0]
        J_mb_ad = ForwardDiff.jacobian(p -> microburst_wind_ned(mb, p), p_c)
        @test all(isfinite, J_mb_ad)
        eps_m = 1e-5
        J_mb_fd = zeros(3, 3)
        for j in 1:3
            dp = zeros(3); dp[j] = eps_m
            J_mb_fd[:, j] = (microburst_wind_ned(mb, p_c .+ dp) - microburst_wind_ned(mb, p_c .- dp)) / (2eps_m)
        end
        @test isapprox(J_mb_ad, J_mb_fd; atol=1e-6)
    end

    @testset "Control Allocation & Actuator Fault Tolerance" begin
        # 3 virtual moments [l, m, n] from 4 redundant effectors [aileron_L, aileron_R, elevon_L, rudder]
        B = [
             1.0  -1.0   0.4   0.1;
             0.2   0.2  -1.0   0.0;
             0.05 -0.05  0.0  -0.8
        ]
        u_min = fill(-0.4, 4)
        u_max = fill( 0.4, 4)
        v_cmd = [0.25, -0.15, 0.12]

        res_pinv = allocate_weighted_pinv(B, v_cmd; u_min=u_min, u_max=u_max)
        @test res_pinv.residual < 1e-10

        res_qp = allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max, W_u=1e-6 * I)
        @test res_qp.residual < 1e-5
        @test all(u_min .<= res_qp.u .<= u_max)

        # Jam effector 1 (left aileron) at +0.25 rad: healthy effectors must compensate
        res_jam = allocate_bounded_ls(
            B, v_cmd;
            u_min=u_min, u_max=u_max,
            jammed_mask=[true, false, false, false],
            jammed_val=[0.25, 0.0, 0.0, 0.0],
        )
        @test isapprox(res_jam.u[1], 0.25; atol=1e-12)
        @test res_jam.residual < 1e-3
        @test all(u_min .<= res_jam.u .<= u_max)

        # 50% Loss of Effectiveness on effector 4 (rudder)
        res_loe = allocate_bounded_ls(
            B, [0.0, 0.0, -0.16];
            u_min=u_min, u_max=u_max,
            W_u=1e-6 * I,
            effectiveness=[1.0, 1.0, 1.0, 0.5],
        )
        @test res_loe.residual < 1e-4
        @test isapprox(res_loe.u[4], 0.4; atol=1e-2)

        # P1-06: Ill-conditioned realistic aircraft scale (B ~ 1e3, W_u = 1e-4*I)
        B_scaled = 1e3 .* B
        v_scaled = 1e3 .* v_cmd
        res_ill = allocate_bounded_ls(B_scaled, v_scaled; u_min=u_min, u_max=u_max, W_u=1e-4 * I)
        @test res_ill.residual < 1e-2
        @test all(u_min .<= res_ill.u .<= u_max)
        # One-sided bound clamping on allocate_weighted_pinv
        res_1s = allocate_weighted_pinv(B, v_cmd; u_max=fill(0.05, 4))
        @test all(res_1s.u .<= 0.05 + 1e-12)
        @test_throws ArgumentError allocate_bounded_ls(B, v_cmd; u_min=[0.5, 0.0, 0.0, 0.0], u_max=u_max)

        # B5-P1-10: Scale invariance (1e-5 and 1e6) and SPD W_u validation
        B_tiny = 1e-5 * Matrix{Float64}(I, 3, 3)
        res_tiny = allocate_bounded_ls(B_tiny, [1e-5, -1e-5, 0.5e-5]; u_min=fill(-2.0, 3), u_max=fill(2.0, 3), W_u=1e-16 * I)
        @test isapprox(res_tiny.u, [1.0, -1.0, 0.5]; atol=1e-4)
        res_tiny_p = allocate_weighted_pinv(B_tiny, [1e-5, -1e-5, 0.5e-5])
        @test isapprox(res_tiny_p.u, [1.0, -1.0, 0.5]; atol=1e-4)
        B_huge = 1e6 * Matrix{Float64}(I, 3, 3)
        res_huge_p = allocate_weighted_pinv(B_huge, [1e6, -1e6, 0.5e6])
        @test isapprox(res_huge_p.u, [1.0, -1.0, 0.5]; atol=1e-4)
        @test_throws ArgumentError allocate_weighted_pinv(B, v_cmd; W_u=0.0 * I)
        # Batch 5D: Anisotropic B = diag(1e7, 1.0) does not attenuate weak channel
        B_an = diagm([1e7, 1.0])
        res_an = allocate_weighted_pinv(B_an, [1.0, 1.0])
        @test res_an.residual < 1e-8
        @test isapprox(res_an.u, [1e-7, 1.0]; rtol=1e-8)
        @test_throws ArgumentError allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max, max_iters=0)
        # Batch 5E: Reject non-PSD / negative W_u and W_v in allocate_bounded_ls
        @test_throws ArgumentError allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max, W_u=-I)
        @test_throws ArgumentError allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max, W_v=-I)
        @test_throws ArgumentError allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max, W_u=diagm([1.0, 1.0, -0.1, 1.0]))
    end
end
