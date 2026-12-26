using Test
using LinearAlgebra
using StaticArrays
using ASL

const _PlanVec3 = ASL.Vec3

@testset "Track 5: 3D Dubins Planning, L1 Guidance & Multi-UAV Formation" begin
    @testset "3D Dubins Path Planner" begin
        p0 = _PlanVec3(0.0, 0.0, -100.0)
        p1 = _PlanVec3(300.0, 200.0, -150.0)
        R = 60.0

        for (ψ0, ψ1) in [(0.0, π/2), (0.0, π), (π/4, -π/3), (-π/2, π/2)]
            path = plan_dubins_path(p0, ψ0, p1, ψ1, R)
            @test path.total_length >= norm(p1[1:2] - p0[1:2])
            s_start = sample_dubins_path(path, 0.0)
            s_end = sample_dubins_path(path, path.total_length)
            @test isapprox(s_start.pos_n, p0; atol=1e-6)
            @test isapprox(s_end.pos_n, p1; atol=1e-4)
            dpsi = abs(atan(sin(s_end.heading - ψ1), cos(s_end.heading - ψ1)))
            @test dpsi < 1e-4
        end

        # B5-P1-09 + Batch 5D: Same point & straight-ahead paths across D=1e-11..1.0 never return 2πR
        for ψ in range(-π, π; length=100)
            p_zero = plan_dubins_path(p0, ψ, p0, ψ, R)
            @test p_zero.total_length == 0.0
        end
        for D_st in (1e-11, 1e-9, 1e-7, 1e-5, 1e-3, 1.0)
            for ψ in range(-π, π; length=20)
                p_st = _PlanVec3(p0[1] + D_st * cos(ψ), p0[2] + D_st * sin(ψ), p0[3])
                path_st = plan_dubins_path(p0, ψ, p_st, ψ, R)
                @test isapprox(path_st.total_length, D_st; atol=1e-9, rtol=1e-6)
            end
        end
        # Batch 5E: :RLR/:LRL mid-segment arc not folded to 0.0 for tiny D & dpsi
        p_tiny = plan_dubins_path(_PlanVec3(0.0, 0.0, 0.0), 0.0, _PlanVec3(1e-6, 0.0, 0.0), 1e-8, 50.0)
        @test p_tiny.total_length >= 1e-6
        @test isapprox(sample_dubins_path(p_tiny, p_tiny.total_length).pos_n[1:2], [1e-6, 0.0]; atol=1e-5)

        # Zero-alloc check on sample_dubins_path
        path = plan_dubins_path(p0, 0.0, p1, π/2, R)
        assert_zero_alloc(sample_dubins_path, path, 100.0)
    end

    @testset "L1 Path-Following & Formation + APF Avoidance" begin
        # L1 guidance turns toward target point
        p = _PlanVec3(0.0, 0.0, -100.0)
        v = _PlanVec3(25.0, 0.0, 0.0)
        target_right = _PlanVec3(50.0, 30.0, -100.0)
        a_l1 = l1_guidance_accel(p, v, target_right; L1=60.0)
        @test a_l1[2] > 0.0 # accelerate East (right)
        @test isapprox(dot(a_l1, v), 0.0; atol=1e-10)
        assert_zero_alloc(l1_guidance_accel, p, v, target_right)

        # Formation tracking: 1 leader + 2 followers in V-formation
        slot_r = FormationSlot(_PlanVec3(-25.0,  20.0, 0.0); kp=0.8, kv=1.5)
        slot_l = FormationSlot(_PlanVec3(-25.0, -20.0, 0.0); kp=0.8, kv=1.5)

        dt = 0.05
        p_l = _PlanVec3(0.0, 0.0, -200.0)
        v_l = _PlanVec3(30.0, 0.0, 0.0)
        p_f1 = _PlanVec3(-35.0, 28.0, -200.0)
        v_f1 = _PlanVec3(28.0, 0.0, 0.0)
        p_f2 = _PlanVec3(-35.0, -28.0, -200.0)
        v_f2 = _PlanVec3(28.0, 0.0, 0.0)

        for _ in 1:300
            a1 = formation_guidance_accel(p_f1, v_f1, p_l, v_l, slot_r) +
                 artificial_potential_avoidance(p_f1, (p_l, p_f2); d_safe=15.0)
            a2 = formation_guidance_accel(p_f2, v_f2, p_l, v_l, slot_l) +
                 artificial_potential_avoidance(p_f2, (p_l, p_f1); d_safe=15.0)
            p_l = p_l + v_l * dt
            v_f1 = v_f1 + a1 * dt
            p_f1 = p_f1 + v_f1 * dt
            v_f2 = v_f2 + a2 * dt
            p_f2 = p_f2 + v_f2 * dt
        end

        @test isapprox(p_f1, p_l + _PlanVec3(-25.0, 20.0, 0.0); atol=0.5)
        @test isapprox(p_f2, p_l + _PlanVec3(-25.0, -20.0, 0.0); atol=0.5)
        @test norm(p_f1 - p_f2) > 30.0

        # APF repulsion when closer than d_safe
        a_rep = artificial_potential_avoidance(_PlanVec3(0.0, 0.0, -100.0), (_PlanVec3(5.0, 0.0, -100.0),); d_safe=15.0)
        @test a_rep[1] < 0.0
        # Batch 5D (B5-P2-07): Zero-distance APF saturates at a_max & invalid params rejected
        a_sat = artificial_potential_avoidance(_PlanVec3(0.0, 0.0, -100.0), (_PlanVec3(0.0, 0.0, -100.0),); d_safe=15.0, a_max=25.0)
        @test isapprox(norm(a_sat), 25.0; atol=1e-10)
        # Batch 5E: k_rep=0 yields zero repulsion even at d=0
        a_zrep = artificial_potential_avoidance(_PlanVec3(0.0, 0.0, -100.0), (_PlanVec3(0.0, 0.0, -100.0),); d_safe=15.0, k_rep=0.0, a_max=25.0)
        @test a_zrep == _PlanVec3(0.0, 0.0, 0.0)
        @test_throws ArgumentError artificial_potential_avoidance(p, (); d_safe=0.0)
        @test_throws ArgumentError l1_guidance_accel(p, v, target_right; L1=-1.0)
    end
end
