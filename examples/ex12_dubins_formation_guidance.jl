# Example 12: 3D Dubins Path Planning, L1 Path Following & Multi-UAV Formation

using LinearAlgebra
using ASL

println("=== 1. 3D Dubins Path Planning ===")
p0 = Vec3(0.0, 0.0, -100.0)
p1 = Vec3(400.0, 250.0, -180.0)
path = plan_dubins_path(p0, 0.0, p1, deg2rad(120.0), 80.0)
println("Dubins word: ", path.type, " | length = ", round(path.total_length; digits=2), " m")
s_mid = sample_dubins_path(path, 0.5 * path.total_length)
println("Midpoint NED: ", round.(s_mid.pos_n; digits=2), " | heading = ", round(rad2deg(s_mid.heading); digits=1), " deg")

println("\n=== 2. 3-UAV V-Formation Convergence with APF Avoidance ===")
slot_r = FormationSlot(Vec3(-25.0,  20.0, 0.0); kp=0.8, kv=1.5)
slot_l = FormationSlot(Vec3(-25.0, -20.0, 0.0); kp=0.8, kv=1.5)

let
    dt = 0.05
    p_l = Vec3(0.0, 0.0, -200.0); v_l = Vec3(30.0, 0.0, 0.0)
    p_1 = Vec3(-40.0, 30.0, -200.0); v_1 = Vec3(26.0, 0.0, 0.0)
    p_2 = Vec3(-40.0, -30.0, -200.0); v_2 = Vec3(26.0, 0.0, 0.0)
    for _ in 1:300
        a1 = formation_guidance_accel(p_1, v_1, p_l, v_l, slot_r) + artificial_potential_avoidance(p_1, (p_l, p_2); d_safe=15.0)
        a2 = formation_guidance_accel(p_2, v_2, p_l, v_l, slot_l) + artificial_potential_avoidance(p_2, (p_l, p_1); d_safe=15.0)
        p_l += v_l * dt
        v_1 += a1 * dt; p_1 += v_1 * dt
        v_2 += a2 * dt; p_2 += v_2 * dt
    end
    println("Follower 1 offset error: ", round(norm(p_1 - (p_l + Vec3(-25.0, 20.0, 0.0))); digits=4), " m")
    println("Follower 2 offset error: ", round(norm(p_2 - (p_l + Vec3(-25.0, -20.0, 0.0))); digits=4), " m")
end
