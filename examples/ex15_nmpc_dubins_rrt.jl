# Example 15: Online Constrained NMPC & 3D Dubins-RRT* Obstacle Avoidance
using ASL
using Random
using LinearAlgebra
using StaticArrays

function main()
    # 1. 3D Dubins-RRT* planning around spherical obstacles
    p_start = Vec3(0.0, 0.0, -200.0)
    p_goal = Vec3(600.0, 0.0, -220.0)
    obstacles = [
        SphericalObstacle(Vec3(250.0, 0.0, -210.0), 80.0; margin=15.0),
        SphericalObstacle(Vec3(430.0, 40.0, -215.0), 70.0; margin=15.0),
    ]
    rrt = plan_dubins_rrt_star(
        p_start, 0.0, p_goal, 0.0, obstacles;
        bounds=((-100.0, 700.0), (-350.0, 350.0), (-300.0, -100.0)),
        turn_radius=40.0,
        max_climb_angle=deg2rad(20.0),
        rng=MersenneTwister(42),
    )
    println("Dubins-RRT* solved=$(rrt.solved), waypoints=$(length(rrt.waypoints)), total_length=$(round(rrt.total_length; digits=1)) m")

    # 2. Online NMPC tracking first waypoint
    dyn(x, u) = SVector{3}(u[1] * cos(x[3]), u[1] * sin(x[3]), u[2])
    ctrl = NMPCController(
        dyn, 3, 2;
        horizon=10, dt=0.1,
        Q=Diagonal([4.0, 4.0, 0.5]),
        R=Diagonal([0.05, 0.1]),
        Qf=Diagonal([15.0, 15.0, 2.0]),
        u_min=[0.0, -1.2], u_max=[12.0, 1.2],
    )
    res = step_nmpc!(ctrl, [0.0, 0.0, 0.0], [10.0, 3.0, 0.0]; u_prev=[5.0, 0.0])
    println("NMPC u0 = $(round.(res.u; digits=3)), predicted cost = $(round(res.cost; digits=2))")
end

main()
