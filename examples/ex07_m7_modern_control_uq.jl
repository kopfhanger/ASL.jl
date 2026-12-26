# Example 07 (M7): Modern Control (LQR/LQG, NDI, SO(3)), Monte Carlo CEP, Sobol & Trajectory Opt

using LinearAlgebra
using Printf
using Random
using Statistics
using StaticArrays
using OrdinaryDiffEqTsit5
using ASL

function main()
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
    ac = AircraftModel(mass, aero, eng)

    println("=== 1. LQR Longitudinal Augmentation on AD-Linearized Plant ===")
    tr = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)
    lin = linearize_aircraft(ac, tr)
    K_lqr = lqr_gain(lin.A_lon, lin.B_lon, Diagonal([0.1, 0.5, 5.0, 20.0]), Diagonal([10.0, 5.0]))
    cl_poles = eigvals(lin.A_lon - lin.B_lon * K_lqr)
    println("LQR gain norm: $(round(norm(K_lqr); digits=3)), max Re(λ_cl) = $(round(maximum(real, cl_poles); digits=4))")

    println("\n=== 2. 3-Axis NDI Rate Control Verification ===")
    ndi = NDIController(k_omega=Vec3(6.0, 5.0, 4.0))
    ctrl_ndi = ndi_rate_control(ndi, ac, tr.state, Vec3(0.25, 0.15, -0.1); throttle=tr.throttle)
    du = aircraft_rhs(tr.u, ac, ctrl_ndi, tr.throttle)
    @printf("NDI deflections: δa=%5.2f°, δe=%5.2f°, δr=%5.2f° | achieved ω̇ = [%.3f, %.3f, %.3f] rad/s²\n",
        rad2deg(ctrl_ndi.aileron), rad2deg(ctrl_ndi.elevator), rad2deg(ctrl_ndi.rudder),
        du[11], du[12], du[13])

    println("\n=== 3. EnsembleProblem Monte Carlo Dispersion & CEP50 ===")
    ballistic!(du, u, p, t) = begin
        cd_m, wind_e = p[1], p[2]
        vx, vy, vz = u[4], u[5] - wind_e, u[6]
        v = hypot(vx, vy, vz)
        du[1] = u[4]; du[2] = u[5]; du[3] = u[6]
        du[4] = -cd_m * v * vx
        du[5] = -cd_m * v * vy
        du[6] = -cd_m * v * vz + G0
    end
    base_prob = ODEProblem(ballistic!, [0.0, 0.0, -500.0, 120.0, 0.0, 0.0], (0.0, 10.0), [1.2e-4, 0.0])
    rng = Xoshiro(2026)
    samples = [(120.0 + 1.5 * randn(rng), 1.0 * randn(rng), 1.2e-4 * (1 + 0.08 * randn(rng)), 2.5 * randn(rng)) for _ in 1:100]
    mc = run_monte_carlo(
        base_prob,
        (prob, i, r) -> remake(prob; u0=[0.0, 0.0, -500.0, samples[i][1], samples[i][2], 0.0], p=[samples[i][3], samples[i][4]]),
        (sol, i) -> (sol.u[end][1], sol.u[end][2]);
        trajectories=100,
    )
    xs = [o[1] for o in mc.outputs]; ys = [o[2] for o in mc.outputs]
    cep = cep_statistics(xs, ys; target=(mean(xs), mean(ys)))
    @printf("100-run Monte Carlo: CEP50 = %.2f m, R90 = %.2f m, R95 = %.2f m (analytic CEP50 = %.2f m)\n",
        cep.cep50, cep.r90, cep.r95, cep.cep50_analytic)

    println("\n=== 4. Sobol Global Sensitivity of Ballistic Range ===")
    range_fn(x) = begin
        v0, cd_m, wind_n = x[1], x[2], x[3]
        p = ODEProblem((du, u, _, _) -> begin
            vr = u[2] - wind_n
            du[1] = u[2]
            du[2] = -cd_m * abs(vr) * vr
        end, [0.0, v0], (0.0, 10.0))
        solve(p, Tsit5(); save_everystep=false).u[end][1]
    end
    sob = sobol_sensitivity(range_fn, [(115.0, 125.0), (0.8e-4, 1.6e-4), (-5.0, 5.0)];
        n_samples=256, param_names=[:v0, :drag, :headwind])
    for i in eachindex(sob.param_names)
        @printf("  %-10s | S1 = %6.3f | ST = %6.3f\n", string(sob.param_names[i]), sob.S1[i], sob.ST[i])
    end

    println("\n=== 5. Obstacle-Avoiding Trajectory Optimization ===")
    obs = [SphericalObstacle([5.0, 0.2], 1.5; margin=0.2)]
    tprob = TrajectoryOptProblem(
        dynamics=(x, u, t) -> SVector(x[3], x[4], u[1], u[2]),
        x0=[0.0, 0.0, 0.0, 0.0], xf=[10.0, 0.0, 0.0, 0.0],
        u_min=[-5.0, -5.0], u_max=[5.0, 5.0],
        n_nodes=17, tf=6.0, obstacles=obs, pos_indices=(1, 2),
    )
    tres = solve_trajectory_opt(tprob)
    @printf("Trajectory Opt: conv=%s | cost=%.3f | defect=%.2e | term_err=%.2e | min_clearance=%.3f m\n",
        tres.converged, tres.cost, tres.defect_norm, tres.terminal_error, tres.min_obstacle_clearance)
end

main()
