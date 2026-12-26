# Example 10: Nonlinear Tabulated F-16, Spin-Stabilized Projectile & Golden Test Regression

using LinearAlgebra
using StaticArrays
using OrdinaryDiffEqTsit5
using ASL

println("=== 1. Nonlinear Tabulated F-16 Trim & Linearization ===")
f16_nl = f16_nonlinear_table_model()
trim_res = trim_aircraft(f16_nl, TrimCondition(airspeed=180.0, altitude=3000.0))
lin = linearize_aircraft(f16_nl, trim_res.state, trim_res.controls, trim_res.throttle)
modes = analyze_modes(lin)
println("Trim converged: ", trim_res.converged, " | residual = ", round(trim_res.residual_norm; sigdigits=3))
println("Alpha = ", round(rad2deg(trim_res.alpha); digits=2), " deg, Elevator = ", round(rad2deg(trim_res.controls.elevator); digits=2), " deg")

println("\n=== 2. Spin-Stabilized 155mm Projectile (Magnus Drift) ===")
machs = [0.2, 0.8, 1.2, 2.0]
proj = ProjectileModel(
    MassProperties(43.5, 0.145, 1.85, 1.85),
    0.155;
    CD_table=LookupTable((machs,), [0.15, 0.22, 0.38, 0.30]; axis_names=("mach",)),
    CL_alpha_table=LookupTable((machs,), [1.8, 2.1, 2.4, 2.0]; axis_names=("mach",)),
    CM_alpha_table=LookupTable((machs,), [2.5, 2.8, 2.4, 2.0]; axis_names=("mach",)),
)
s0 = RigidBodyState(;
    pos_n=Vec3(0.0, 0.0, -50.0),
    vel_b=Vec3(450.0, 0.0, -5.0),
    euler=EulerAngles(0.0, 0.35, 0.0),
    omega_b=Vec3(1200.0, 0.0, 0.0),
)
sol = solve(ODEProblem((u, p, t) -> projectile_rhs(u, p), pack_state(s0), (0.0, 3.0), proj), Tsit5())
println("3.0s Range x = ", round(sol.u[end][1]; digits=2), " m | Magnus drift y = ", round(sol.u[end][2]; digits=3), " m")

println("\n=== 3. Analytical Golden Test Regression ===")
mp = MassProperties(10.0, 1.0, 1.0, 1.0)
s_vac = RigidBodyState(; pos_n=Vec3(0.0, 0.0, 0.0), vel_b=Vec3(50.0, 0.0, -40.0), euler=EulerAngles(0.0, 0.0, 0.0), omega_b=Vec3(0.0, 0.0, 0.0))
times = collect(0.0:0.1:4.0)
sol_vac = solve(
    ODEProblem((u, p, t) -> pack_state(rigid_body_rhs(unpack_state(u), Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), mp)), pack_state(s_vac), (0.0, 4.0)),
    Tsit5();
    saveat=times, reltol=1e-10, abstol=1e-10,
)
cand = reduce(vcat, [transpose(sol_vac.u[i][1:3]) for i in eachindex(times)])
ref = hcat(50.0 .* times, zeros(length(times)), -40.0 .* times .+ 0.5 * G0 .* times .^ 2)
rep = compare_golden_arrays(ref, cand; col_names=[:x_n, :y_n, :z_n], tol=GoldenTolerance(atol=1e-7, rtol=1e-7))
println("Golden Report passed: ", rep.passed, " (max abs err = ", maximum(c -> c.max_abs_err, rep.columns), ")")
