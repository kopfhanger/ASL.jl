# Example 13: Dryden Turbulence, Microburst Wind Shear & Fault-Tolerant Control Allocation

using LinearAlgebra
using Random
using Statistics
using ASL

println("=== 1. Dryden Turbulence & Microburst Encounter ===")
dry = DrydenTurbulence(; W20=15.4, wingspan=10.0)
mb = MicroburstModel(; center_n=Vec3(500.0, 0.0, 0.0), radius=400.0, w_peak=15.0)
rng = MersenneTwister(42)

let
    st = DrydenState()
    w_turb = Float64[]
    for _ in 1:500
        out = step_dryden(dry, st, 60.0, 120.0, 0.02; rng=rng)
        st = out.next_state
        push!(w_turb, out.v_turb_b[3])
    end
    println("Dryden w_g std (120 m AGL) = ", round(std(w_turb); digits=3), " m/s")
end
println("Microburst peak outflow at r=400m: ", round.(microburst_wind_ned(mb, Vec3(900.0, 0.0, -10.0)); digits=2), " m/s")

println("\n=== 2. Fault-Tolerant Control Allocation (Left Aileron Jammed) ===")
B = [
     1.0  -1.0   0.4   0.1;
     0.2   0.2  -1.0   0.0;
     0.05 -0.05  0.0  -0.8
]
u_min = fill(-0.4, 4); u_max = fill(0.4, 4)
v_cmd = [0.25, -0.15, 0.12]
res_nom = allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max)
res_jam = allocate_bounded_ls(B, v_cmd; u_min=u_min, u_max=u_max, jammed_mask=[true, false, false, false], jammed_val=[0.25, 0.0, 0.0, 0.0])
println("Nominal allocation: u = ", round.(res_nom.u; digits=3), " | residual = ", round(res_nom.residual; sigdigits=3))
println("Jammed  allocation: u = ", round.(res_jam.u; digits=3), " | residual = ", round(res_jam.residual; sigdigits=3))
