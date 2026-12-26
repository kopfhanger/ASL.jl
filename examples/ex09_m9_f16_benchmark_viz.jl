# Example 09 (M9): Open-Source NASA F-16 Benchmark, Envelope & Makie Visualization
# Note: Requires CairoMakie (optional extension trigger; not in core [deps]).
# Run with an environment containing CairoMakie, e.g.:
#   julia -e 'using Pkg; Pkg.activate(; temp=true); Pkg.develop(path=pwd()); Pkg.add("CairoMakie"); include("examples/ex09_m9_f16_benchmark_viz.jl")'

using Printf
using CairoMakie
using ASL

function main()
    f16 = f16_benchmark_model()
    tr = trim_aircraft(f16; airspeed=160.0, altitude=3000.0)
    lin = linearize_aircraft(f16, tr)
    modes = analyze_modes(lin)

    println("=== F-16A Benchmark Trim & Modal Summary (160 m/s, 3000 m) ===")
    @printf("Trim: α = %.2f°, δe = %.2f°, δt = %.3f | |r| = %.2e\n",
        rad2deg(tr.alpha), rad2deg(tr.controls.elevator), tr.throttle, tr.residual_norm)
    for m in modes.all_modes
        @printf("  %-16s | ωn = %6.3f rad/s | ζ = %6.3f | stable=%s\n",
            string(m.name), m.wn, m.zeta, m.stable)
    end

    sol = simulate_aircraft(
        f16, tr.state, (0.0, 5.0);
        step_control=(cs, s, t, dt) -> (tr.controls, tr.throttle, GearControls(deployed=false), cs),
        dt_ctrl=0.05,
    )
    grid = linearize_envelope(f16, [120.0, 160.0, 200.0], [1000.0, 4000.0, 7000.0])

    out_dir = mktempdir()
    save(joinpath(out_dir, "f16_dashboard.png"), plot_flight_dashboard(sol; title="F-16A Cruise Telemetry"))
    save(joinpath(out_dir, "f16_envelope.png"), plot_envelope_modes(grid; title="F-16A Trim α Envelope [deg]"))
    println("Rendered F-16 dashboard & envelope plots to: $out_dir")
end

main()
