# Example 17: Interactive Observable-Driven 3D Flight Replay & Mission Visualization
# Uses ASLMakieExt via CairoMakie (compatible with GLMakie for desktop real-time windowing).
# Note: Requires CairoMakie (optional extension trigger; not in core [deps]).
# Run with an environment containing CairoMakie, e.g.:
#   julia -e 'using Pkg; Pkg.activate(; temp=true); Pkg.develop(path=pwd()); Pkg.add("CairoMakie"); include("examples/ex17_interactive_3d_replay.jl")'

using ASL
using CairoMakie

function main()
    f16 = f16_benchmark_model()
    tr = trim_aircraft(f16; airspeed=150.0, altitude=3000.0)
    sol = simulate_aircraft(
        f16, tr.state, (0.0, 4.0);
        step_control=(cs, s, t, dt) -> (
            ControlDeflections(; aileron=0.02 * sin(t), elevator=tr.controls.elevator),
            tr.throttle, GearControls(deployed=false), cs,
        ),
        dt_ctrl=0.05,
    )

    frame_obs = Observable(1)
    fig = plot_interactive_replay(sol; frame_obs=frame_obs, title="F-16 3D Interactive Replay")
    out_gif = joinpath(mktempdir(), "f16_replay.gif")
    record_flight_replay(sol, out_gif; stride=4, framerate=15)
    println("Recorded 3D replay GIF ($(filesize(out_gif)) bytes): $(out_gif)")
    return fig
end

main()
