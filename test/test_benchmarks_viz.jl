using Test
using LinearAlgebra
using Random
using StaticArrays
using CairoMakie
using ASL

@testset "M9 Open-Source Benchmarks & Makie Visualization Extension" begin
    @testset "NASA/Stevens-Lewis F-16 & Cessna 172 Benchmark Models" begin
        f16 = f16_benchmark_model()
        tr_f16 = trim_aircraft(f16; airspeed=150.0, altitude=3000.0)
        @test tr_f16.converged
        @test tr_f16.residual_norm < 1e-10
        @test 0.0 < tr_f16.throttle < 1.0

        lin_f16 = linearize_aircraft(f16, tr_f16)
        modes_f16 = analyze_modes(lin_f16)
        @test modes_f16.short_period !== nothing && modes_f16.short_period.stable
        @test modes_f16.dutch_roll !== nothing && modes_f16.dutch_roll.stable

        c172 = cessna172_benchmark_model(; with_gear=true)
        @test c172.gear !== nothing
        tr_c172 = trim_aircraft(c172; airspeed=55.0, altitude=1000.0)
        @test tr_c172.converged
        @test tr_c172.residual_norm < 1e-10
    end

    @testset "ASLMakieExt Plotting Pipeline" begin
        f16 = f16_benchmark_model()
        tr = trim_aircraft(f16; airspeed=150.0, altitude=3000.0)
        sol = simulate_aircraft(
            f16, tr.state, (0.0, 2.0);
            step_control=(cs, s, t, dt) -> (tr.controls, tr.throttle, GearControls(deployed=false), cs),
            dt_ctrl=0.05,
        )

        mktempdir() do tmp
        fig1 = plot_trajectory_3d(sol)
        save(joinpath(tmp, "traj3d.png"), fig1)
        @test filesize(joinpath(tmp, "traj3d.png")) > 1000

        fig2 = plot_flight_dashboard(sol)
        save(joinpath(tmp, "dashboard.png"), fig2)
        @test filesize(joinpath(tmp, "dashboard.png")) > 1000

        rng_cep = MersenneTwister(42)
        dx = 12.0 .* randn(rng_cep, 200)
        dy = 12.0 .* randn(rng_cep, 200)
        fig3 = plot_cep_scatter(dx, dy)
        save(joinpath(tmp, "cep.png"), fig3)
        @test filesize(joinpath(tmp, "cep.png")) > 1000

        grid = linearize_envelope(f16, [130.0, 170.0], [1000.0, 5000.0])
        fig4 = plot_envelope_modes(grid)
        save(joinpath(tmp, "envelope.png"), fig4)
        @test filesize(joinpath(tmp, "envelope.png")) > 1000

        # Medium-Term 3: Interactive Observable-Driven 3D Replay & Mission Visualization
        obs_list = [SphericalObstacle(ASL.Vec3(120.0, 20.0, -3000.0), 30.0)]
        frame_obs = Observable(1)
        fig5 = plot_interactive_replay(sol; obstacles=obs_list, frame_obs=frame_obs)
        @test fig5 isa Figure
        frame_obs[] = length(sol.t)
        save(joinpath(tmp, "interactive_replay.png"), fig5)
        @test filesize(joinpath(tmp, "interactive_replay.png")) > 1000

        da = plan_dubins_airplane(
            ASL.Vec3(0.0, 0.0, -100.0), 0.0,
            ASL.Vec3(350.0, 180.0, -220.0), 0.4,
            60.0, deg2rad(15.0),
        )
        fig6 = plot_obstacle_mission_3d(da; obstacles=[SphericalObstacle(ASL.Vec3(180.0, 90.0, -150.0), 35.0)])
        save(joinpath(tmp, "mission_3d.png"), fig6)
        @test filesize(joinpath(tmp, "mission_3d.png")) > 1000

        gif_path = joinpath(tmp, "replay.gif")
        record_flight_replay(sol, gif_path; obstacles=obs_list, stride=10, framerate=8)
        @test filesize(gif_path) > 1000
        end
    end
end
