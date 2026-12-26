using Test
using LinearAlgebra
using StaticArrays
using ForwardDiff
using ASL

@testset "Optional Extensions (Sparse AD, KernelAbstractions, ModelingToolkit, Makie)" begin
    heavy_mode = get(ENV, "ASL_TEST_HEAVY_EXT", "0") == "1"
    ran_heavy = 0

    if Base.find_package("SparseArrays") !== nothing &&
       Base.find_package("DifferentiationInterface") !== nothing &&
       Base.find_package("SparseConnectivityTracer") !== nothing &&
       Base.find_package("SparseMatrixColorings") !== nothing
        @eval using SparseArrays, DifferentiationInterface, SparseConnectivityTracer, SparseMatrixColorings

        @testset "ASLSparseExt (SparseConnectivityTracer + SparseMatrixColorings)" begin
            ran_heavy += 1
            ext = Base.get_extension(ASL, :ASLSparseExt)
            @test ext !== nothing

            # Sparse banded-like trajectory residual (out-of-place)
            f_traj(z) = [z[i]^2 + (i < length(z) ? 0.5 * z[i + 1] : 0.0) for i in eachindex(z)]
            z0 = collect(1.0:12.0)
            pat = sparse_jacobian_pattern(f_traj, z0)
            @test pat isa SparseMatrixCSC
            @test nnz(pat) == 23

            prep = prepare_sparse_jacobian(f_traj, z0)
            J_sp = sparse_jacobian(f_traj, z0; prep=prep)
            @test J_sp isa SparseMatrixCSC
            @test Matrix(J_sp) ≈ ForwardDiff.jacobian(f_traj, z0) atol=1e-10

            # In-place f!(y, x) overload: pattern, prepare, evaluate
            f_traj!(y, z) = begin
                for i in eachindex(z)
                    y[i] = z[i]^2 + (i < length(z) ? 0.5 * z[i + 1] : 0.0)
                end
                return nothing
            end
            y0 = similar(z0)
            pat_ip = sparse_jacobian_pattern(f_traj!, y0, z0)
            @test pat_ip isa SparseMatrixCSC && nnz(pat_ip) == 23
            prep_ip = prepare_sparse_jacobian(f_traj!, y0, z0)
            J_sp_ip = sparse_jacobian(f_traj!, y0, z0; prep=prep_ip)
            @test Matrix(J_sp_ip) ≈ ForwardDiff.jacobian(f_traj, z0) atol=1e-10
        end
    else
        @test_skip false # Sparse AD extension packages not installed in this environment
    end

    if Base.find_package("KernelAbstractions") !== nothing
        @eval using KernelAbstractions

        @testset "ASLKernelAbstractionsExt (Parallel Monte Carlo Ensemble)" begin
            ran_heavy += 1
            ext = Base.get_extension(ASL, :ASLKernelAbstractionsExt)
            @test ext !== nothing

            f16 = f16_benchmark_model()
            tr = trim_aircraft(f16, TrimCondition(airspeed=150.0, altitude=3000.0, gamma=0.0))
            n_samples = 32
            perts = [SVector{13,Float64}(0.0, 0.0, 0.0, (i - 16) * 0.2, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) for i in 1:n_samples]
            res = run_monte_carlo_ka(f16, tr.state, (0.0, 0.5), perts;
                backend=CPU(), ctrl=tr.controls, throttle=tr.throttle, dt=0.02)
            @test length(res.final_states) == n_samples
            @test length(res.pos_ned) == n_samples
            @test res.speeds[end] > res.speeds[1]
            @test all(isfinite, res.speeds)

            # B5-P0-08: Float32 execution stays strictly Float32
            res32 = run_monte_carlo_ka(f16, tr.state, (0.0, 0.2), perts;
                backend=CPU(), ctrl=tr.controls, throttle=tr.throttle, dt=0.02, T=Float32)
            @test eltype(res32.final_states[1]) == Float32
            @test all(s -> all(isfinite, s), res32.final_states)

            # Batch 5D: Gear-equipped AircraftModel stays strictly Float32 under KA
            f16_gear = AircraftModel(f16.mass, f16.aero, f16.propulsion, tricycle_gear())
            res_g32 = run_monte_carlo_ka(f16_gear, tr.state, (0.0, 0.1), perts[1:4];
                backend=CPU(), ctrl=tr.controls, throttle=tr.throttle, dt=0.02, T=Float32)
            @test eltype(res_g32.final_states[1]) == Float32
            @test all(s -> all(isfinite, s), res_g32.final_states)
            @test_throws DimensionMismatch run_monte_carlo_ka(f16, tr.state, (0.0, 0.1), [[0.0, 1.0]]; backend=CPU())
            # B5-P1-25: Non-isbitstype model rejected on non-CPU backend
            struct _DummyGPUBackend end
            @test_throws ArgumentError run_monte_carlo_ka(f16_nonlinear_table_model(), tr.state, (0.0, 0.1), perts[1:2]; backend=_DummyGPUBackend())
        end
    else
        @test_skip false # KernelAbstractions not installed in this environment
    end

    if heavy_mode && Base.find_package("ModelingToolkit") !== nothing
        @eval using ModelingToolkit

        @testset "ASLModelingToolkitExt (Symbolic 12-State Linearized System)" begin
            ran_heavy += 1
            ext = Base.get_extension(ASL, :ASLModelingToolkitExt)
            @test ext !== nothing

            f16 = f16_benchmark_model()
            mtk_res = build_mtk_aircraft_system(f16; condition=TrimCondition(airspeed=150.0, altitude=3000.0, gamma=0.0))
            @test length(ModelingToolkit.unknowns(mtk_res.compiled)) == 12
            @test length(ModelingToolkit.equations(mtk_res.compiled)) == 12

            # B5-P0-07: Zero B-column input must survive Symbolics simplification
            tr = trim_aircraft(f16, TrimCondition(airspeed=150.0, altitude=3000.0, gamma=0.0))
            lin = linearize_aircraft(f16, tr)
            B_zero = copy(lin.B)
            B_zero[:, 2] .= 0.0
            lin_z = LinearizedModel(lin.A, B_zero, lin.C, lin.D, lin.sys,
                                    lin.A_lon, lin.B_lon, lin.sys_lon,
                                    lin.A_lat, lin.B_lat, lin.sys_lat,
                                    lin.x0, lin.u0, lin.state_names, lin.input_names,
                                    lin.output_names, lin.trim)
            mtk_z = build_mtk_aircraft_system(lin_z; name=:aircraft_zero_col)
            @test length(ModelingToolkit.unknowns(mtk_z.compiled)) == 12
            @test length(ModelingToolkit.equations(mtk_z.compiled)) == 12
        end
    elseif heavy_mode
        @test_skip false # ModelingToolkit not installed
    end

    if heavy_mode && Base.find_package("CairoMakie") !== nothing
        @eval using CairoMakie

        @testset "ASLMakieExt (Headless CairoMakie Plotting Pipeline)" begin
            ran_heavy += 1
            ext = Base.get_extension(ASL, :ASLMakieExt)
            @test ext !== nothing
            f16 = f16_benchmark_model()
            tr = trim_aircraft(f16, TrimCondition(airspeed=150.0, altitude=3000.0, gamma=0.0))
            sol = simulate_aircraft(
                f16, tr.state, (0.0, 0.5);
                step_control=(cs, s, t, dt) -> (tr.controls, tr.throttle, GearControls(deployed=false), cs),
                dt_ctrl=0.05,
            )
            @test plot_trajectory_3d(sol) isa CairoMakie.Figure
            @test plot_cep_scatter([1.0, -2.0, 0.5], [0.2, 1.5, -1.0]) isa CairoMakie.Figure
            grid = linearize_envelope(f16, [130.0, 170.0], [1000.0, 3000.0])
            @test plot_envelope_modes(grid) isa CairoMakie.Figure
            p_path = plan_dubins_airplane(ASL.Vec3(0.0, 0.0, -100.0), 0.0, ASL.Vec3(300.0, 100.0, -120.0), 0.3, 50.0, deg2rad(15.0))
            @test plot_obstacle_mission_3d(p_path; obstacles=[SphericalObstacle(ASL.Vec3(150.0, 50.0, -110.0), 30.0)]) isa CairoMakie.Figure
            @test plot_interactive_replay(sol) isa CairoMakie.Figure
            @test_throws ArgumentError plot_interactive_replay(sol; trail_length=0)
            @test_throws DimensionMismatch plot_flight_dashboard((t=[0.0, 0.1], u=[[0.0, 0.0], [1.0, 1.0]]))
        end
    elseif heavy_mode
        @test_skip false # CairoMakie not installed
    end

    if heavy_mode
        @test ran_heavy >= 4
    end
end
