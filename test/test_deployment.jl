using Test
using Libdl
using LinearAlgebra
using StaticArrays
using ASL

function _make_m8_aircraft()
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
    return AircraftModel(mass, aero, eng)
end

@testset "M8 Declarative System Graph, C Codegen, FMU Export & HIL" begin
    ac = _make_m8_aircraft()
    tr = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)

    @testset "Declarative SystemGraph Composition & Simulation" begin
        # Closed-loop pitch-attitude hold built declaratively from blocks:
        # AirframeBlock -> SensorLagBlock (pitch q) -> GainLawBlock (pitch damper) -> ActuatorBlock (elevator) -> AirframeBlock
        airframe = AirframeBlock(:aircraft, ac, tr.state)
        elev_act = ActuatorBlock(:elev_servo, FirstOrderActuator(tau=0.04, pos_min=-0.5, pos_max=0.5);
            x0=tr.controls.elevator)
        q_sensor = SensorLagBlock(:q_gyro; tau=0.015, x0=0.0)
        de_trim = tr.controls.elevator
        damper = GainLawBlock(:pitch_damper, (in_v, t) -> [de_trim - 0.15 * in_v[1]], 1, 1)

        conns = [
            SignalConnection(:aircraft, 12, :q_gyro, 1),       # q -> gyro
            SignalConnection(:q_gyro, 1, :pitch_damper, 1),    # filtered q -> damper
            SignalConnection(:pitch_damper, 1, :elev_servo, 1),# damper cmd -> elevator actuator
            SignalConnection(:elev_servo, 1, :aircraft, 2),    # elevator deflection -> airframe
        ]
        defaults = Dict(
            (:aircraft, 1) => tr.controls.aileron,
            (:aircraft, 3) => tr.controls.rudder,
            (:aircraft, 4) => tr.throttle,
        )
        graph = SystemGraph([airframe, elev_act, q_sensor, damper], conns; defaults=defaults)
        sys = compile_system(graph)
        @test sys.total_states == 15 # 13 (airframe) + 1 (actuator) + 1 (sensor)

        sol = simulate_system(sys, (0.0, 2.0))
        s_end = unpack_state(SVector{13}(system_state_slice(sys, sol, :aircraft, length(sol.u))))
        @test isapprox(norm(s_end.vel_b), 60.0; atol=1e-2)
        @test isapprox(-s_end.pos_n[3], 1000.0; atol=0.1)

        # Algebraic loop detection between two feedthrough blocks
        g1 = GainLawBlock(:g1, (u, t) -> u, 1, 1)
        g2 = GainLawBlock(:g2, (u, t) -> u, 1, 1)
        loop_graph = SystemGraph([g1, g2], [SignalConnection(:g1, 1, :g2, 1), SignalConnection(:g2, 1, :g1, 1)])
        @test_throws ArgumentError compile_system(loop_graph)

        # B5-P1-21: Mixed Float32 RigidBodyState with Float64 AircraftModel in AirframeBlock
        s32 = RigidBodyState{Float32}(
            Vec3{Float32}(0, 0, -1000), Vec3{Float32}(60, 0, 0),
            SVector{4,Float32}(1, 0, 0, 0), Vec3{Float32}(0, 0, 0),
        )
        af32 = AirframeBlock(:ac32, ac, s32)
        @test af32.x0 isa RigidBodyState{Float64}
        af32_strict = AirframeBlock(:ac32s, ac, s32; ground_elevation=0.0f0,
                                    gear_ctrl=GearControls{Float32}(0.0f0, 0.0f0, 0.0f0, false))
        @test af32_strict.x0 isa RigidBodyState{Float32}
        # B5-P1-21: GainLawBlock returning too few outputs throws DimensionMismatch
        bad_blk = GainLawBlock(:bad, (u, t) -> [1.0], 1, 2)
        bad_sys = compile_system(SystemGraph([bad_blk], SignalConnection[]))
        @test_throws DimensionMismatch simulate_system(bad_sys, (0.0, 0.1))
        # Batch 5D: SystemGraph defaults validation
        @test_throws ArgumentError compile_system(SystemGraph([bad_blk], SignalConnection[]; defaults=Dict((:missing, 1) => 0.0)))
        @test_throws BoundsError compile_system(SystemGraph([bad_blk], SignalConnection[]; defaults=Dict((:bad, 5) => 0.0)))
        @test_throws ArgumentError compile_system(SystemGraph([bad_blk], SignalConnection[]; defaults=Dict((:bad, 1) => NaN)))
    end

    @testset "C99 Code Generation, Shared Lib & FMI 2.0 Co-Simulation FMU" begin
        mktempdir() do tmp
        fmu_path = joinpath(tmp, "asl_uav.fmu")
        has_archiver = Sys.which("zip") !== nothing ||
                       (Sys.iswindows() && (Sys.which("pwsh") !== nothing || Sys.which("powershell") !== nothing)) ||
                       Sys.which("7z") !== nothing || Sys.which("7za") !== nothing
        fmu_res = if has_archiver
            export_fmu(ac, fmu_path; model_name="asl_uav", keep_staging=true)
        else
            @test_skip false
            c_res = export_c_model(ac, joinpath(tmp, "sources"); model_name="asl_uav")
            cp(c_res.xml_path, joinpath(tmp, "modelDescription.xml"); force=true)
            comp = any(c -> Sys.which(c) !== nothing, ("gcc", "clang", "cc"))
            so_p = comp ? compile_shared_lib(c_res.source_path, joinpath(tmp, "asl_uav." * Libdl.dlext)) : nothing
            (fmu_path=fmu_path, staging_dir=tmp, has_binary=so_p !== nothing, so_path=so_p)
        end
        try
        @test isfile(joinpath(fmu_res.staging_dir, "modelDescription.xml"))
        @test isfile(joinpath(fmu_res.staging_dir, "sources", "asl_uav.c"))
        @test isfile(joinpath(fmu_res.staging_dir, "sources", "asl_uav.h"))
        @test occursin("fmiVersion=\"2.0\"", read(joinpath(fmu_res.staging_dir, "modelDescription.xml"), String))

        if fmu_res.has_binary
            @test isfile(fmu_res.so_path)
            if has_archiver
                @test isfile(fmu_res.fmu_path)
                @test filesize(fmu_res.fmu_path) > 1000
            end

            # Verify compiled C asl_aircraft_rhs matches Julia aircraft_rhs to machine precision
            x_test = collect(Float64, pack_state(RigidBodyState(
                pos_n=Vec3(10.0, -5.0, -1200.0),
                vel_b=Vec3(62.0, 1.2, 2.5),
                euler=EulerAngles(0.05, 0.04, 0.3),
                omega_b=Vec3(0.02, -0.01, 0.015),
            )))
            u_test = Float64[0.01, -0.03, 0.005, 0.42]
            dx_c = zeros(13)

            handle = Libdl.dlopen(fmu_res.so_path)
            try
                rhs_ptr = Libdl.dlsym(handle, :asl_aircraft_rhs)
                ccall(rhs_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Ptr{Cdouble}),
                      x_test, u_test, 0.0, dx_c)

                dx_jl = collect(aircraft_rhs(
                    SVector{13}(x_test), ac,
                    ControlDeflections(aileron=u_test[1], elevator=u_test[2], rudder=u_test[3]),
                    u_test[4], 0.0,
                ))
                @test isapprox(dx_c, dx_jl; rtol=1e-12, atol=1e-12)

                # Exercise FMI 2.0 Co-Simulation C ABI (fmi2Instantiate -> fmi2SetReal -> fmi2DoStep -> fmi2GetReal)
                inst_ptr = Libdl.dlsym(handle, :fmi2Instantiate)
                setup_ptr = Libdl.dlsym(handle, :fmi2SetupExperiment)
                enter_ptr = Libdl.dlsym(handle, :fmi2EnterInitializationMode)
                exit_ptr = Libdl.dlsym(handle, :fmi2ExitInitializationMode)
                set_ptr = Libdl.dlsym(handle, :fmi2SetReal)
                step_ptr = Libdl.dlsym(handle, :fmi2DoStep)
                get_ptr = Libdl.dlsym(handle, :fmi2GetReal)
                term_ptr = Libdl.dlsym(handle, :fmi2Terminate)
                free_ptr = Libdl.dlsym(handle, :fmi2FreeInstance)

                fmu = ccall(inst_ptr, Ptr{Cvoid}, (Cstring, Cint, Cstring, Cstring, Ptr{Cvoid}, Cint, Cint),
                            "uav1", 1, "{5ea8bca2-edad-4336-ae77-bcec83cb870f}", "", C_NULL, 0, 0)
                @test fmu != C_NULL
                @test ccall(setup_ptr, Cint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble), fmu, 0, 1e-6, 0.0, 0, 0.0) == 0
                @test ccall(enter_ptr, Cint, (Ptr{Cvoid},), fmu) == 0
                @test ccall(exit_ptr, Cint, (Ptr{Cvoid},), fmu) == 0

                vrs = Cuint.(0:16)
                vals = vcat(collect(Float64, tr.u), [tr.controls.aileron, tr.controls.elevator, tr.controls.rudder, tr.throttle])
                @test ccall(set_ptr, Cint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}), fmu, vrs, length(vrs), vals) == 0
                for k in 0:99
                    @test ccall(step_ptr, Cint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint), fmu, k * 0.01, 0.01, 1) == 0
                end
                out_vals = zeros(13)
                @test ccall(get_ptr, Cint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}), fmu, Cuint.(0:12), 13, out_vals) == 0
                @test isapprox(hypot(out_vals[4], out_vals[5], out_vals[6]), 60.0; atol=1e-3)
                @test ccall(term_ptr, Cint, (Ptr{Cvoid},), fmu) == 0
                ccall(free_ptr, Cvoid, (Ptr{Cvoid},), fmu)
            finally
                Libdl.dlclose(handle)
            end

            # Real-time HIL benchmark (5 ms frame, 500 ticks)
            hil = run_hil_benchmark(
                fmu_res.so_path,
                collect(Float64, tr.u),
                [tr.controls.aileron, tr.controls.elevator, tr.controls.rudder, tr.throttle];
                dt=0.005, steps=500,
            )
            @test hil.steps == 500
            @test hil.overruns >= 0 && hil.overruns <= 500 && isfinite(hil.dt_s) && hil.dt_s > 0.0
            @test isfinite(hil.mean_step_us) && hil.mean_step_us > 0.0
            @test isfinite(hil.max_step_us) && hil.max_step_us >= hil.mean_step_us
            @test isapprox(hypot(hil.final_state[4], hil.final_state[5], hil.final_state[6]), 60.0; atol=1e-3)
        end
        finally
            has_archiver && fmu_res.staging_dir !== nothing && rm(fmu_res.staging_dir; recursive=true, force=true)
        end
        end
    end
end
