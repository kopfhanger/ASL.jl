using Test
using Libdl
using LinearAlgebra
using StaticArrays
using ASL

@testset "Long-Term Batch C: FMI 2.0 Model Exchange & Public Benchmark Golden Ledger" begin
    @testset "FMI 2.0 Model Exchange (ME) ABI & XML" begin
        model = f16_benchmark_model()
        mktempdir() do tmpdir
            fmu_path = joinpath(tmpdir, "f16_me.fmu")
            has_archiver = Sys.which("zip") !== nothing ||
                           (Sys.iswindows() && (Sys.which("pwsh") !== nothing || Sys.which("powershell") !== nothing)) ||
                           Sys.which("7z") !== nothing || Sys.which("7za") !== nothing
            has_cc = any(c -> Sys.which(c) !== nothing, ("gcc", "clang", "cc"))

            res = nothing
            try
            if has_archiver
                res = export_fmu(model, fmu_path; model_name="f16_me", compile_binary=true, fmi_type=:both, keep_staging=true)
                @test isfile(res.fmu_path)
                xml_txt = read(joinpath(res.staging_dir, "modelDescription.xml"), String)
                @test occursin("<ModelExchange", xml_txt)
                @test occursin("<CoSimulation", xml_txt)
                @test occursin("numberOfEventIndicators=\"0\"", xml_txt)
                @test occursin("<InitialUnknowns>", xml_txt)
                so_path = res.so_path
                has_bin = res.has_binary

                # B5-P1-21: Default keep_staging=false removes staging_dir
                res_clean = export_fmu(model, joinpath(tmpdir, "f16_clean.fmu"); model_name="f16_clean", compile_binary=false, fmi_type=:me)
                @test res_clean.staging_dir === nothing
                @test isfile(res_clean.fmu_path)
            else
                @test_skip false # no ZIP archiver available on host
                c_res = export_c_model(model, joinpath(tmpdir, "src"); model_name="f16_me", fmi_type=:both)
                xml_txt = read(c_res.xml_path, String)
                @test occursin("<ModelExchange", xml_txt)
                @test occursin("<CoSimulation", xml_txt)
                so_path = has_cc ? compile_shared_lib(c_res.source_path, joinpath(tmpdir, "f16_me." * Libdl.dlext)) : nothing
                has_bin = so_path !== nothing
            end

            # Also check :me-only and :cs-only XML
            me_dir = joinpath(tmpdir, "me_only")
            me_res = export_c_model(f16_nonlinear_table_model(), me_dir; model_name="f16_tbl_me", fmi_type=:me)
            me_xml = read(me_res.xml_path, String)
            @test occursin("<ModelExchange", me_xml)
            @test !occursin("<CoSimulation", me_xml)
            cs_dir = joinpath(tmpdir, "cs_only")
            cs_res = export_c_model(model, cs_dir; model_name="f16_cs", fmi_type=:cs)
            cs_xml = read(cs_res.xml_path, String)
            @test occursin("<CoSimulation", cs_xml)
            @test !occursin("<ModelExchange", cs_xml)
            @test !occursin("<Derivatives>", cs_xml)
            @test !occursin("<InitialUnknowns>", cs_xml)

            if !has_bin
                @test_skip false # no C compiler available for FMI 2.0 ME dlopen test
            else
            @test so_path !== nothing && isfile(so_path)
            # Call FMI 2.0 ME C ABI via Libdl
            h = Libdl.dlopen(so_path)
            try
                inst_fn = Libdl.dlsym(h, :fmi2Instantiate)
                setup_fn = Libdl.dlsym(h, :fmi2SetupExperiment)
                enter_init_fn = Libdl.dlsym(h, :fmi2EnterInitializationMode)
                exit_init_fn = Libdl.dlsym(h, :fmi2ExitInitializationMode)
                set_time_fn = Libdl.dlsym(h, :fmi2SetTime)
                set_x_fn = Libdl.dlsym(h, :fmi2SetContinuousStates)
                get_x_fn = Libdl.dlsym(h, :fmi2GetContinuousStates)
                get_nom_fn = Libdl.dlsym(h, :fmi2GetNominalsOfContinuousStates)
                get_dx_fn = Libdl.dlsym(h, :fmi2GetDerivatives)
                set_real_fn = Libdl.dlsym(h, :fmi2SetReal)
                get_ev_fn = Libdl.dlsym(h, :fmi2GetEventIndicators)
                step_done_fn = Libdl.dlsym(h, :fmi2CompletedIntegratorStep)
                term_fn = Libdl.dlsym(h, :fmi2Terminate)
                free_fn = Libdl.dlsym(h, :fmi2FreeInstance)

                c = ccall(inst_fn, Ptr{Cvoid},
                    (Cstring, Cint, Cstring, Cstring, Ptr{Cvoid}, Cint, Cint),
                    "inst1", 0, "{5ea8bca2-edad-4336-ae77-bcec83cb870f}", "", C_NULL, 0, 0)
                @test c != C_NULL
                @test ccall(setup_fn, Cint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble), c, 0, 0.0, 0.0, 0, 10.0) == 0
                @test ccall(enter_init_fn, Cint, (Ptr{Cvoid},), c) == 0
                @test ccall(exit_init_fn, Cint, (Ptr{Cvoid},), c) == 0

                x0 = Float64[0.0, 0.0, -3000.0, 150.0, 0.0, 5.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                u_vr = Cuint[13, 14, 15, 16]
                u_val = Float64[0.01, -0.04, 0.0, 0.45]
                @test ccall(set_time_fn, Cint, (Ptr{Cvoid}, Cdouble), c, 0.5) == 0
                @test ccall(set_x_fn, Cint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t), c, x0, 13) == 0
                @test ccall(set_real_fn, Cint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}), c, u_vr, 4, u_val) == 0

                x_out = zeros(13)
                dx_out = zeros(13)
                @test ccall(get_x_fn, Cint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t), c, x_out, 13) == 0
                @test x_out ≈ x0 atol=1e-12
                nom_out = zeros(13)
                @test ccall(get_nom_fn, Cint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t), c, nom_out, 13) == 0
                @test all(==(1.0), nom_out)
                @test ccall(get_dx_fn, Cint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t), c, dx_out, 13) == 0

                # Compare against Julia aircraft_rhs
                ctrl = ControlDeflections(aileron=u_val[1], elevator=u_val[2], rudder=u_val[3])
                dx_jl = Vector{Float64}(aircraft_rhs(SVector{13,Float64}(x0), model, ctrl, u_val[4], 0.5))
                @test dx_out ≈ dx_jl atol=1e-9

                enter_ev = Ref{Cint}(1)
                term_sim = Ref{Cint}(1)
                @test ccall(get_ev_fn, Cint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t), c, C_NULL, 0) == 0
                @test ccall(step_done_fn, Cint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}), c, 1, enter_ev, term_sim) == 0
                @test enter_ev[] == 0 && term_sim[] == 0

                @test ccall(inst_fn, Ptr{Cvoid},
                    (Cstring, Cint, Cstring, Cstring, Ptr{Cvoid}, Cint, Cint),
                    "inst1", 0, "{bad-guid}", "", C_NULL, 0, 0) == C_NULL
                @test ccall(inst_fn, Ptr{Cvoid},
                    (Cstring, Cint, Cstring, Cstring, Ptr{Cvoid}, Cint, Cint),
                    "", 0, "{5ea8bca2-edad-4336-ae77-bcec83cb870f}", "", C_NULL, 0, 0) == C_NULL
                for sym in (
                    :fmi2GetFMUstate, :fmi2SetFMUstate, :fmi2FreeFMUstate,
                    :fmi2SerializedFMUstateSize, :fmi2SerializeFMUstate,
                    :fmi2DeSerializeFMUstate, :fmi2GetDirectionalDerivative,
                )
                    @test Libdl.dlsym(h, sym) != C_NULL
                end
                @test ccall(Libdl.dlsym(h, :fmi2DoStep), Cint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint), c, 0.0, 1e12, 1) == 3
                @test ccall(Libdl.dlsym(h, :fmi2DoStep), Cint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint), c, NaN, 0.01, 1) == 3
                @test_throws ArgumentError ASL._c_double(NaN)

                @test ccall(term_fn, Cint, (Ptr{Cvoid},), c) == 0
                ccall(free_fn, Cvoid, (Ptr{Cvoid},), c)
            finally
                Libdl.dlclose(h)
            end
            end
            finally
                res !== nothing && res.staging_dir !== nothing && rm(res.staging_dir; recursive=true, force=true)
            end
        end
    end

    @testset "Public Authoritative Benchmarks (Stevens & Lewis F-16 / US76 / WGS-84)" begin
        # 1. Stevens & Lewis F-16 level trim & modal structure
        f16 = f16_benchmark_model()
        tc = TrimCondition(airspeed=150.0, altitude=3000.0, gamma=0.0)
        tr = trim_aircraft(f16, tc)
        @test tr.converged
        @test abs(rad2deg(tr.alpha)) < 12.0
        @test 0.0 < tr.throttle < 1.0

        lin = linearize_aircraft(f16, tr)
        modes = analyze_modes(lin)
        @test modes.short_period !== nothing
        @test modes.phugoid !== nothing
        @test modes.dutch_roll !== nothing
        # Physical hierarchy & quantitative Stevens & Lewis F-16 modal bounds
        @test modes.short_period.stable
        @test modes.dutch_roll.stable
        @test modes.short_period.wn > modes.phugoid.wn
        @test modes.short_period.wn > 1.0
        @test modes.phugoid.wn < 0.3
        @test modes.short_period.zeta > 0.1
        @test modes.dutch_roll.wn > 1.0

        # 2. US76 ISA Atmosphere & WGS-84 Somigliana Gravity checkpoints
        sl = isa_atmosphere(0.0)
        @test isapprox(sl.temperature, 288.15; atol=1e-6)
        @test isapprox(sl.pressure, 101325.0; atol=1e-2)
        @test isapprox(sl.density, 1.225; atol=1e-4)

        tp = isa_atmosphere(11_019.0)
        @test isapprox(tp.temperature, 216.65; atol=0.05)
        @test isapprox(tp.pressure, 22632.06; atol=5.0)

        g_eq = gravity_wgs84(0.0, 0.0)
        g_pole = gravity_wgs84(π / 2, 0.0)
        @test isapprox(g_eq, 9.7803253359; atol=1e-6)
        @test isapprox(g_pole, 9.8321849378; atol=1e-6)
        @test isapprox(gravity_j2_j3_ned(GeodeticPosition(0.0, 0.0, 0.0))[3], g_eq; atol=5e-3)

        # 3. Golden comparison ledger check on deterministic F-16 trimmed flight
        # Compare simulated trajectory against independent analytical level-trim kinematics
        sim_res = simulate_aircraft(f16, tr.state, (0.0, 2.0);
            step_control=(cs, st, t, dt) -> (tr.controls, tr.throttle, GearControls(), cs),
            saveat=0.05)
        t_arr = collect(sim_res.t)
        x_arr = [u[1] for u in sim_res.u]
        alt_arr = [-u[3] for u in sim_res.u]
        # Independent analytical reference: constant level trim at h = 3000 m, v_N = 150 m/s
        x_ref = tr.state.pos_n[1] .+ 150.0 .* t_arr
        alt_ref = fill(3000.0, length(t_arr))
        @test maximum(abs.(alt_arr .- alt_ref)) < 1.0
        rep = compare_golden_arrays(
            hcat(t_arr, x_arr, alt_arr),
            hcat(t_arr, x_ref, alt_ref);
            col_names=["time", "north_m", "alt_m"],
            tol=GoldenTolerance(atol=1.0, rtol=1e-2),
        )
        @test rep.passed
        # Negative test: confirm compare_golden_arrays catches a 5 m altitude bias
        rep_fail = compare_golden_arrays(
            hcat(t_arr, x_arr, alt_arr .+ 5.0),
            hcat(t_arr, x_ref, alt_ref);
            col_names=["time", "north_m", "alt_m"],
            tol=GoldenTolerance(atol=1.0, rtol=1e-4),
        )
        @test !rep_fail.passed
    end
end
