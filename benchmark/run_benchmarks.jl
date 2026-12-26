# Performance Regression Benchmark Suite for ASL.jl
# Monitors nanosecond-level latency and zero-allocation redlines on core hot paths.
# Usage: julia --project=. benchmark/run_benchmarks.jl [--save-baseline]

using ASL
using LinearAlgebra
using StaticArrays
using Statistics

struct BenchEntry
    name::String
    median_ns::Float64
    p99_ns::Float64
    alloc_bytes::Int
    zero_alloc_required::Bool
end

# Typed Ref barrier prevents LLVM dead-code elimination without Ref{Any} boxing
@noinline function _timed_batch(f::F, args_ref::Base.RefValue{T}, sink::Base.RefValue{RT}, iters::Int) where {F,T<:Tuple,RT}
    t0 = time_ns()
    for _ in 1:iters
        a = args_ref[]
        sink[] = f(a...)
    end
    t1 = time_ns()
    return Float64(t1 - t0) / iters
end

function _bench_fn(
    name::String,
    f::F,
    args...;
    samples::Int=500,
    iters_per_sample::Int=200,
    zero_alloc_required::Bool=true,
) where {F}
    # Warmup & compilation
    val0 = f(args...)
    f(args...)
    alloc_bytes = @allocated f(args...)

    # Batched inner loop amortizes time_ns() quantization and prevents DCE (0 B loop overhead)
    args_ref = Ref(args)
    sink = Ref(val0)
    _timed_batch(f, args_ref, sink, 2)
    lat_ns = Vector{Float64}(undef, samples)
    for i in 1:samples
        lat_ns[i] = _timed_batch(f, args_ref, sink, iters_per_sample)
    end
    sort!(lat_ns)
    med = median(lat_ns)
    p99 = lat_ns[clamp(ceil(Int, 0.99 * samples), 1, samples)]
    return BenchEntry(name, med, p99, alloc_bytes, zero_alloc_required)
end

function run_benchmarks(;
    samples::Int=500,
    iters_per_sample::Int=200,
    save_baseline::Bool=false,
    quiet::Bool=false,
)
    results = BenchEntry[]

    # Core & Geodesy
    eul = EulerAngles(0.1, -0.05, 0.4)
    push!(results, _bench_fn("isa_atmosphere", isa_atmosphere, 5000.0; samples=samples, iters_per_sample=iters_per_sample))
    push!(results, _bench_fn("dcm_b_from_n", dcm_b_from_n, eul; samples=samples, iters_per_sample=iters_per_sample))
    push!(results, _bench_fn("quat_n_from_b", quat_n_from_b, eul; samples=samples, iters_per_sample=iters_per_sample))
    push!(results, _bench_fn("lla_to_ecef", lla_to_ecef, GeodeticPosition(deg2rad(37.0), deg2rad(-122.0), 1000.0); samples=samples, iters_per_sample=iters_per_sample))

    # 6-DOF Aircraft RHS (LinearAeroModel, TableAeroModel & in-place aircraft_rhs!)
    f16_lin = f16_benchmark_model()
    f16_tbl = f16_nonlinear_table_model()
    x0 = pack_state(RigidBodyState(
        pos_n=ASL.Vec3(0.0, 0.0, -3000.0),
        vel_b=ASL.Vec3(180.0, 2.0, 8.0),
        euler=EulerAngles(0.05, 0.04, 0.2),
        omega_b=ASL.Vec3(0.01, -0.02, 0.01),
    ))
    ctrl = ControlDeflections(aileron=0.01, elevator=-0.03, rudder=0.005)
    push!(results, _bench_fn("aircraft_rhs (LinearAeroModel)", aircraft_rhs, x0, f16_lin, ctrl, 0.6, 0.0; samples=samples, iters_per_sample=iters_per_sample))
    push!(results, _bench_fn("aircraft_rhs (TableAeroModel)", aircraft_rhs, x0, f16_tbl, ctrl, 0.6, 0.0; samples=samples, iters_per_sample=iters_per_sample))
    du_buf = Vector{Float64}(undef, 13)
    u_buf = collect(Float64, x0)
    p_lin = (model=f16_lin, control_fn=(s, t) -> (ctrl, 0.6))
    push!(results, _bench_fn("aircraft_rhs! (LinearAeroModel)", aircraft_rhs!, du_buf, u_buf, p_lin, 0.0; samples=samples, iters_per_sample=iters_per_sample))

    # Navigation & Wind
    ins = INSState(pos_n=ASL.Vec3(0.0, 0.0, -1000.0), vel_n=ASL.Vec3(60.0, 0.0, 0.0))
    f_m = ASL.Vec3(0.1, 0.0, -G0)
    w_m = ASL.Vec3(0.01, -0.01, 0.02)
    push!(results, _bench_fn("ins_propagate", ins_propagate, ins, f_m, w_m, 0.01; samples=samples, iters_per_sample=iters_per_sample))

    dryden = DrydenTurbulence(W20=15.4, wingspan=11.0, sigma_high=2.0)
    ds = DrydenState()
    push!(results, _bench_fn("step_dryden", step_dryden, dryden, ds, 60.0, 500.0, 0.01; samples=samples, iters_per_sample=iters_per_sample))

    mb = MicroburstModel(ASL.Vec3(500.0, 0.0, 0.0), 300.0, 400.0, 15.0)
    push!(results, _bench_fn("microburst_wind_ned", microburst_wind_ned, mb, ASL.Vec3(450.0, 20.0, -120.0); samples=samples, iters_per_sample=iters_per_sample))

    # Additional zero-allocation physics redlines (B5-P2-14)
    gear = tricycle_gear()
    s_gnd = RigidBodyState(pos_n=ASL.Vec3(0.0, 0.0, -1.1), vel_b=ASL.Vec3(20.0, 0.2, 0.0))
    gc_dn = GearControls(deployed=true)
    push!(results, _bench_fn("landing_gear_wrench", landing_gear_wrench, gear, s_gnd, gc_dn; samples=samples, iters_per_sample=iters_per_sample))
    r_ecef = lla_to_ecef(GeodeticPosition(deg2rad(39.0), deg2rad(-77.5), 1000.0))
    push!(results, _bench_fn("gravity_j2_j3_ecef", gravity_j2_j3_ecef, r_ecef; samples=samples, iters_per_sample=iters_per_sample))
    push!(results, _bench_fn("igrf_magnetic_field", igrf_magnetic_field, GeodeticPosition(deg2rad(39.0), deg2rad(-77.5), 100.0); samples=samples, iters_per_sample=iters_per_sample))
    slosh_m = FuelSloshModel()
    slosh_st = FuelSloshState(0.05, -0.03, 0.0, 0.0, 150.0)
    push!(results, _bench_fn("fuel_slosh_rhs", fuel_slosh_rhs, slosh_m, slosh_st, ASL.Vec3(0.2, 0.5, -G0), 850.0; samples=samples, iters_per_sample=iters_per_sample))
    cd_p = LookupTable(([0.2, 2.0],), [0.2, 0.3]; axis_names=("mach",))
    proj_m = ProjectileModel(MassProperties(43.5, 0.145, 1.85, 1.85), 0.155; CD_table=cd_p, CL_alpha_table=cd_p, CM_alpha_table=cd_p)
    push!(results, _bench_fn("projectile_rhs", projectile_rhs, pack_state(RigidBodyState(pos_n=ASL.Vec3(0.0, 0.0, -100.0), vel_b=ASL.Vec3(450.0, 0.0, -5.0))), proj_m; samples=samples, iters_per_sample=iters_per_sample))

    # Guidance
    push!(results, _bench_fn("l1_guidance_accel", l1_guidance_accel,
        ASL.Vec3(10.0, 20.0, -100.0), ASL.Vec3(25.0, 2.0, 0.0), ASL.Vec3(100.0, 0.0, -100.0); samples=samples, iters_per_sample=iters_per_sample))

    # Control Allocation (allocates small SVector/Matrix result struct)
    B_ca = @SMatrix [0.2 0.0 -0.1 0.05; 0.0 0.35 0.0 0.0; -0.05 0.0 0.25 -0.02]
    v_cmd = ASL.Vec3(0.1, -0.05, 0.02)
    u_min = @SVector fill(-0.4, 4)
    u_max = @SVector fill(0.4, 4)
    push!(results, _bench_fn("allocate_weighted_pinv",
        (B, v, lo, hi) -> allocate_weighted_pinv(B, v; u_min=lo, u_max=hi),
        B_ca, v_cmd, u_min, u_max; samples=samples, iters_per_sample=iters_per_sample, zero_alloc_required=false))

    if !quiet
        println("| Benchmark | Median (ns) | P99 (ns) | Alloc (B) | Redline |")
        println("| --- | ---: | ---: | ---: | --- |")
    end
    all_ok = true
    for r in results
        ok = !r.zero_alloc_required || r.alloc_bytes == 0
        all_ok &= ok
        if !quiet
            status = r.zero_alloc_required ? (ok ? "PASS (0 B)" : "FAIL ($(r.alloc_bytes) B)") : "INFO"
            println("| $(r.name) | $(round(r.median_ns; digits=1)) | $(round(r.p99_ns; digits=1)) | $(r.alloc_bytes) | $status |")
        end
    end

    if save_baseline
        out = joinpath(@__DIR__, "baseline.md")
        cpu_model = try
            Sys.cpu_info()[1].model
        catch
            "unknown"
        end
        open(out, "w") do io
            println(io, "# ASL.jl Performance Regression Baseline\n")
            println(io, "- Julia: `$(VERSION)`")
            println(io, "- OS / Arch: `$(Sys.KERNEL)` / `$(Sys.ARCH)`")
            println(io, "- CPU: `$(cpu_model)` (`$(Sys.CPU_THREADS)` logical cores, `Threads.nthreads() = $(Threads.nthreads())`)")
            println(io, "- Methodology: batched inner loop (`samples=$(samples)`, `iters_per_sample=$(iters_per_sample)`) with accumulator sink\n")
            println(io, "| Benchmark | Median (ns) | P99 (ns) | Alloc (B) | Redline |")
            println(io, "| --- | ---: | ---: | ---: | --- |")
            for r in results
                ok = !r.zero_alloc_required || r.alloc_bytes == 0
                status = r.zero_alloc_required ? (ok ? "PASS (0 B)" : "FAIL ($(r.alloc_bytes) B)") : "INFO"
                println(io, "| $(r.name) | $(round(r.median_ns; digits=1)) | $(round(r.p99_ns; digits=1)) | $(r.alloc_bytes) | $status |")
            end
        end
        quiet || println("\nSaved baseline to $out")
    end

    return (results=results, all_zero_alloc_passed=all_ok)
end

if abspath(PROGRAM_FILE) == @__FILE__
    save_flag = "--save-baseline" in ARGS
    res = run_benchmarks(; save_baseline=save_flag)
    res.all_zero_alloc_passed || exit(1)
end
