# Example 08 (M8): Declarative SystemGraph, C99 Codegen, FMI 2.0 FMU Export & Real-Time HIL

using Printf
using StaticArrays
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
    tr = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)

    println("=== 1. Declarative Multi-Physics SystemGraph Simulation ===")
    sys = compile_system(SystemGraph(
        [
            AirframeBlock(:uav, ac, tr.state),
            ActuatorBlock(:elev, FirstOrderActuator(tau=0.04); x0=tr.controls.elevator),
            SensorLagBlock(:gyro_q; tau=0.015, x0=0.0),
            GainLawBlock(:sas_q, (u, t) -> [tr.controls.elevator - 0.12 * u[1]], 1, 1),
        ],
        [
            SignalConnection(:uav, 12, :gyro_q, 1),
            SignalConnection(:gyro_q, 1, :sas_q, 1),
            SignalConnection(:sas_q, 1, :elev, 1),
            SignalConnection(:elev, 1, :uav, 2),
        ];
        defaults=Dict((:uav, 1) => tr.controls.aileron, (:uav, 3) => tr.controls.rudder, (:uav, 4) => tr.throttle),
    ))
    sol = simulate_system(sys, (0.0, 3.0))
    s_end = unpack_state(SVector{13}(system_state_slice(sys, sol, :uav, length(sol.u))))
    @printf("SystemGraph (%d states): final V = %.3f m/s, alt = %.2f m\n",
        sys.total_states, hypot(s_end.vel_b...), -s_end.pos_n[3])

    println("\n=== 2. FMI 2.0 Co-Simulation FMU Export & Real-Time HIL Benchmark ===")
    mktempdir() do tmp
        fmu = export_fmu(ac, joinpath(tmp, "asl_uav.fmu"); model_name="asl_uav", keep_staging=true)
        try
            println("FMU exported: $(fmu.fmu_path) (binary compiled = $(fmu.has_binary))")
            if fmu.has_binary
                hil = run_hil_benchmark(
                    fmu.so_path,
                    collect(Float64, tr.u),
                    [tr.controls.aileron, tr.controls.elevator, tr.controls.rudder, tr.throttle];
                    dt=0.005, steps=2000,
                )
                @printf("HIL 200Hz (dt=5.0 ms, %d ticks): mean = %.2f μs, p99 = %.2f μs, max = %.2f μs, overruns = %d\n",
                    hil.steps, hil.mean_step_us, hil.p99_step_us, hil.max_step_us, hil.overruns)
            end
        finally
            fmu.staging_dir !== nothing && rm(fmu.staging_dir; recursive=true, force=true)
        end
    end
end

main()
