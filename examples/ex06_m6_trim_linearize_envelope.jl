# Example 06 (M6): Nonlinear Trim, Exact AD Linearization, Modal Analysis & Gain Scheduling

using LinearAlgebra
using Printf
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

    println("=== 1. Nonlinear Trim Across Flight Regimes ===")
    regimes = [
        ("Level Cruise (60 m/s, 1000 m)",    TrimCondition(airspeed=60.0, altitude=1000.0)),
        ("5° Climb (60 m/s, 1000 m)",        TrimCondition(airspeed=60.0, altitude=1000.0, gamma=deg2rad(5.0))),
        ("30° Bank Turn (60 m/s, 1000 m)",   TrimCondition(airspeed=60.0, altitude=1000.0, bank_angle=deg2rad(30.0))),
        ("1.8g Pull-Up (70 m/s, 1000 m)",    TrimCondition(airspeed=70.0, altitude=1000.0, load_factor=1.8)),
    ]
    for (label, cond) in regimes
        tr = trim_aircraft(ac, cond)
        @printf(
            "%-32s | conv=%-5s | α=%5.2f° | δe=%6.2f° | δt=%.3f | nz=%.2fg | |r|=%.1e\n",
            label, tr.converged, rad2deg(tr.alpha), rad2deg(tr.controls.elevator),
            tr.throttle, tr.load_factor, tr.residual_norm,
        )
    end

    println("\n=== 2. Exact AD Linearization & Classical Modes (60 m/s, 1000 m) ===")
    tr0 = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)
    lin0 = linearize_aircraft(ac, tr0)
    modes = analyze_modes(lin0)
    for m in modes.all_modes
        @printf(
            "%-16s | λ = %8.4f %+8.4fi | ωn = %6.3f rad/s | ζ = %6.3f | T = %6.2f s | stable=%s\n",
            string(m.name), real(m.eigenvalue), imag(m.eigenvalue), m.wn, m.zeta, m.period, m.stable,
        )
    end

    println("\n=== 3. Flight-Envelope Sweep & Gain-Scheduling Tables ===")
    Vs = [45.0, 55.0, 65.0, 75.0]
    hs = [0.0, 1500.0, 3000.0, 4500.0]
    grid = linearize_envelope(ac, Vs, hs)
    println("Converged grid points: $(count(grid.converged)) / $(length(grid.converged))")

    trim_tbls = schedule_trim_tables(grid)
    gain_sched = build_gain_schedule(grid, pt -> begin
        M_de = pt.linear.B_lon[3, 1]
        L_da = pt.linear.B_lat[2, 1]
        (Kq=-2.5 / abs(M_de), Kp=3.5 / abs(L_da))
    end)

    V_q, h_q = 58.0, 2200.0
    ff = evaluate_gain_schedule(trim_tbls, V_q, h_q)
    gs = evaluate_gain_schedule(gain_sched, V_q, h_q)
    @printf(
        "Interpolated at (V=%.1f m/s, h=%.0f m): α_ff=%.2f°, δe_ff=%.2f°, δt_ff=%.3f | Kq=%.4f, Kp=%.4f\n",
        V_q, h_q, rad2deg(ff.alpha), rad2deg(ff.elevator), ff.throttle, gs.Kq, gs.Kp,
    )
end

main()
