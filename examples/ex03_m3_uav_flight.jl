# M3 Showcase: 6-DOF Fixed-Wing UAV Closed-Loop Flight Simulation (Case 10)
# Run: julia --project=. examples/ex03_m3_uav_flight.jl

using OrdinaryDiffEqTsit5
using ASL

function run_uav_flight()
    # UAV physical model
    mp = MassProperties(25.0, 2.2, 3.5, 4.8; Ixz=0.15)
    geom = AeroGeometry(; S=0.85, b=2.8, c_bar=0.32)
    aero = LinearAeroModel(
        geom;
        CL0=0.25, CLa=5.2, CLq=4.5, CLde=0.45,
        CD0=0.032, k_ind=0.045,
        Cm0=0.04, Cma=-0.75, Cmq=-14.0, Cmde=-1.2,
        Clb=-0.09, Clp=-0.50, Clda=0.20,
        Cnb=0.10, Cnr=-0.16, Cndr=-0.08,
    )
    eng = SimpleJetEngine(; T_max_sl=120.0, n_rho=0.7, tsfc=1.8e-5)
    model = AircraftModel(mp, aero, eng)

    # Initial condition: 500 m altitude, 35 m/s airspeed, slight roll & pitch perturbation
    s0 = RigidBodyState(;
        pos_n=Vec3(0.0, 0.0, -500.0),
        vel_b=Vec3(35.0, 0.0, 1.0),
        euler=EulerAngles(deg2rad(10.0), deg2rad(2.0), 0.0),
        omega_b=Vec3(0.0, 0.0, 0.0),
    )

    # Simple continuous attitude & airspeed hold control law
    alt_cmd = 550.0
    V_cmd   = 38.0
    function uav_control(s::RigidBodyState, t::Real)
        e = state_euler(s)
        alt = -s.pos_n[3]
        V = hypot(s.vel_b[1], s.vel_b[2], s.vel_b[3])

        # Outer altitude loop -> pitch command (clamped ±12 deg)
        θ_cmd = clamp(0.004 * (alt_cmd - alt), deg2rad(-12.0), deg2rad(12.0))
        # Inner pitch & roll attitude stabilizers with rate damping
        δe = clamp(-1.8 * (θ_cmd - e.theta) + 0.35 * s.omega_b[2], deg2rad(-20.0), deg2rad(20.0))
        δa = clamp(-1.5 * e.phi - 0.30 * s.omega_b[1], deg2rad(-20.0), deg2rad(20.0))
        δr = clamp(-0.25 * s.omega_b[3], deg2rad(-15.0), deg2rad(15.0))
        throttle = clamp(0.35 + 0.08 * (V_cmd - V), 0.0, 1.0)
        return ControlDeflections(; aileron=δa, elevator=δe, rudder=δr), throttle
    end

    p = (model=model, control_fn=uav_control)
    prob = ODEProblem(aircraft_rhs!, collect(pack_state(s0)), (0.0, 30.0), p)
    sol = solve(prob, Tsit5(); reltol=1e-7, abstol=1e-9, saveat=5.0)

    println("t [s]  |  N [m]   |  Alt [m] |  V [m/s] |  φ [deg] |  θ [deg]")
    println("-------+----------+----------+----------+----------+---------")
    for (t, u) in zip(sol.t, sol.u)
        s = unpack_state(u)
        e = state_euler(s)
        V = hypot(s.vel_b[1], s.vel_b[2], s.vel_b[3])
        println(
            lpad(round(t; digits=1), 6), " | ",
            lpad(round(s.pos_n[1]; digits=1), 8), " | ",
            lpad(round(-s.pos_n[3]; digits=2), 8), " | ",
            lpad(round(V; digits=2), 8), " | ",
            lpad(round(rad2deg(e.phi); digits=2), 8), " | ",
            lpad(round(rad2deg(e.theta); digits=2), 7),
        )
    end
end

run_uav_flight()
