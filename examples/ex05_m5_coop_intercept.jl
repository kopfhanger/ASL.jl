# M5 Showcase: Multi-Entity Cooperative Intercept Simulation (Case 14)
# Run: julia --project=. examples/ex05_m5_coop_intercept.jl

using OrdinaryDiffEqTsit5
using ASL

function run_coop_intercept()
    # Target UAV cruising North
    mp_t = MassProperties(30.0, 2.5, 4.0, 5.5)
    aero_t = LinearAeroModel(AeroGeometry(; S=1.0, b=3.0, c_bar=0.35); CLa=5.0, Cma=-0.7, Cmq=-12.0, Cmde=-1.1)
    model_t = AircraftModel(mp_t, aero_t, SimpleJetEngine(; T_max_sl=120.0))
    s_t0 = RigidBodyState(; pos_n=Vec3(600.0, 120.0, -500.0), vel_b=Vec3(40.0, 0.0, 0.0))

    # Interceptor chasing with 3D Proportional Navigation
    mp_i = MassProperties(20.0, 1.2, 2.5, 2.5)
    aero_i = LinearAeroModel(
        AeroGeometry(; S=0.45, b=1.6, c_bar=0.28);
        CL0=0.05, CLa=5.5, CLde=0.6, CD0=0.025, k_ind=0.04,
        Cm0=0.0, Cma=-0.8, Cmq=-10.0, Cmde=-1.8,
        Clp=-0.6, Clda=0.35, Cnb=0.05, Cnr=-0.35, Cndr=-0.5,
    )
    model_i = AircraftModel(mp_i, aero_i, SimpleJetEngine(; T_max_sl=220.0))
    s_i0 = RigidBodyState(; pos_n=Vec3(0.0, 0.0, -500.0), vel_b=Vec3(110.0, 0.0, 0.0))

    entities = [SimEntity(:target, model_t, s_t0), SimEntity(:interceptor, model_i, s_i0)]

    function coop_guidance(states, idx::Int, t::Real)
        s = states[idx]
        e = state_euler(s)
        if idx == 1
            δe = clamp(-1.2 * (0.02 - e.theta) + 0.3 * s.omega_b[2], deg2rad(-15.0), deg2rad(15.0))
            δa = clamp(-1.5 * e.phi - 0.3 * s.omega_b[1], deg2rad(-15.0), deg2rad(15.0))
            return ControlDeflections(; aileron=δa, elevator=δe), 0.35
        else
            a_cmd_n = proportional_navigation_accel(s, states[1]; N=4.0, g_comp=G0)
            a_cmd_b = dcm_b_from_n(e) * a_cmd_n
            V = max(s.vel_b[1], 30.0)
            q_cmd = -a_cmd_b[3] / V
            r_cmd = a_cmd_b[2] / V
            δa = clamp(-1.2 * e.phi - 0.25 * s.omega_b[1], deg2rad(-25.0), deg2rad(25.0))
            δr = clamp(-0.5 * (r_cmd - s.omega_b[3]), deg2rad(-25.0), deg2rad(25.0))
            δe = clamp(-0.5 * (q_cmd - s.omega_b[2]), deg2rad(-25.0), deg2rad(25.0))
            return ControlDeflections(; aileron=δa, elevator=δe, rudder=δr), 1.0
        end
    end

    cb = ContinuousCallback(
        (u, t, integrator) -> relative_geometry(entity_state(u, 2), entity_state(u, 1)).range - 15.0,
        integrator -> terminate!(integrator),
    )

    sol = simulate_world(entities, (0.0, 20.0); guidance_fn=coop_guidance, callback=cb, saveat=1.0)
    println("t [s]  | Range [m] | Closing Vc [m/s]")
    println("-------+-----------+-----------------")
    for (t, u) in zip(sol.t, sol.u)
        rg = relative_geometry(entity_state(u, 2), entity_state(u, 1))
        println(lpad(round(t; digits=2), 6), " | ", lpad(round(rg.range; digits=2), 9), " | ", lpad(round(rg.closing_speed; digits=2), 15))
    end
end

run_coop_intercept()
