using Test
using LinearAlgebra
using StaticArrays
using ForwardDiff
using ASL

function _make_m6_aircraft()
    mass = MassProperties(1200.0, 1285.0, 1825.0, 2667.0; Ixz=0.0)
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

function _central_fd_jacobian(f, x::AbstractVector; eps_step::Float64=1e-6)
    y0 = f(x)
    m, n = length(y0), length(x)
    J = Matrix{Float64}(undef, m, n)
    for j in 1:n
        h = eps_step * max(1.0, abs(x[j]))
        xp = collect(Float64, x); xp[j] += h
        xm = collect(Float64, x); xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    end
    return J
end

@testset "M6 Differentiability, Trim, Linearization & Envelope" begin
    ac = _make_m6_aircraft()

    @testset "Full-Chain ForwardDiff Compatibility" begin
        # 1. Atmosphere & geodesy
        d_rho_dh = ForwardDiff.derivative(h -> isa_atmosphere(h).density, 2500.0)
        fd_rho = (isa_atmosphere(2500.5).density - isa_atmosphere(2499.5).density)
        @test isapprox(d_rho_dh, fd_rho; rtol=1e-6)

        d_g = ForwardDiff.gradient(v -> gravity_wgs84(v[1], v[2]), [0.6, 5000.0])
        @test d_g[2] < 0.0
        @test isapprox(d_g[1], (gravity_wgs84(0.6 + 1e-6, 5000.0) - gravity_wgs84(0.6 - 1e-6, 5000.0)) / 2e-6; rtol=1e-6)

        # 2. LookupTable 2D AD
        tbl = LookupTable(([0.0, 1.0, 2.0], [0.0, 1000.0, 2000.0]), [1.0 0.9 0.8; 1.2 1.1 1.0; 1.4 1.3 1.2])
        grad_tbl = ForwardDiff.gradient(x -> tbl(x[1], x[2]), [0.5, 500.0])
        @test isapprox(grad_tbl[1], 0.2; atol=1e-12)
        @test isapprox(grad_tbl[2], -1e-4; atol=1e-12)

        # 3. Full 6-DOF aircraft_rhs AD vs central finite differences (states & controls)
        s0 = RigidBodyState(
            pos_n=Vec3(0.0, 0.0, -1000.0),
            vel_b=Vec3(65.0, 1.5, 3.2),
            euler=EulerAngles(0.08, 0.05, 0.2),
            omega_b=Vec3(0.02, -0.01, 0.03),
        )
        u0 = pack_state(s0)
        ctrl0 = ControlDeflections(aileron=0.02, elevator=-0.04, rudder=0.01)
        th0 = 0.45

        J_u_ad = ForwardDiff.jacobian(u -> aircraft_rhs(SVector{13}(u), ac, ctrl0, th0), u0)
        J_u_fd = _central_fd_jacobian(u -> aircraft_rhs(SVector{13}(u), ac, ctrl0, th0), u0)
        @test isapprox(J_u_ad, J_u_fd; rtol=1e-5, atol=1e-6)

        J_c_ad = ForwardDiff.jacobian(c -> aircraft_rhs(u0, ac, ControlDeflections(aileron=c[1], elevator=c[2], rudder=c[3]), c[4]), SVector(0.02, -0.04, 0.01, th0))
        J_c_fd = _central_fd_jacobian(c -> aircraft_rhs(u0, ac, ControlDeflections(aileron=c[1], elevator=c[2], rudder=c[3]), c[4]), [0.02, -0.04, 0.01, th0])
        @test isapprox(J_c_ad, J_c_fd; rtol=1e-5, atol=1e-6)

        # 4. Landing gear AD compatibility while compressed on runway
        gear = tricycle_gear()
        ac_gear = AircraftModel(ac.mass, ac.aero, ac.propulsion, gear)
        s_gnd = RigidBodyState(pos_n=Vec3(0.0, 0.0, -1.1), vel_b=Vec3(25.0, 0.5, 0.0), euler=EulerAngles(0.0, 0.0, 0.0))
        J_gnd = ForwardDiff.jacobian(u -> aircraft_rhs(SVector{13}(u), ac_gear, ctrl0, 0.5; ground_elevation=0.0), pack_state(s_gnd))
        @test all(isfinite, J_gnd)
    end

    @testset "Nonlinear Trim (Level, Climb, Coordinated Turn, Pull-Up)" begin
        # 1. Steady wings-level cruise
        tr_lvl = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)
        @test tr_lvl.converged
        @test tr_lvl.residual_norm < 1e-10
        @test isapprox(tr_lvl.euler.phi, 0.0; atol=1e-10)
        @test isapprox(tr_lvl.euler.theta, tr_lvl.alpha; atol=1e-10)
        @test isapprox(tr_lvl.controls.aileron, 0.0; atol=1e-10)
        @test isapprox(tr_lvl.controls.rudder, 0.0; atol=1e-10)
        @test isapprox(tr_lvl.load_factor, 1.0; atol=1e-8)
        @test 0.0 < tr_lvl.throttle < 1.0

        # Verify open-loop ODE simulation stays at trim
        sol_hold = simulate_aircraft(
            ac, tr_lvl.state, (0.0, 2.0);
            step_control=(cs, s, t, dt) -> (tr_lvl.controls, tr_lvl.throttle, GearControls(deployed=false), cs),
            dt_ctrl=0.1,
        )
        s_end = unpack_state(sol_hold.u[end])
        @test isapprox(norm(s_end.vel_b), 60.0; atol=1e-3)
        @test isapprox(-s_end.pos_n[3], 1000.0; atol=1e-2)

        # 2. Steady climb (gamma = +5 deg)
        γ_climb = deg2rad(5.0)
        tr_clb = trim_aircraft(ac; airspeed=60.0, altitude=1000.0, gamma=γ_climb)
        @test tr_clb.converged
        @test tr_clb.residual_norm < 1e-10
        @test tr_clb.throttle > tr_lvl.throttle # climbing requires more thrust
        @test isapprox(tr_clb.euler.theta - tr_clb.alpha, γ_climb; atol=1e-10)
        v_ned_clb = dcm_n_from_b(tr_clb.euler) * tr_clb.state.vel_b
        @test isapprox(-v_ned_clb[3], 60.0 * sin(γ_climb); atol=1e-8)

        # 3. Steady coordinated turn by turn_rate (3 deg/s standard-rate turn)
        ψ̇_cmd = deg2rad(3.0)
        tr_turn = trim_aircraft(ac; airspeed=60.0, altitude=1000.0, turn_rate=ψ̇_cmd)
        @test tr_turn.converged
        @test tr_turn.residual_norm < 1e-10
        φ_expected = atan(ψ̇_cmd * 60.0 / G0)
        @test isapprox(tr_turn.euler.phi, φ_expected; atol=2e-2) # exact includes small aero sideforce
        @test isapprox(tr_turn.load_factor, 1.0 / cos(tr_turn.euler.phi); rtol=1e-2)
        @test tr_turn.throttle > tr_lvl.throttle

        # 4. Steady coordinated turn by fixed bank_angle (30 deg)
        φ_cmd = deg2rad(30.0)
        tr_bank = trim_aircraft(ac; airspeed=60.0, altitude=1000.0, bank_angle=φ_cmd)
        @test tr_bank.converged
        @test tr_bank.residual_norm < 1e-10
        @test isapprox(tr_bank.euler.phi, φ_cmd; atol=1e-12)
        @test isapprox(tr_bank.turn_rate, G0 * tan(φ_cmd) / 60.0; rtol=2e-2)
        @test isapprox(tr_bank.load_factor, 1.0 / cos(φ_cmd); rtol=1e-2)

        # 5. Symmetric 1.8g pull-up
        tr_pull = trim_aircraft(ac; airspeed=70.0, altitude=1000.0, load_factor=1.8)
        @test tr_pull.converged
        @test tr_pull.residual_norm < 1e-10
        @test isapprox(tr_pull.load_factor, 1.8; atol=1e-8)
        @test tr_pull.alpha > tr_lvl.alpha
        @test tr_pull.state.omega_b[2] > 0.0
    end

    @testset "Exact AD Linearization & Modal Analysis" begin
        tr = trim_aircraft(ac; airspeed=60.0, altitude=1000.0)
        lin = linearize_aircraft(ac, tr)

        @test size(lin.A) == (12, 12)
        @test size(lin.B) == (12, 4)
        @test size(lin.C) == (12, 12)
        @test size(lin.D) == (12, 4)
        @test size(lin.A_lon) == (4, 4)
        @test size(lin.B_lon) == (4, 2)
        @test size(lin.A_lat) == (4, 4)
        @test size(lin.B_lat) == (4, 2)

        # Verify A and B match central finite differences of 12-state Euler RHS
        A_fd = _central_fd_jacobian(x -> aircraft_rhs_euler12(x, lin.u0, ac), lin.x0)
        B_fd = _central_fd_jacobian(u -> aircraft_rhs_euler12(lin.x0, u, ac), lin.u0)
        @test isapprox(lin.A, A_fd; rtol=1e-5, atol=1e-6)
        @test isapprox(lin.B, B_fd; rtol=1e-5, atol=1e-6)

        # Verify custom output_fn produces exact C, D
        out_fn = (x, u) -> SVector(hypot(x[1], x[2], x[3]), atan(x[3], x[1]), x[5], -x[12])
        lin_out = linearize_aircraft(ac, tr; output_fn=out_fn, output_names=[:Va, :alpha, :q, :alt])
        @test size(lin_out.C) == (4, 12)
        @test size(lin_out.D) == (4, 4)
        @test lin_out.output_names == [:Va, :alpha, :q, :alt]
        @test isapprox(lin_out.C[4, 12], -1.0; atol=1e-12)

        # Modal analysis on statically stable fixed-wing aircraft
        modes = analyze_modes(lin)
        @test modes.short_period !== nothing
        @test modes.phugoid !== nothing
        @test modes.dutch_roll !== nothing
        @test modes.roll_subsidence !== nothing
        @test modes.spiral !== nothing

        @test modes.short_period.stable
        @test modes.phugoid.stable
        @test modes.dutch_roll.stable
        @test modes.roll_subsidence.stable
        @test modes.short_period.wn > modes.phugoid.wn
        @test abs(real(modes.roll_subsidence.eigenvalue)) > abs(real(modes.spiral.eigenvalue))
    end

    @testset "Flight-Envelope Batch Linearization & Gain-Scheduling Tables" begin
        Vs = [45.0, 60.0, 75.0]
        hs = [0.0, 2000.0, 4000.0]
        grid = linearize_envelope(ac, Vs, hs)

        @test all(grid.converged)
        @test size(grid.points) == (3, 3)
        # Higher airspeed at same altitude requires smaller trim alpha
        @test grid.points[3, 1].trim.alpha < grid.points[1, 1].trim.alpha
        # Higher altitude at same TAS has lower dynamic pressure -> larger trim alpha
        @test grid.points[2, 3].trim.alpha > grid.points[2, 1].trim.alpha

        # Build trim feedforward tables and custom gain schedule
        trim_tbls = schedule_trim_tables(grid)
        @test isapprox(trim_tbls.alpha(60.0, 2000.0), grid.points[2, 2].trim.alpha; atol=1e-12)
        @test isapprox(trim_tbls.elevator(60.0, 2000.0), grid.points[2, 2].trim.controls.elevator; atol=1e-12)

        # Synthesize dynamic-pressure-scheduled pitch & roll damper gains from linearized B matrices
        sched = build_gain_schedule(grid, pt -> begin
            M_de = pt.linear.B_lon[3, 1] # ∂q̇/∂δe (negative)
            L_da = pt.linear.B_lat[2, 1] # ∂ṗ/∂δa (positive)
            (Kq=-2.0 / abs(M_de), Kp=3.0 / abs(L_da))
        end)
        g_mid = evaluate_gain_schedule(sched, 60.0, 2000.0)
        @test g_mid.Kq < 0.0
        @test g_mid.Kp > 0.0

        # Zero-allocation lookup & AD compatibility through gain schedule
        assert_zero_alloc((s, v, h) -> evaluate_gain_schedule(s, v, h), sched, 55.0, 1500.0)
        dKq = ForwardDiff.gradient(x -> sched.Kq(x[1], x[2]), [55.0, 1500.0])
        @test all(isfinite, dKq)

        # B5-P1-16: Non-zero wind with load_factor pull-up trim throws ArgumentError
        @test_throws ArgumentError trim_aircraft(ac, TrimCondition(airspeed=60.0, altitude=1000.0, load_factor=2.0); wind_n=Vec3(20.0, 0.0, 0.0))

        # B5-P1-20: Duplicate grid points in linearize_envelope throw ArgumentError
        @test_throws ArgumentError linearize_envelope(ac, [50.0, 50.0], [500.0, 1000.0])

        # B5-P2-03: TrimCondition{Float32} converts cleanly without MethodError
        tr32 = trim_aircraft(ac, TrimCondition(airspeed=60.0f0, altitude=1000.0f0, gamma=0.0f0, beta=0.0f0, turn_rate=0.0f0, heading=0.0f0, flaps=0.0f0, speedbrake=0.0f0))
        @test tr32.converged
    end
end
