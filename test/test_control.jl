@testset "Classical Control & Frequency Analysis" begin
    # Standard transfer function building blocks
    G1 = first_order_lag(2.0, 0.5)
    @test isapprox(dcgain(G1)[1], 2.0; atol=1e-12)
    @test isapprox(poles(G1)[1], -2.0; atol=1e-12)

    # Classic underdamped second-order system: wn = 4 rad/s, zeta = 0.5
    # Theoretical overshoot = exp(-pi * zeta / sqrt(1 - zeta^2)) * 100 ≈ 16.303%
    # Theoretical peak time = pi / (wn * sqrt(1 - zeta^2)) ≈ 0.9069 s
    G2 = second_order_system(4.0, 0.5)
    m2 = step_metrics(G2; tfinal=5.0)
    expected_os = exp(-π * 0.5 / sqrt(1 - 0.5^2)) * 100.0
    expected_tp = π / (4.0 * sqrt(1 - 0.5^2))
    @test isapprox(m2.steady_state, 1.0; atol=1e-3)
    @test isapprox(m2.overshoot_pct, expected_os; atol=0.5)
    @test isapprox(m2.peak_time, expected_tp; atol=0.05)
    @test m2.rise_time > 0.0 && m2.settling_time > m2.peak_time

    # Lead-lag & washout filter
    C_ll = lead_lag(1.5, 0.2, 0.05)
    @test isapprox(dcgain(C_ll)[1], 1.5; atol=1e-12)
    W = washout_filter(1.0)
    @test isapprox(dcgain(W)[1], 0.0; atol=1e-12)

    # Frequency margins & Bode data on 3rd-order open-loop plant: L(s) = 10 / (s + 1)^3
    # At w = sqrt(3), phase = -180 deg, |L| = 10 / 8 = 1.25 -> wait, use K = 4 so GM = 8/4 = 2.0 (6.02 dB)
    L = tf([4.0], [1.0, 3.0, 3.0, 1.0])
    fm = frequency_margins(L)
    @test isapprox(fm.gain_margin_linear, 2.0; atol=1e-3)
    @test isapprox(fm.gain_margin_db, 20.0 * log10(2.0); atol=1e-2)
    @test isapprox(fm.w_gm, sqrt(3.0); atol=1e-3)
    @test fm.phase_margin_deg > 0.0

    w_grid = 10 .^ range(-1, 2; length=40)
    bd = bode_data(L, w_grid)
    @test length(bd.w) == 40 && length(bd.mag_db) == 40 && length(bd.phase_deg) == 40
    @test isapprox(bd.mag[1], 4.0 / (1 + 0.1^2)^(3/2); atol=1e-4)

    # B5-P1-14: MIMO systems must throw ArgumentError for SISO frequency_margins / bode_data
    sys_mimo = ss([-1.0 0.0; 0.0 -2.0], [1.0 0.0; 0.0 1.0], [1.0 0.0; 0.0 1.0], zeros(2, 2))
    @test_throws ArgumentError frequency_margins(sys_mimo)
    @test_throws ArgumentError bode_data(sys_mimo, w_grid)

    # Continuous PID + closed-loop feedback
    C_pid = pid_tf(2.0, 1.0, 0.2; Tf=0.02)
    G_plant = second_order_system(3.0, 0.3)
    T_cl = feedback(C_pid * G_plant, 1)
    @test all(real.(poles(T_cl)) .< 0.0)
    @test isapprox(dcgain(T_cl)[1], 1.0; atol=1e-10)

    # Discrete PID controller: saturation, anti-windup, external rate feedback & zero alloc
    ctrl = PIDController(; kp=2.0, ki=1.0, kd=0.5, tf=0.05, u_min=-1.0, u_max=1.0)
    st = PIDState()
    u1, st1 = step_pid(ctrl, st, 10.0, 0.01)
    @test u1 == 1.0 # saturated
    # Conditional integration freezes integrator when saturated and pushing further
    @test st1.integrator == 0.0

    # Back-calculation anti-windup variant
    ctrl_bc = PIDController(; kp=1.0, ki=2.0, kd=0.0, u_min=-0.5, u_max=0.5, kb=1.0)
    u_bc, st_bc = step_pid(ctrl_bc, PIDState(), 2.0, 0.01)
    @test u_bc == 0.5
    @test st_bc.integrator < 2.0 * 2.0 * 0.01

    # Measurement rate feedback (no derivative kick)
    ctrl_rate = PIDController(; kp=2.0, ki=0.0, kd=0.5)
    u_rate, _ = step_pid(ctrl_rate, PIDState(), 1.0, 0.01; measurement_rate=0.4)
    @test isapprox(u_rate, 2.0 * 1.0 - 0.5 * 0.4; atol=1e-14)

    # Zero-allocation check on discrete PID step
    assert_zero_alloc(step_pid, ctrl, st1, 0.2, 0.01)
    assert_zero_alloc((c, s, e, dt, r) -> step_pid(c, s, e, dt; measurement_rate=r), ctrl_rate, st1, 0.2, 0.01, 0.1)

    # P0-12: Negative-gain loop (ki < 0) conditional anti-windup
    ctrl_neg = PIDController(; kp=-1.0, ki=-1.0, kd=0.0, u_min=-0.5, u_max=0.5)
    u_neg1, st_neg1 = step_pid(ctrl_neg, PIDState(), -2.0, 0.1)
    @test u_neg1 == 0.5
    @test st_neg1.integrator == 0.0  # frozen because delta_i = (-1)*(-2)*0.1 > 0 pushes higher
    u_neg2, st_neg2 = step_pid(ctrl_neg, st_neg1, 0.2, 0.1)
    @test st_neg2.integrator < 0.0   # immediately unwinds when error reverses within linear band
    # Also verify that even when still saturated high (e = +0.2 with positive pre-loaded integrator),
    # a reversing error still integrates downward rather than freezing
    st_pre = PIDState(1.0, -2.0, 0.0, true)
    _, st_neg3 = step_pid(ctrl_neg, st_pre, 0.2, 0.1)
    @test st_neg3.integrator < st_pre.integrator

    # dt validation & ForwardDiff compatibility
    @test_throws ArgumentError step_pid(ctrl, st, 1.0, -0.01)
    u_hold, st_hold = step_pid(ctrl, st1, 0.5, 0.0)
    @test st_hold.integrator == st1.integrator
    d_pid = ASL.ForwardDiff.derivative(e -> step_pid(ctrl, PIDState(), e, 0.01)[1], 0.1)
    @test isapprox(d_pid, 2.0 + 1.0 * 0.01; atol=1e-12)
end
