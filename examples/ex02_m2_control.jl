# M2 Showcase: Classical Control, Step Performance, Bode/Margins & Pitch Control Loop
# Run: julia --project=. examples/ex02_m2_control.jl

using ASL

println("=== 1. Open-Loop Pitch Short-Period Plant & Stability Margins ===")
# Simplified actuator + short-period pitch-rate transfer function:
# G_act(s) = 1 / (0.05 s + 1), G_q(s) = 12 / (s^2 + 2.4 s + 9)
G_act = first_order_lag(1.0, 0.05)
G_q   = second_order_system(3.0, 0.4; K=12.0 / 9.0)
G_theta = G_act * G_q * tf([1.0], [1.0, 0.0]) # pitch attitude = integral of q

C_pitch = pid_tf(1.2, 0.25, 0.35; Tf=0.02)
L_open  = C_pitch * G_theta
T_cl    = feedback(L_open, 1)

fm = frequency_margins(L_open)
println("Gain Margin:  $(round(fm.gain_margin_db; digits=2)) dB at ω = $(round(fm.w_gm; digits=2)) rad/s")
println("Phase Margin: $(round(fm.phase_margin_deg; digits=2))° at ω = $(round(fm.w_pm; digits=2)) rad/s")

println("\n=== 2. Closed-Loop Pitch Step Performance ===")
sm = step_metrics(T_cl; tfinal=10.0)
println("Steady state:  $(round(sm.steady_state; digits=4))")
println("Rise time:     $(round(sm.rise_time; digits=3)) s")
println("Overshoot:     $(round(sm.overshoot_pct; digits=2)) %")
println("Settling time: $(round(sm.settling_time; digits=3)) s")

println("\n=== 3. Discrete Flight-Control PID Step Loop (Zero-Alloc) ===")
function run_discrete_pitch_loop()
    ctrl = PIDController(; kp=1.5, ki=0.3, kd=0.2, tf=0.02, u_min=-0.436, u_max=0.436)
    st = PIDState()
    θ, q = 0.0, 0.0
    θ_cmd = deg2rad(10.0)
    dt = 0.01
    for _ in 1:300
        u, st = step_pid(ctrl, st, θ_cmd - θ, dt; measurement_rate=q)
        q_dot = -2.4 * q - 9.0 * θ + 12.0 * u
        q += q_dot * dt
        θ += q * dt
    end
    return θ, θ_cmd
end

θ_final, θ_target = run_discrete_pitch_loop()
println("Final pitch angle after 3.0 s: $(round(rad2deg(θ_final); digits=2))° (target: $(round(rad2deg(θ_target); digits=2))°)")
