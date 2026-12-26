# Flight Control PID: Continuous Transfer Function & Zero-Allocation Discrete Controller

"""
    pid_tf(Kp::Real, Ki::Real=0.0, Kd::Real=0.0; Tf::Real=0.0)

Construct a continuous-time PID transfer function:
``C(s) = K_p + \\frac{K_i}{s} + \\frac{K_d s}{T_f s + 1}``.
When `Kd != 0` and `Tf > 0`, a proper first-order derivative filter is used.
"""
function pid_tf(Kp::Real, Ki::Real=0.0, Kd::Real=0.0; Tf::Real=0.0)
    Tf >= 0 || throw(ArgumentError("Derivative filter time constant Tf must be non-negative"))
    kp, ki, kd, τ = float(Kp), float(Ki), float(Kd), float(Tf)

    C = tf([kp], [1.0])
    if !iszero(ki)
        C = C + tf([ki], [1.0, 0.0])
    end
    if !iszero(kd)
        if iszero(τ)
            C = C + tf([kd, 0.0], [1.0])
        else
            C = C + tf([kd, 0.0], [τ, 1.0])
        end
    end
    return C
end

"""
    PIDController{T<:Real}

Immutable discrete-time PID controller parameters with derivative low-pass filtering,
output saturation, and back-calculation anti-windup.
"""
struct PIDController{T<:Real}
    kp::T
    ki::T
    kd::T
    tf::T
    u_min::T
    u_max::T
    kb::T
end

function PIDController(;
    kp::Real=1.0,
    ki::Real=0.0,
    kd::Real=0.0,
    tf::Real=0.0,
    u_min::Real=-Inf,
    u_max::Real=Inf,
    kb::Real=0.0,
)
    u_min <= u_max || throw(ArgumentError("u_min ($u_min) must be <= u_max ($u_max)"))
    tf >= 0 || throw(ArgumentError("Derivative filter time constant tf must be >= 0"))
    kb >= 0 || throw(ArgumentError("Anti-windup gain kb must be >= 0"))
    T = float(promote_type(typeof(kp), typeof(ki), typeof(kd), typeof(tf), typeof(u_min), typeof(u_max), typeof(kb)))
    return PIDController{T}(T(kp), T(ki), T(kd), T(tf), T(u_min), T(u_max), T(kb))
end

"""
    PIDState{T<:Real}

Immutable internal state for a discrete-time `PIDController`.
"""
struct PIDState{T<:Real}
    integrator::T
    prev_error::T
    deriv_filt::T
    initialized::Bool
end

PIDState(::Type{T}=Float64) where {T<:Real} = PIDState{T}(zero(T), zero(T), zero(T), false)

"""
    step_pid(ctrl::PIDController, state::PIDState, error::Real, dt::Real;
             measurement_rate::Union{Nothing,Real}=nothing) -> (u, next_state)

Advance a discrete PID controller by one sample interval `dt` [s].
- Pure, stack-allocated, zero heap allocations.
- If `measurement_rate` is provided (e.g. gyro angular rate ``q`` in a pitch loop),
  the derivative term uses `-ctrl.kd * measurement_rate` directly to avoid derivative kick.
- Integrator uses conditional clamping (when `kb == 0`) or back-calculation anti-windup (`kb > 0`).
"""
function step_pid(
    ctrl::PIDController{T},
    state::PIDState{S},
    error::Real,
    dt::Real;
    measurement_rate::Union{Nothing,Real}=nothing,
) where {T<:Real,S<:Real}
    rate_T = measurement_rate === nothing ? Bool : typeof(measurement_rate)
    FT = float(promote_type(T, S, typeof(error), typeof(dt), rate_T))
    h = FT(dt)
    h < zero(FT) && throw(ArgumentError("dt must be non-negative (got $dt)"))
    e = FT(error)
    integ = FT(state.integrator)
    prev_e = FT(state.prev_error)
    d_prev = FT(state.deriv_filt)
    kp = FT(ctrl.kp)
    ki = FT(ctrl.ki)
    kd = FT(ctrl.kd)
    tf = FT(ctrl.tf)
    u_min = FT(ctrl.u_min)
    u_max = FT(ctrl.u_max)
    kb = FT(ctrl.kb)

    if iszero(h)
        d_zero = measurement_rate === nothing ? d_prev : -FT(measurement_rate)
        u_hold = clamp(kp * e + integ + kd * d_zero, u_min, u_max)
        return u_hold, PIDState{FT}(integ, prev_e, d_zero, state.initialized)
    end

    # Derivative term
    d_filt = if measurement_rate !== nothing
        -FT(measurement_rate)
    elseif !state.initialized
        zero(FT)
    else
        raw_d = (e - prev_e) / h
        if tf > zero(FT)
            α = h / (tf + h)
            (one(FT) - α) * d_prev + α * raw_d
        else
            raw_d
        end
    end

    p_term = kp * e
    d_term = kd * d_filt

    # Tentative integrator update
    delta_i = ki * e * h
    i_candidate = integ + delta_i
    u_unsat = p_term + i_candidate + d_term
    u_sat = clamp(u_unsat, u_min, u_max)

    # Anti-windup
    i_next = if iszero(ki)
        integ
    elseif kb > zero(FT)
        # Cap back-calculation gain factor kb * h <= 1 for stability
        i_candidate + min(kb * h, one(FT)) * (u_sat - u_unsat)
    else
        # Conditional integration: freeze integrator when saturated and delta_i pushes further into saturation
        # (works correctly for both positive-gain and negative-gain ki < 0 loops)
        saturated_high = (u_unsat > u_max) && (delta_i > zero(FT))
        saturated_low  = (u_unsat < u_min) && (delta_i < zero(FT))
        (saturated_high || saturated_low) ? integ : i_candidate
    end

    # Recompute output with anti-windup adjusted integrator
    u_out = clamp(p_term + i_next + d_term, u_min, u_max)
    next_state = PIDState{FT}(i_next, e, d_filt, true)
    return u_out, next_state
end
