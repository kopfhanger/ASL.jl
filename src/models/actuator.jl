# Control Surface Actuator Dynamics (First-Order & Second-Order with Saturation)

"""
    FirstOrderActuator{T<:Real}

First-order actuator lag with position and rate limits:
- `tau`: time constant [s]
- `pos_min`, `pos_max`: deflection limits [rad]
- `rate_max`: maximum slew rate [rad/s]
"""
struct FirstOrderActuator{T<:Real}
    tau::T
    pos_min::T
    pos_max::T
    rate_max::T
end

function FirstOrderActuator(;
    tau::Real=0.05,
    pos_min::Real=-Inf,
    pos_max::Real=Inf,
    rate_max::Real=Inf,
)
    tau > 0 || throw(ArgumentError("Actuator time constant tau must be > 0"))
    pos_min <= pos_max || throw(ArgumentError("pos_min must be <= pos_max"))
    rate_max > 0 || throw(ArgumentError("rate_max must be > 0"))
    T = float(promote_type(typeof(tau), typeof(pos_min), typeof(pos_max), typeof(rate_max)))
    return FirstOrderActuator{T}(T(tau), T(pos_min), T(pos_max), T(rate_max))
end

"""
    actuator_derivative(act::FirstOrderActuator, pos::Real, cmd::Real) -> Real

Compute position time derivative ``\\dot{\\delta}`` [rad/s] subject to command clamping,
rate limit, and hard position stops.
"""
function actuator_derivative(act::FirstOrderActuator{T}, pos::Real, cmd::Real) where {T<:Real}
    FT = float(promote_type(T, typeof(pos), typeof(cmd)))
    c = clamp(FT(cmd), FT(act.pos_min), FT(act.pos_max))
    rate = clamp((c - FT(pos)) / FT(act.tau), -FT(act.rate_max), FT(act.rate_max))
    if (pos >= act.pos_max && rate > zero(FT)) || (pos <= act.pos_min && rate < zero(FT))
        return zero(FT)
    end
    return rate
end

"""
    SecondOrderActuator{T<:Real}

Second-order actuator dynamics with natural frequency `wn` [rad/s], damping ratio `zeta`,
position limits `[pos_min, pos_max]` [rad], and slew rate limit `rate_max` [rad/s].
"""
struct SecondOrderActuator{T<:Real}
    wn::T
    zeta::T
    pos_min::T
    pos_max::T
    rate_max::T
end

function SecondOrderActuator(;
    wn::Real=40.0,
    zeta::Real=0.7,
    pos_min::Real=-Inf,
    pos_max::Real=Inf,
    rate_max::Real=Inf,
)
    wn > 0 || throw(ArgumentError("wn must be > 0"))
    zeta >= 0 || throw(ArgumentError("zeta must be >= 0"))
    pos_min <= pos_max || throw(ArgumentError("pos_min must be <= pos_max"))
    rate_max > 0 || throw(ArgumentError("rate_max must be > 0"))
    T = float(promote_type(typeof(wn), typeof(zeta), typeof(pos_min), typeof(pos_max), typeof(rate_max)))
    return SecondOrderActuator{T}(T(wn), T(zeta), T(pos_min), T(pos_max), T(rate_max))
end

"""
    actuator_derivative(act::SecondOrderActuator, pos::Real, rate::Real, cmd::Real) -> (pos_dot, rate_dot)

Compute `(pos_dot, rate_dot)` for a second-order actuator with position and rate saturation.
"""
function actuator_derivative(act::SecondOrderActuator{T}, pos::Real, rate::Real, cmd::Real) where {T<:Real}
    FT = float(promote_type(T, typeof(pos), typeof(rate), typeof(cmd)))
    c = clamp(FT(cmd), FT(act.pos_min), FT(act.pos_max))
    r = clamp(FT(rate), -FT(act.rate_max), FT(act.rate_max))
    acc = FT(act.wn)^2 * (c - FT(pos)) - FT(2) * FT(act.zeta) * FT(act.wn) * r

    if (pos >= act.pos_max && r > zero(FT)) || (pos <= act.pos_min && r < zero(FT))
        r = zero(FT)
    end
    if (pos >= act.pos_max && acc > zero(FT)) || (pos <= act.pos_min && acc < zero(FT))
        acc = zero(FT)
    end
    # Anti-windup freeze on rate saturation
    if (FT(rate) >= FT(act.rate_max) && acc > zero(FT)) || (FT(rate) <= -FT(act.rate_max) && acc < zero(FT))
        acc = zero(FT)
    end
    return (r, acc)
end
