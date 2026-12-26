# Classical Linear System Modeling, Time-Domain & Frequency-Domain Analysis
# Backed by ControlSystemsBase.jl

"""
    first_order_lag(K::Real, T::Real)

Construct a first-order lag transfer function ``G(s) = \\frac{K}{T s + 1}``.
"""
function first_order_lag(K::Real, T::Real)
    T >= 0 || throw(ArgumentError("Time constant T must be non-negative, got $T"))
    return tf([float(K)], [float(T), 1.0])
end

"""
    second_order_system(wn::Real, zeta::Real; K::Real=1.0)

Construct a standard second-order transfer function
``G(s) = \\frac{K \\omega_n^2}{s^2 + 2\\zeta\\omega_n s + \\omega_n^2}``.
"""
function second_order_system(wn::Real, zeta::Real; K::Real=1.0)
    wn > 0 || throw(ArgumentError("Natural frequency wn must be positive, got $wn"))
    ω = float(wn)
    ζ = float(zeta)
    return tf([float(K) * ω^2], [1.0, 2.0 * ζ * ω, ω^2])
end

"""
    lead_lag(K::Real, Tz::Real, Tp::Real)

Construct a lead-lag compensator ``C(s) = K \\frac{T_z s + 1}{T_p s + 1}``.
"""
function lead_lag(K::Real, Tz::Real, Tp::Real)
    Tp > 0 || throw(ArgumentError("Pole time constant Tp must be positive, got $Tp"))
    return tf([float(K) * float(Tz), float(K)], [float(Tp), 1.0])
end

"""
    washout_filter(Tw::Real; K::Real=1.0)

Construct a high-pass washout filter ``W(s) = \\frac{K T_w s}{T_w s + 1}``
commonly used in aircraft yaw dampers.
"""
function washout_filter(Tw::Real; K::Real=1.0)
    Tw > 0 || throw(ArgumentError("Washout time constant Tw must be positive, got $Tw"))
    return tf([float(K) * float(Tw), 0.0], [float(Tw), 1.0])
end

"""
    step_metrics(sys; tfinal=nothing, settling_threshold=0.02)

Compute standard SISO unit-step dynamic performance metrics:
- `steady_state`: final value
- `rise_time`: 10%–90% rise time [s]
- `peak_time`: time of maximum overshoot [s]
- `peak_value`: peak response value
- `overshoot_pct`: percentage overshoot [%]
- `settling_time`: settling time within `±settling_threshold` [s]
"""
function step_metrics(sys; tfinal::Union{Nothing,Real}=nothing, settling_threshold::Real=0.02)
    tfinal === nothing || tfinal > 0 || throw(ArgumentError("tfinal must be positive, got $tfinal"))
    (0 < settling_threshold < 1) || throw(ArgumentError("settling_threshold must lie in (0, 1), got $settling_threshold"))
    res = isnothing(tfinal) ? ControlSystemsBase.step(sys) : ControlSystemsBase.step(sys, float(tfinal))
    info = ControlSystemsBase.stepinfo(res; settling_th=float(settling_threshold))
    return (
        steady_state=Float64(info.yf),
        rise_time=Float64(info.risetime),
        peak_time=Float64(info.peaktime),
        peak_value=Float64(info.peak),
        overshoot_pct=Float64(info.overshoot),
        settling_time=Float64(info.settlingtime),
    )
end

"""
    frequency_margins(sys)

Compute SISO open-loop stability margins:
- `gain_margin_linear`: linear gain margin (dimensionless, `Inf` if none)
- `gain_margin_db`: gain margin [dB]
- `phase_margin_deg`: phase margin [deg] (`Inf` if none)
- `w_gm`: phase crossover frequency [rad/s]
- `w_pm`: gain crossover frequency [rad/s]
"""
function frequency_margins(sys)
    ControlSystemsBase.issiso(sys) || throw(ArgumentError("frequency_margins only supports SISO systems"))
    wgm, gm, wpm, pm = ControlSystemsBase.margin(sys)
    gm_val = isempty(gm) ? Inf : Float64(first(gm))
    pm_val = isempty(pm) ? Inf : Float64(first(pm))
    wgm_val = isempty(wgm) ? NaN : Float64(first(wgm))
    wpm_val = isempty(wpm) ? NaN : Float64(first(wpm))
    gm_db = if isnan(gm_val)
        NaN
    elseif isinf(gm_val)
        Inf
    elseif gm_val <= 0.0
        -Inf
    else
        20.0 * log10(gm_val)
    end
    return (
        gain_margin_linear=gm_val,
        gain_margin_db=gm_db,
        phase_margin_deg=pm_val,
        w_gm=wgm_val,
        w_pm=wpm_val,
    )
end

"""
    bode_data(sys, w::AbstractVector{<:Real})

Evaluate SISO Bode magnitude and phase over angular frequency grid `w` [rad/s].
Returns `(w, mag, mag_db, phase_deg)`.
"""
function bode_data(sys, w::AbstractVector{<:Real})
    ControlSystemsBase.issiso(sys) || throw(ArgumentError("bode_data only supports SISO systems"))
    w_vec = Float64.(w)
    mag_arr, phase_arr, _ = ControlSystemsBase.bode(sys, w_vec)
    mag = vec(Float64.(mag_arr))
    phase_deg = vec(Float64.(phase_arr))
    mag_db = 20.0 .* log10.(max.(mag, eps(Float64)))
    return (w=w_vec, mag=mag, mag_db=mag_db, phase_deg=phase_deg)
end
