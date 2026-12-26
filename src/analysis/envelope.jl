# Flight-Envelope Batch Linearization & Gain-Scheduling Table Generation

"""
    EnvelopePoint{T<:Real}

Trim, exact AD linearization, and modal analysis at a single `(airspeed, altitude)` grid point.
"""
struct EnvelopePoint{T<:Real,LM}
    airspeed::T
    altitude::T
    mach::T
    qbar::T
    trim::TrimResult{T}
    linear::Union{Nothing,LM}
    modes::Union{Nothing,ModalAnalysis{T}}
end

"""
    EnvelopeGrid{T<:Real}

2D `(airspeed, altitude)` flight-envelope grid of trimmed and linearized models.
"""
struct EnvelopeGrid{T<:Real,EP}
    airspeeds::Vector{T}
    altitudes::Vector{T}
    points::Matrix{EP}
    converged::BitMatrix
end

"""
    linearize_envelope(model::AircraftModel, airspeeds::AbstractVector, altitudes::AbstractVector;
                       gamma=0.0, beta=0.0, turn_rate=0.0, bank_angle=nothing, load_factor=nothing,
                       flaps=0.0, speedbrake=0.0, output_fn=nothing, output_names=nothing,
                       tol=1e-9, max_iters=60, kwargs...) -> EnvelopeGrid

Sweep a 2D flight envelope `(airspeeds × altitudes)`, trimming each point with
neighbor warm-starting, computing exact `ForwardDiff` linearizations, and classifying
longitudinal/lateral-directional eigenmodes.
"""
function linearize_envelope(
    model::AircraftModel,
    airspeeds::AbstractVector{<:Real},
    altitudes::AbstractVector{<:Real};
    gamma::Real=0.0,
    beta::Real=0.0,
    turn_rate::Real=0.0,
    bank_angle::Union{Nothing,Real}=nothing,
    load_factor::Union{Nothing,Real}=nothing,
    flaps::Real=0.0,
    speedbrake::Real=0.0,
    wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    delta_T::Real=0.0,
    ground_elevation::Real=-1e6,
    t::Real=0.0,
    output_fn=nothing,
    output_names::Union{Nothing,AbstractVector{Symbol}}=nothing,
    tol::Real=1e-9,
    max_iters::Int=60,
    kwargs...,
)
    length(airspeeds) >= 2 || throw(ArgumentError("airspeeds must have at least 2 points"))
    length(altitudes) >= 2 || throw(ArgumentError("altitudes must have at least 2 points"))
    issorted(airspeeds; lt=<=) || throw(ArgumentError("airspeeds must be strictly increasing"))
    issorted(altitudes; lt=<=) || throw(ArgumentError("altitudes must be strictly increasing"))

    T = float(promote_type(
        eltype(airspeeds), eltype(altitudes), typeof(gamma), typeof(beta), typeof(turn_rate),
        bank_angle === nothing ? Float64 : typeof(bank_angle),
        load_factor === nothing ? Float64 : typeof(load_factor),
        typeof(flaps), typeof(speedbrake), eltype(wind_n),
        typeof(delta_T), typeof(ground_elevation), typeof(t),
    ))
    Vs = Vector{T}(airspeeds)
    hs = Vector{T}(altitudes)
    nV, nh = length(Vs), length(hs)

    converged = falses(nV, nh)
    guesses = Matrix{Union{Nothing,SVector{6,T}}}(nothing, nV, nh)
    pts_any = Matrix{Any}(undef, nV, nh)

    for j in 1:nh
        for i in 1:nV
            V = Vs[i]
            h = hs[j]
            # Warm-start from nearest converged neighbor
            init_g = if i > 1 && converged[i - 1, j]
                guesses[i - 1, j]
            elseif j > 1 && converged[i, j - 1]
                guesses[i, j - 1]
            else
                nothing
            end

            cond = TrimCondition(;
                airspeed=V, altitude=h, gamma=gamma, beta=beta,
                turn_rate=turn_rate, bank_angle=bank_angle, load_factor=load_factor,
                flaps=flaps, speedbrake=speedbrake,
            )
            tr = trim_aircraft(
                model, cond;
                initial_guess=init_g, tol=tol, max_iters=max_iters,
                wind_n=wind_n, delta_T=delta_T, ground_elevation=ground_elevation, t=t,
                kwargs...,
            )
            atm = isa_atmosphere(h; delta_T=delta_T)
            mach = V / atm.speed_of_sound
            qbar = T(0.5) * atm.density * V * V

            if tr.converged
                converged[i, j] = true
                z2 = bank_angle !== nothing ? tr.turn_rate : tr.euler.phi
                guesses[i, j] = SVector{6,T}(
                    tr.alpha, z2,
                    tr.controls.aileron, tr.controls.elevator, tr.controls.rudder,
                    tr.throttle,
                )
                lin = linearize_aircraft(
                    model, tr;
                    output_fn=output_fn, output_names=output_names,
                    wind_n=wind_n, delta_T=delta_T, ground_elevation=ground_elevation, t=t,
                )
                modes = analyze_modes(lin)
                pts_any[i, j] = EnvelopePoint(V, h, mach, qbar, tr, lin, modes)
            else
                pts_any[i, j] = EnvelopePoint(V, h, mach, qbar, tr, nothing, nothing)
            end
        end
    end

    # Narrow container element type cleanly
    EP = typeof(first(pts_any))
    all_same = all(p -> typeof(p) === EP, pts_any)
    pts = all_same ? Matrix{EP}(pts_any) : pts_any
    return EnvelopeGrid(Vs, hs, pts, converged)
end

"""
    build_gain_schedule(grid::EnvelopeGrid, gain_fn; extrapolation=Flat())

Evaluate `gain_fn(pt::EnvelopePoint)` across all points in `grid` and compile the
resulting gains into zero-allocation, AD-friendly 2D `LookupTable{2}(airspeed, altitude)`
interpolators.

- If `gain_fn(pt)` returns a `Real`, returns a single `LookupTable{2}`.
- If `gain_fn(pt)` returns a `NamedTuple` of `Real`s (e.g. `(Kq=..., Ktheta=...)`),
  returns a `NamedTuple` of `LookupTable{2}`s with matching field names.
"""
function build_gain_schedule(grid::EnvelopeGrid{T}, gain_fn; extrapolation=Flat()) where {T}
    all(grid.converged) || throw(ArgumentError(
        "Cannot build gain schedule: $(count(!, grid.converged)) envelope grid point(s) did not converge"
    ))
    nV, nh = size(grid.points)
    sample = gain_fn(grid.points[1, 1])

    if sample isa Real
        vals = Matrix{T}(undef, nV, nh)
        for j in 1:nh, i in 1:nV
            vals[i, j] = T(gain_fn(grid.points[i, j]))
        end
        return LookupTable(
            (grid.airspeeds, grid.altitudes), vals;
            extrapolation=extrapolation,
            axis_names=("airspeed", "altitude"),
            axis_units=("m/s", "m"),
            value_name="gain",
            value_unit="-",
        )
    elseif sample isa NamedTuple
        ks = keys(sample)
        mats = NamedTuple{ks}(ntuple(_ -> Matrix{T}(undef, nV, nh), length(ks)))
        for j in 1:nh, i in 1:nV
            g = gain_fn(grid.points[i, j])
            for k in ks
                mats[k][i, j] = T(g[k])
            end
        end
        return NamedTuple{ks}(ntuple(idx -> begin
            k = ks[idx]
            LookupTable(
                (grid.airspeeds, grid.altitudes), mats[k];
                extrapolation=extrapolation,
                axis_names=("airspeed", "altitude"),
                axis_units=("m/s", "m"),
                value_name=String(k),
                value_unit="-",
            )
        end, length(ks)))
    else
        throw(ArgumentError("gain_fn must return a Real or NamedTuple of Reals, got $(typeof(sample))"))
    end
end

"""
    schedule_trim_tables(grid::EnvelopeGrid; extrapolation=Flat())

Build 2D `LookupTable{2}(airspeed, altitude)` feedforward trim schedules for
`(alpha, theta, aileron, elevator, rudder, throttle)`.
"""
function schedule_trim_tables(grid::EnvelopeGrid; extrapolation=Flat())
    return build_gain_schedule(grid, pt -> (
        alpha=pt.trim.alpha,
        theta=pt.trim.euler.theta,
        aileron=pt.trim.controls.aileron,
        elevator=pt.trim.controls.elevator,
        rudder=pt.trim.controls.rudder,
        throttle=pt.trim.throttle,
    ); extrapolation=extrapolation)
end

"""
    evaluate_gain_schedule(schedule::NamedTuple, airspeed::Real, altitude::Real) -> NamedTuple

Zero-allocation, AD-friendly evaluation of a `NamedTuple` of 2D gain-scheduling
`LookupTable`s at `(airspeed, altitude)`.
"""
@inline function evaluate_gain_schedule(schedule::NamedTuple, airspeed::Real, altitude::Real)
    return map(tbl -> tbl(airspeed, altitude), schedule)
end
