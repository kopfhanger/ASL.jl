# Exact Automatic-Differentiation Linearization & Flight Dynamics Modal Analysis

"Standard 12-state linearized flight-dynamics state names `(:u, :v, :w, :p, :q, :r, :phi, :theta, :psi, :N, :E, :D)`."
const LINEAR_STATE_NAMES = (:u, :v, :w, :p, :q, :r, :phi, :theta, :psi, :N, :E, :D)
"Standard 4-input linearized flight-dynamics control names `(:aileron, :elevator, :rudder, :throttle)`."
const LINEAR_INPUT_NAMES = (:aileron, :elevator, :rudder, :throttle)
"State indices `(1, 3, 5, 8)` corresponding to longitudinal states `(u, w, q, theta)`."
const LON_STATE_INDICES = (1, 3, 5, 8)   # u, w, q, theta
"Input indices `(2, 4)` corresponding to longitudinal controls `(elevator, throttle)`."
const LON_INPUT_INDICES = (2, 4)         # elevator, throttle
"State indices `(2, 4, 6, 7)` corresponding to lateral-directional states `(v, p, r, phi)`."
const LAT_STATE_INDICES = (2, 4, 6, 7)   # v, p, r, phi
"Input indices `(1, 3)` corresponding to lateral-directional controls `(aileron, rudder)`."
const LAT_INPUT_INDICES = (1, 3)         # aileron, rudder

"""
    state_to_euler12(s::RigidBodyState) -> SVector{12}

Convert a 13-state quaternion `RigidBodyState` to the standard 12-state Euler-angle vector
`[u, v, w, p, q, r, phi, theta, psi, N, E, D]` used for flight-dynamics linearization.
"""
function state_to_euler12(s::RigidBodyState)
    e = state_euler(s)
    FT = promote_type(eltype(s.pos_n), typeof(e.phi))
    return SVector{12,FT}(
        s.vel_b[1], s.vel_b[2], s.vel_b[3],
        s.omega_b[1], s.omega_b[2], s.omega_b[3],
        e.phi, e.theta, e.psi,
        s.pos_n[1], s.pos_n[2], s.pos_n[3],
    )
end

"""
    euler12_to_state(x12::AbstractVector) -> RigidBodyState

Convert a 12-state Euler vector `[u, v, w, p, q, r, phi, theta, psi, N, E, D]`
into a 13-state quaternion `RigidBodyState`.
"""
function euler12_to_state(x12::AbstractVector)
    length(x12) == 12 || throw(ArgumentError("x12 must have length 12, got $(length(x12))"))
    FT = float(eltype(x12))
    e = EulerAngles{FT}(FT(x12[7]), FT(x12[8]), FT(x12[9]))
    q_rot = quat_n_from_b(e)
    quat = SVector{4,FT}(q_rot.q.s, q_rot.q.v1, q_rot.q.v2, q_rot.q.v3)
    return RigidBodyState{FT}(
        Vec3{FT}(x12[10], x12[11], x12[12]),
        Vec3{FT}(x12[1], x12[2], x12[3]),
        quat,
        Vec3{FT}(x12[4], x12[5], x12[6]),
    )
end

"""
    aircraft_rhs_euler12(x12, u4, model::AircraftModel;
                         flaps=0.0, speedbrake=0.0, wind_n=Vec3(0.0, 0.0, 0.0),
                         delta_T=0.0, ground_elevation=-1e6, t=0.0) -> SVector{12}

Evaluate the 12-state Euler-angle flight dynamics derivative
`[u_dot, v_dot, w_dot, p_dot, q_dot, r_dot, phi_dot, theta_dot, psi_dot, N_dot, E_dot, D_dot]`
for input vector `u4 = [aileron, elevator, rudder, throttle]`.
"""
function aircraft_rhs_euler12(
    x12::AbstractVector,
    u4::AbstractVector,
    model::AircraftModel;
    flaps::Real=0.0,
    speedbrake::Real=0.0,
    wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    delta_T::Real=0.0,
    ground_elevation::Real=-1e6,
    t::Real=0.0,
)
    FT = float(promote_type(eltype(x12), eltype(u4), typeof(flaps), typeof(speedbrake), typeof(delta_T)))
    s = euler12_to_state(x12)
    e = EulerAngles{FT}(FT(x12[7]), FT(x12[8]), FT(x12[9]))
    ctrl = ControlDeflections{FT}(FT(u4[1]), FT(u4[2]), FT(u4[3]), FT(flaps), FT(speedbrake))
    du13 = aircraft_rhs(
        pack_state(s), model, ctrl, FT(u4[4]), t;
        gear_ctrl=GearControls(deployed=false),
        ground_elevation=ground_elevation,
        wind_n=wind_n,
        delta_T=delta_T,
    )
    ds = unpack_state(du13)
    e_dot = euler_rates(e, s.omega_b)
    return SVector{12}(
        ds.vel_b[1], ds.vel_b[2], ds.vel_b[3],
        ds.omega_b[1], ds.omega_b[2], ds.omega_b[3],
        e_dot[1], e_dot[2], e_dot[3],
        ds.pos_n[1], ds.pos_n[2], ds.pos_n[3],
    )
end

"""
    LinearizedModel{T<:Real}

Exact AD-linearized 12-state flight-dynamics model `(A, B, C, D)` together with
decoupled 4-state longitudinal (`[u, w, q, θ]`) and lateral-directional (`[v, p, r, φ]`)
`ControlSystemsBase.StateSpace` subsystems.
"""
struct LinearizedModel{T<:Real,S1,S2,S3}
    A::Matrix{T}
    B::Matrix{T}
    C::Matrix{T}
    D::Matrix{T}
    sys::S1
    A_lon::Matrix{T}
    B_lon::Matrix{T}
    sys_lon::S2
    A_lat::Matrix{T}
    B_lat::Matrix{T}
    sys_lat::S3
    x0::SVector{12,T}
    u0::SVector{4,T}
    state_names::NTuple{12,Symbol}
    input_names::NTuple{4,Symbol}
    output_names::Vector{Symbol}
    trim::Union{Nothing,TrimResult{T}}
end

"""
    linearize_aircraft(model::AircraftModel, state::RigidBodyState,
                       controls::ControlDeflections, throttle::Real;
                       output_fn=nothing, output_names=nothing, trim=nothing,
                       wind_n=Vec3(0.0, 0.0, 0.0), delta_T=0.0,
                       ground_elevation=-1e6, t=0.0) -> LinearizedModel

Compute exact automatic-differentiation state-space matrices `(A, B, C, D)` around
`(state, controls, throttle)` via `ForwardDiff.jacobian`.

If `output_fn` is provided, it must have signature `y = output_fn(x12, u4)` returning
an `AbstractVector`, and `C = ∂y/∂x`, `D = ∂y/∂u` are computed via `ForwardDiff`.
Otherwise full-state output (`C = I(12)`, `D = zeros(12, 4)`) is used.
"""
function linearize_aircraft(
    model::AircraftModel,
    state::RigidBodyState,
    controls::ControlDeflections,
    throttle::Real;
    output_fn=nothing,
    output_names::Union{Nothing,AbstractVector{Symbol}}=nothing,
    trim::Union{Nothing,TrimResult}=nothing,
    wind_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
    delta_T::Real=0.0,
    ground_elevation::Real=-1e6,
    t::Real=0.0,
)
    x0 = state_to_euler12(state)
    T = eltype(x0)
    u0 = SVector{4,T}(T(controls.aileron), T(controls.elevator), T(controls.rudder), T(throttle))

    f(x, u) = aircraft_rhs_euler12(
        x, u, model;
        flaps=controls.flaps, speedbrake=controls.speedbrake,
        wind_n=wind_n, delta_T=delta_T, ground_elevation=ground_elevation, t=t,
    )

    A = Matrix{T}(ForwardDiff.jacobian(x -> f(x, u0), x0))
    B = Matrix{T}(ForwardDiff.jacobian(u -> f(x0, u), u0))

    C, D, out_names = if output_fn === nothing
        (Matrix{T}(I, 12, 12), zeros(T, 12, 4), collect(LINEAR_STATE_NAMES))
    else
        C_ad = Matrix{T}(ForwardDiff.jacobian(x -> output_fn(x, u0), x0))
        D_ad = Matrix{T}(ForwardDiff.jacobian(u -> output_fn(x0, u), u0))
        ny = size(C_ad, 1)
        names = output_names === nothing ? [Symbol("y$i") for i in 1:ny] : Symbol.(output_names)
        (C_ad, D_ad, names)
    end

    sys = ControlSystemsBase.ss(A, B, C, D)

    lon_idx = collect(LON_STATE_INDICES)
    lon_u = collect(LON_INPUT_INDICES)
    A_lon = A[lon_idx, lon_idx]
    B_lon = B[lon_idx, lon_u]
    sys_lon = ControlSystemsBase.ss(A_lon, B_lon, Matrix{T}(I, 4, 4), zeros(T, 4, 2))

    lat_idx = collect(LAT_STATE_INDICES)
    lat_u = collect(LAT_INPUT_INDICES)
    A_lat = A[lat_idx, lat_idx]
    B_lat = B[lat_idx, lat_u]
    sys_lat = ControlSystemsBase.ss(A_lat, B_lat, Matrix{T}(I, 4, 4), zeros(T, 4, 2))

    trim_typed = trim === nothing ? nothing : trim
    return LinearizedModel(
        A, B, C, D, sys,
        A_lon, B_lon, sys_lon,
        A_lat, B_lat, sys_lat,
        x0, u0,
        LINEAR_STATE_NAMES, LINEAR_INPUT_NAMES, out_names,
        trim_typed,
    )
end

function linearize_aircraft(model::AircraftModel, trim::TrimResult; kwargs...)
    return linearize_aircraft(model, trim.state, trim.controls, trim.throttle; trim=trim, kwargs...)
end

"""
    FlightMode{T<:Real}

Characteristic properties of a single classical flight-dynamics eigenmode.
"""
struct FlightMode{T<:Real}
    name::Symbol
    eigenvalue::Complex{T}
    wn::T
    zeta::T
    time_constant::T
    period::T
    time_to_half_or_double::T
    stable::Bool
end

function _make_flight_mode(name::Symbol, λ::Complex{T}) where {T<:Real}
    σ = real(λ)
    ωd = abs(imag(λ))
    wn = abs(λ)
    zeta = wn > zero(T) ? -σ / wn : zero(T)
    tau = abs(σ) > T(1e-12) ? -one(T) / σ : T(Inf)
    period = ωd > T(1e-12) ? T(2π) / ωd : T(Inf)
    t_half = abs(σ) > T(1e-12) ? log(T(2)) / abs(σ) : T(Inf)
    return FlightMode{T}(name, λ, wn, zeta, tau, period, t_half, σ < zero(T))
end

"""
    ModalAnalysis{T<:Real}

Classified longitudinal and lateral-directional flight dynamics modes:
- Longitudinal: `short_period`, `phugoid`
- Lateral-directional: `dutch_roll`, `roll_subsidence`, `spiral`
"""
struct ModalAnalysis{T<:Real}
    short_period::Union{Nothing,FlightMode{T}}
    phugoid::Union{Nothing,FlightMode{T}}
    dutch_roll::Union{Nothing,FlightMode{T}}
    roll_subsidence::Union{Nothing,FlightMode{T}}
    spiral::Union{Nothing,FlightMode{T}}
    lon_eigenvalues::Vector{Complex{T}}
    lat_eigenvalues::Vector{Complex{T}}
    all_modes::Vector{FlightMode{T}}
end

function _unique_upper_plane_modes(eigs::Vector{Complex{T}}) where {T<:Real}
    # Keep real eigenvalues and only the positive-imaginary member of each conjugate pair
    rep = Complex{T}[]
    for λ in eigs
        if abs(imag(λ)) <= T(1e-10)
            push!(rep, Complex{T}(real(λ), zero(T)))
        elseif imag(λ) > T(1e-10)
            push!(rep, λ)
        end
    end
    return rep
end

"""
    analyze_modes(lin::LinearizedModel) -> ModalAnalysis

Extract and classify classical longitudinal (short-period, phugoid) and
lateral-directional (Dutch roll, roll subsidence, spiral) modes from `lin`.
"""
function analyze_modes(lin::LinearizedModel{T}) where {T<:Real}
    lon_eigs = Complex{T}.(eigvals(lin.A_lon))
    lat_eigs = Complex{T}.(eigvals(lin.A_lat))

    # --- Longitudinal classification ---
    lon_reps = _unique_upper_plane_modes(lon_eigs)
    sort!(lon_reps; by=abs, rev=true)

    sp = nothing
    ph = nothing
    all_modes = FlightMode{T}[]

    if length(lon_reps) == 2
        sp = _make_flight_mode(:short_period, lon_reps[1])
        ph = _make_flight_mode(:phugoid, lon_reps[2])
        push!(all_modes, sp, ph)
    elseif length(lon_reps) == 3
        # One complex pair and two real modes — keep all 3 in all_modes so unstable poles are never dropped
        osc_idx = findfirst(λ -> imag(λ) > T(1e-10), lon_reps)
        reals = [lon_reps[i] for i in eachindex(lon_reps) if i != osc_idx]
        osc = lon_reps[osc_idx]
        if abs(osc) >= maximum(abs, reals)
            sp = _make_flight_mode(:short_period, osc)
            ph_idx = argmin(abs.(reals))
            ph = _make_flight_mode(:phugoid, reals[ph_idx])
            other = reals[ph_idx == 1 ? 2 : 1]
            push!(all_modes, sp, ph, _make_flight_mode(:lon_aperiodic, other))
        else
            sp_idx = argmax(abs.(reals))
            sp = _make_flight_mode(:short_period, reals[sp_idx])
            ph = _make_flight_mode(:phugoid, osc)
            other = reals[sp_idx == 1 ? 2 : 1]
            push!(all_modes, sp, _make_flight_mode(:lon_aperiodic, other), ph)
        end
    else
        # 4 real eigenvalues (or other degenerate count): keep every unique mode in all_modes
        if length(lon_reps) >= 2
            sp = _make_flight_mode(:short_period, lon_reps[1])
            ph = _make_flight_mode(:phugoid, lon_reps[end])
            push!(all_modes, sp)
            for k in 2:(length(lon_reps) - 1)
                push!(all_modes, _make_flight_mode(:lon_aperiodic, lon_reps[k]))
            end
            push!(all_modes, ph)
        elseif length(lon_reps) == 1
            sp = _make_flight_mode(:short_period, lon_reps[1])
            push!(all_modes, sp)
        end
    end

    # --- Lateral-directional classification ---
    lat_reps = _unique_upper_plane_modes(lat_eigs)
    dr = nothing
    roll_sub = nothing
    spiral = nothing

    osc_lat = [λ for λ in lat_reps if imag(λ) > T(1e-10)]
    real_lat = [λ for λ in lat_reps if imag(λ) <= T(1e-10)]
    sort!(real_lat; by=real) # most negative first (fastest damping)

    if !isempty(osc_lat)
        sort!(osc_lat; by=abs, rev=true)
        dr = _make_flight_mode(:dutch_roll, osc_lat[1])
        push!(all_modes, dr)
        for k in 2:length(osc_lat)
            push!(all_modes, _make_flight_mode(:lat_oscillatory, osc_lat[k]))
        end
    end
    if length(real_lat) >= 2
        roll_sub = _make_flight_mode(:roll_subsidence, real_lat[1])
        spiral = _make_flight_mode(:spiral, real_lat[end])
        push!(all_modes, roll_sub)
        for k in 2:(length(real_lat) - 1)
            push!(all_modes, _make_flight_mode(:lat_aperiodic, real_lat[k]))
        end
        push!(all_modes, spiral)
    elseif length(real_lat) == 1
        roll_sub = _make_flight_mode(:roll_subsidence, real_lat[1])
        push!(all_modes, roll_sub)
    end

    return ModalAnalysis{T}(sp, ph, dr, roll_sub, spiral, lon_eigs, lat_eigs, all_modes)
end
