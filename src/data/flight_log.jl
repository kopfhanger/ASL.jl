# Flight-Test & Autopilot CSV Log Importer (PX4 / ArduPilot / Generic CSV)
# Bridges real/logged flight data directly into ErrorStateEKF and estimate_aero_derivatives.

"""
    FlightLog

Normalized flight-test or autopilot log:
- `times`: monotonic time vector [s] starting at `0.0` (or raw seconds if `t0=0`)
- `columns`: dictionary mapping canonical `Symbol` channel names to `Vector{Float64}`
- `raw_headers`: original column headers from the CSV
- `source_format`: detected format (`:px4`, `:ardupilot`, or `:generic`)
"""
struct FlightLog
    times::Vector{Float64}
    columns::Dict{Symbol,Vector{Float64}}
    raw_headers::Vector{String}
    source_format::Symbol
end

const _FLIGHT_LOG_ALIASES = Dict{String,Symbol}(
    "ax" => :ax, "accel_x" => :ax, "accx" => :ax, "imu_acc_x" => :ax,
    "ay" => :ay, "accel_y" => :ay, "accy" => :ay, "imu_acc_y" => :ay,
    "az" => :az, "accel_z" => :az, "accz" => :az, "imu_acc_z" => :az,
    "gx" => :gx, "gyro_x" => :gx, "gyrx" => :gx, "p" => :gx, "omega_p" => :gx,
    "gy" => :gy, "gyro_y" => :gy, "gyry" => :gy, "q" => :gy, "omega_q" => :gy,
    "gz" => :gz, "gyro_z" => :gz, "gyrz" => :gz, "r" => :gz, "omega_r" => :gz,
    "pos_n" => :pos_n, "pn" => :pos_n, "x" => :pos_n, "local_x" => :pos_n,
    "pos_e" => :pos_e, "pe" => :pos_e, "y" => :pos_e, "local_y" => :pos_e,
    "pos_d" => :pos_d, "pd" => :pos_d, "z" => :pos_d, "local_z" => :pos_d,
    "vn" => :vn, "vel_n" => :vn, "vx" => :vn,
    "ve" => :ve, "vel_e" => :ve, "vy" => :ve,
    "vd" => :vd, "vel_d" => :vd, "vz" => :vd,
    "alt" => :alt, "altitude" => :alt, "baro_alt" => :alt,
    "mag_x" => :mag_x, "magx" => :mag_x, "mx_b" => :mag_x,
    "mag_y" => :mag_y, "magy" => :mag_y, "my_b" => :mag_y,
    "mag_z" => :mag_z, "magz" => :mag_z, "mz_b" => :mag_z,
    "airspeed" => :airspeed, "tas" => :airspeed, "v_tas" => :airspeed,
    "alpha" => :alpha, "aoa" => :alpha,
    "beta" => :beta, "sideslip" => :beta,
    "mach" => :mach,
    "qbar" => :qbar, "dyn_press" => :qbar,
    "aileron" => :aileron, "da" => :aileron, "delta_a" => :aileron,
    "elevator" => :elevator, "de" => :elevator, "delta_e" => :elevator,
    "rudder" => :rudder, "dr" => :rudder, "delta_r" => :rudder,
    "throttle" => :throttle,
    "fx" => :fx, "fy" => :fy, "fz" => :fz,
    "mx" => :mx, "my" => :my, "mz" => :mz,
)

function _time_col_scale(name::AbstractString)
    t = lowercase(strip(name))
    if t == "timestamp" || occursin(r"(^|_)time_?us$"i, t) || occursin(r"(^|_)us$"i, t)
        return 1e-6
    elseif occursin(r"(^|_)time_?ms$"i, t) || occursin(r"(^|_)ms$"i, t)
        return 1e-3
    else
        return 1.0
    end
end

function _detect_time_column(headers::Vector{String}, user_col::Union{Nothing,String,Symbol})
    if user_col !== nothing
        target = lowercase(string(user_col))
        idx = findfirst(h -> lowercase(h) == target, headers)
        idx !== nothing && return idx, _time_col_scale(target)
        throw(ArgumentError("Specified time column '$user_col' not found in CSV headers"))
    end
    for (cand, scale) in (
        ("time_s", 1.0), ("time", 1.0), ("t", 1.0),
        ("timestamp", 1e-6), ("timeus", 1e-6), ("time_us", 1e-6),
        ("timems", 1e-3), ("time_ms", 1e-3),
    )
        idx = findfirst(h -> lowercase(h) == cand, headers)
        if idx !== nothing
            return idx, scale
        end
    end
    throw(ArgumentError("Could not auto-detect time column in headers: $(headers)"))
end

"""
    parse_flight_log(io::IO; time_col=nothing, delimiter=',') -> FlightLog

Parse a CSV flight-test or autopilot log (PX4 ULog-CSV, ArduPilot BIN-CSV, or generic CSV)
with automatic timestamp scaling (`s`, `ms`, `µs`) and channel alias normalization.
"""
function parse_flight_log(
    io::IO;
    time_col::Union{Nothing,String,Symbol}=nothing,
    delimiter::Char=',',
)
    lines = [strip(l) for l in eachline(io) if !isempty(strip(l)) && !startswith(strip(l), '#')]
    length(lines) >= 2 || throw(ArgumentError("Flight log must contain header and at least 1 data row"))

    raw_headers = String.(strip.(split(lines[1], delimiter)))
    ncols = length(raw_headers)
    t_idx, t_scale = _detect_time_column(raw_headers, time_col)

    nrows = length(lines) - 1
    data = Matrix{Float64}(undef, nrows, ncols)
    for r in 1:nrows
        toks = split(lines[r + 1], delimiter)
        length(toks) == ncols || throw(DimensionMismatch("Row $r has $(length(toks)) cols, expected $ncols"))
        for c in 1:ncols
            data[r, c] = parse(Float64, strip(toks[c]))
        end
    end

    t_raw = data[:, t_idx] .* t_scale
    # If timestamp looks like epoch/boot microseconds (>1e3) or non-zero start, shift to relative t0=0 when scale < 1
    if t_scale < 1.0 && !isempty(t_raw)
        t_raw = t_raw .- t_raw[1]
    end
    for i in 2:length(t_raw)
        t_raw[i] >= t_raw[i - 1] || throw(ArgumentError(
            "Flight log timestamps must be monotonically non-decreasing (row $i: $(t_raw[i]) < $(t_raw[i - 1]))",
        ))
    end

    columns = Dict{Symbol,Vector{Float64}}()
    for (c, h) in enumerate(raw_headers)
        kl = lowercase(h)
        canon = get(_FLIGHT_LOG_ALIASES, kl, Symbol(kl))
        if haskey(columns, canon)
            @warn "Flight log column '$h' maps to already-populated canonical channel :$canon; overwriting previous values"
        end
        columns[canon] = data[:, c]
    end

    fmt = any(h -> lowercase(h) in ("timeus", "accx", "gyrx"), raw_headers) ? :ardupilot :
          any(h -> lowercase(h) in ("timestamp", "accel_x", "gyro_x"), raw_headers) ? :px4 : :generic

    return FlightLog(t_raw, columns, raw_headers, fmt)
end

"""
    load_flight_log(path::AbstractString; time_col=nothing, delimiter=',') -> FlightLog
"""
function load_flight_log(
    path::AbstractString;
    time_col::Union{Nothing,String,Symbol}=nothing,
    delimiter::Char=',',
)
    return open(path, "r") do io
        parse_flight_log(io; time_col=time_col, delimiter=delimiter)
    end
end

"""
    flight_log_to_imu_gnss(log::FlightLog)
        -> NamedTuple{(:times, :f_meas, :omega_meas, :pos_n, :vel_n, :alt, :mag_b)}

Extract IMU specific-force/gyro sequences and optional GNSS/Baro/Magnetometer
measurements from a `FlightLog` for direct `ErrorStateEKF` replay.
"""
function flight_log_to_imu_gnss(log::FlightLog)
    n = length(log.times)
    cols = log.columns
    get_vec(k1, k2, k3) = if haskey(cols, k1) && haskey(cols, k2) && haskey(cols, k3)
        [Vec3(cols[k1][i], cols[k2][i], cols[k3][i]) for i in 1:n]
    else
        nothing
    end

    f_meas = get_vec(:ax, :ay, :az)
    omega_meas = get_vec(:gx, :gy, :gz)
    pos_n = get_vec(:pos_n, :pos_e, :pos_d)
    vel_n = get_vec(:vn, :ve, :vd)
    mag_b = get_vec(:mag_x, :mag_y, :mag_z)
    alt = haskey(cols, :alt) ? cols[:alt] : (pos_n !== nothing ? [-p[3] for p in pos_n] : nothing)

    return (
        times=log.times,
        f_meas=f_meas,
        omega_meas=omega_meas,
        pos_n=pos_n,
        vel_n=vel_n,
        alt=alt,
        mag_b=mag_b,
    )
end

"""
    flight_log_to_sysid(log::FlightLog, geom::AeroGeometry; rho=1.225, mass=nothing, propulsion=nothing)
        -> NamedTuple{(:air_seq, :omega_seq, :ctrl_seq, :throttle, :F_aero_b, :M_aero_b)}

Extract aerodynamic state, rate, control, and force/moment sequences from a `FlightLog`
for direct use with `estimate_aero_derivatives`. If `fx/fy/fz` are absent and `mass::MassProperties`
is supplied along with IMU `ax/ay/az`, reconstructs total non-gravitational force
`F_tot_b = mass.mass * f_meas` and moment `M_tot_b = J * dω/dt + ω × (J * ω)`.
When `propulsion::AbstractPropulsionModel` is also provided, subtracts the modeled propulsion
wrench to isolate aerodynamic forces and moments; otherwise `F_aero_b`/`M_aero_b` represent
total non-gravitational wrench (valid for power-off glides or thrust-free segments).
"""
function flight_log_to_sysid(
    log::FlightLog,
    geom::AeroGeometry;
    rho::Real=1.225,
    mass::Union{Nothing,MassProperties}=nothing,
    propulsion::Union{Nothing,AbstractPropulsionModel}=nothing,
)
    _ = geom  # Retained in signature for API consistency with estimate_aero_derivatives
    n = length(log.times)
    cols = log.columns
    V_vec = get(cols, :airspeed, fill(50.0, n))
    alpha_vec = get(cols, :alpha, zeros(n))
    beta_vec = get(cols, :beta, zeros(n))
    alt_vec = haskey(cols, :alt) ? cols[:alt] : (haskey(cols, :pos_d) ? (-cols[:pos_d]) : nothing)
    atm_seq = alt_vec !== nothing ? [isa_atmosphere(h) for h in alt_vec] : fill(isa_atmosphere(0.0), n)
    mach_vec = get(cols, :mach, [V_vec[i] / atm_seq[i].speed_of_sound for i in 1:n])
    qbar_vec = if haskey(cols, :qbar)
        cols[:qbar]
    elseif alt_vec !== nothing
        [0.5 * atm_seq[i].density * V_vec[i]^2 for i in 1:n]
    else
        0.5 .* Float64(rho) .* (V_vec .^ 2)
    end

    air_seq = [AirData(V_vec[i], alpha_vec[i], beta_vec[i], mach_vec[i], qbar_vec[i]) for i in 1:n]

    gx = get(cols, :gx, zeros(n))
    gy = get(cols, :gy, zeros(n))
    gz = get(cols, :gz, zeros(n))
    omega_seq = [Vec3(gx[i], gy[i], gz[i]) for i in 1:n]

    da = get(cols, :aileron, zeros(n))
    de = get(cols, :elevator, zeros(n))
    dr = get(cols, :rudder, zeros(n))
    dt = get(cols, :throttle, zeros(n))
    ctrl_seq = [ControlDeflections(aileron=da[i], elevator=de[i], rudder=dr[i]) for i in 1:n]

    F_aero_b = if haskey(cols, :fx) && haskey(cols, :fy) && haskey(cols, :fz)
        [Vec3(cols[:fx][i], cols[:fy][i], cols[:fz][i]) for i in 1:n]
    elseif mass !== nothing && haskey(cols, :ax) && haskey(cols, :ay) && haskey(cols, :az)
        F_est = [Vec3(cols[:ax][i], cols[:ay][i], cols[:az][i]) * mass.mass for i in 1:n]
        if propulsion !== nothing
            for i in 1:n
                alt_i = alt_vec === nothing ? 0.0 : alt_vec[i]
                Fp, _ = propulsion_wrench(propulsion, dt[i], air_seq[i], atm_seq[i], alt_i; cg=mass.cg, t=log.times[i])
                F_est[i] = F_est[i] - Fp
            end
        end
        F_est
    else
        nothing
    end

    has_gyro = haskey(cols, :gx) || haskey(cols, :gy) || haskey(cols, :gz)
    M_aero_b = if haskey(cols, :mx) && haskey(cols, :my) && haskey(cols, :mz)
        [Vec3(cols[:mx][i], cols[:my][i], cols[:mz][i]) for i in 1:n]
    elseif mass !== nothing && has_gyro && n >= 2
        J = mass.inertia
        M_est = Vector{Vec3{Float64}}(undef, n)
        for i in 1:n
            i_prev = max(i - 1, 1)
            i_next = min(i + 1, n)
            dt_raw = log.times[i_next] - log.times[i_prev]
            domega = dt_raw > 1e-9 ? ((omega_seq[i_next] - omega_seq[i_prev]) / dt_raw) : Vec3(0.0, 0.0, 0.0)
            w = omega_seq[i]
            Mi = J * domega + cross(w, J * w)
            if propulsion !== nothing
                alt_i = alt_vec === nothing ? 0.0 : alt_vec[i]
                _, Mp = propulsion_wrench(propulsion, dt[i], air_seq[i], atm_seq[i], alt_i; cg=mass.cg, t=log.times[i])
                Mi = Mi - Mp
            end
            M_est[i] = Mi
        end
        M_est
    else
        nothing
    end

    return (
        air_seq=air_seq,
        omega_seq=omega_seq,
        ctrl_seq=ctrl_seq,
        throttle=dt,
        F_aero_b=F_aero_b,
        M_aero_b=M_aero_b,
    )
end
