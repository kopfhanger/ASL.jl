# Flight Sensor Models (IMU, Barometric Altimeter, Magnetometer, Air-Data, GNSS)
# Supports bias, bias random-walk / Gauss-Markov drift, white noise, and saturation.

"""
    IMUModel{T<:Real}

6-axis strapdown IMU error model in body FRD frame:
- `accel_bias_init`, `gyro_bias_init`: initial turn-on bias [m/s², rad/s]
- `accel_noise_std`, `gyro_noise_std`: sample-level white noise std [m/s², rad/s]
- `accel_rw_std`, `gyro_rw_std`: bias random-walk driving noise std [m/s²/√s, rad/s/√s]
- `accel_tau`, `gyro_tau`: Gauss-Markov bias correlation time [s] (`Inf` = random walk)
- `accel_limit`, `gyro_limit`: symmetric saturation limits [m/s², rad/s]
"""
struct IMUModel{T<:Real}
    accel_bias_init::Vec3{T}
    gyro_bias_init::Vec3{T}
    accel_noise_std::T
    gyro_noise_std::T
    accel_rw_std::T
    gyro_rw_std::T
    accel_tau::T
    gyro_tau::T
    accel_limit::T
    gyro_limit::T
end

function IMUModel(;
    accel_bias_init::AbstractVector=Vec3(0.0, 0.0, 0.0),
    gyro_bias_init::AbstractVector=Vec3(0.0, 0.0, 0.0),
    accel_noise_std::Real=0.02,
    gyro_noise_std::Real=0.001,
    accel_rw_std::Real=1e-4,
    gyro_rw_std::Real=1e-5,
    accel_tau::Real=Inf,
    gyro_tau::Real=Inf,
    accel_limit::Real=160.0,
    gyro_limit::Real=35.0,
)
    T = float(promote_type(
        eltype(accel_bias_init), eltype(gyro_bias_init),
        typeof(accel_noise_std), typeof(gyro_noise_std),
        typeof(accel_rw_std), typeof(gyro_rw_std),
        typeof(accel_tau), typeof(gyro_tau),
        typeof(accel_limit), typeof(gyro_limit),
    ))
    return IMUModel{T}(
        Vec3{T}(accel_bias_init[1], accel_bias_init[2], accel_bias_init[3]),
        Vec3{T}(gyro_bias_init[1], gyro_bias_init[2], gyro_bias_init[3]),
        T(accel_noise_std), T(gyro_noise_std),
        T(accel_rw_std), T(gyro_rw_std),
        T(accel_tau), T(gyro_tau),
        T(accel_limit), T(gyro_limit),
    )
end

"""
    IMUState{T<:Real}

Internal evolving accelerometer and gyroscope bias state `[accel_bias, gyro_bias]` for [`IMUModel`](@ref).
"""
struct IMUState{T<:Real}
    accel_bias::Vec3{T}
    gyro_bias::Vec3{T}
end

IMUState(imu::IMUModel{T}) where {T} = IMUState{T}(imu.accel_bias_init, imu.gyro_bias_init)

"""
    IMUMeasurement{T<:Real}

6-axis body-frame IMU measurement containing specific force `accel_b` [m/s²] and angular rate `gyro_b` [rad/s].
"""
struct IMUMeasurement{T<:Real}
    accel_b::Vec3{T}
    gyro_b::Vec3{T}
end

@inline function _randn3(rng::AbstractRNG, ::Type{T}) where {T}
    return Vec3{T}(T(randn(rng)), T(randn(rng)), T(randn(rng)))
end

@inline function _step_bias(b::Vec3{T}, rw_std::T, tau::T, dt::T, rng::AbstractRNG) where {T}
    w = _randn3(rng, T)
    if isfinite(tau) && tau > zero(T)
        phi = exp(-dt / tau)
        sigma = rw_std * sqrt(T(0.5) * tau * (one(T) - phi * phi))
        return phi * b + sigma * w
    else
        return b + (rw_std * sqrt(dt)) * w
    end
end

"""
    sample_imu(imu::IMUModel, f_true_b::AbstractVector, omega_true_b::AbstractVector,
               state::IMUState, dt::Real; rng=Random.default_rng())
        -> (meas::IMUMeasurement, next_state::IMUState)

Sample noisy, biased, saturated 6-axis IMU measurement from true specific force `f_true_b`
(`force_b / mass`) and body angular rate `omega_true_b`.
"""
function sample_imu(
    imu::IMUModel{T},
    f_true_b::AbstractVector,
    omega_true_b::AbstractVector,
    state::IMUState{S},
    dt::Real;
    rng::AbstractRNG=Random.default_rng(),
) where {T,S}
    FT = float(promote_type(T, S, eltype(f_true_b), eltype(omega_true_b), typeof(dt)))
    dt_FT = FT(dt)
    ba0 = Vec3{FT}(state.accel_bias[1], state.accel_bias[2], state.accel_bias[3])
    bg0 = Vec3{FT}(state.gyro_bias[1], state.gyro_bias[2], state.gyro_bias[3])
    next_ba = _step_bias(ba0, FT(imu.accel_rw_std), FT(imu.accel_tau), dt_FT, rng)
    next_bg = _step_bias(bg0, FT(imu.gyro_rw_std), FT(imu.gyro_tau), dt_FT, rng)

    a_raw = Vec3{FT}(f_true_b[1], f_true_b[2], f_true_b[3]) + next_ba + FT(imu.accel_noise_std) * _randn3(rng, FT)
    g_raw = Vec3{FT}(omega_true_b[1], omega_true_b[2], omega_true_b[3]) + next_bg + FT(imu.gyro_noise_std) * _randn3(rng, FT)

    a_lim = FT(imu.accel_limit)
    g_lim = FT(imu.gyro_limit)
    a_sat = clamp.(a_raw, -a_lim, a_lim)
    g_sat = clamp.(g_raw, -g_lim, g_lim)
    return IMUMeasurement{FT}(a_sat, g_sat), IMUState{FT}(next_ba, next_bg)
end

"""
    BaroAltimeter{T<:Real}

Barometric altimeter error model (altitude `h = -pos_n[3]` [m]).
"""
struct BaroAltimeter{T<:Real}
    bias::T
    noise_std::T
end
function BaroAltimeter(; bias::Real=0.0, noise_std::Real=0.5)
    T = float(promote_type(typeof(bias), typeof(noise_std)))
    return BaroAltimeter{T}(T(bias), T(noise_std))
end

"""
    sample_baro(baro::BaroAltimeter, pos_n::AbstractVector; rng=Random.default_rng()) -> Real

Sample noisy, biased barometric altitude [m] (`-pos_n[3] + bias + noise`).
"""
function sample_baro(baro::BaroAltimeter{T}, pos_n::AbstractVector; rng::AbstractRNG=Random.default_rng()) where {T}
    FT = float(promote_type(T, eltype(pos_n)))
    return FT(-pos_n[3]) + FT(baro.bias) + FT(baro.noise_std) * FT(randn(rng))
end

"""
    MagnetometerModel{T<:Real}

3-axis body-frame magnetometer model with reference NED magnetic field `field_n`.
By default (`normalize_field=false`), `field_n` preserves its physical units and magnitude;
pass `normalize_field=true` to normalize `field_n` to unit length.
"""
struct MagnetometerModel{T<:Real}
    field_n::Vec3{T}
    bias_b::Vec3{T}
    noise_std::T
end

function MagnetometerModel(;
    field_n::AbstractVector=Vec3(0.45, 0.02, 0.89),
    bias_b::AbstractVector=Vec3(0.0, 0.0, 0.0),
    noise_std::Real=0.01,
    normalize_field::Bool=false,
)
    T = float(promote_type(eltype(field_n), eltype(bias_b), typeof(noise_std)))
    fn = Vec3{T}(field_n[1], field_n[2], field_n[3])
    if normalize_field
        nrm = norm(fn)
        nrm > zero(T) || throw(ArgumentError("field_n must be non-zero when normalize_field=true"))
        fn = fn / nrm
    end
    return MagnetometerModel{T}(fn, Vec3{T}(bias_b[1], bias_b[2], bias_b[3]), T(noise_std))
end

"""
    sample_magnetometer(mag::MagnetometerModel, quat::AbstractVector; rng=Random.default_rng()) -> Vec3

Sample a 3-axis body-frame magnetic field measurement from scalar-first attitude quaternion `quat`.
"""
function sample_magnetometer(
    mag::MagnetometerModel{T},
    quat::AbstractVector;
    rng::AbstractRNG=Random.default_rng(),
) where {T}
    length(quat) == 4 || throw(DimensionMismatch("quat must have length 4, got $(length(quat))"))
    FT = float(promote_type(T, eltype(quat)))
    q = SVector{4,FT}(quat[1], quat[2], quat[3], quat[4])
    C_bn = transpose(_dcm_n_from_b_quat(q))
    fn = Vec3{FT}(mag.field_n[1], mag.field_n[2], mag.field_n[3])
    bb = Vec3{FT}(mag.bias_b[1], mag.bias_b[2], mag.bias_b[3])
    return C_bn * fn + bb + FT(mag.noise_std) * _randn3(rng, FT)
end

"""
    GNSSReceiver{T<:Real}

Loosely-coupled NED GNSS position & velocity receiver with optional outage window.
"""
struct GNSSReceiver{T<:Real}
    pos_noise_std::Vec3{T}
    vel_noise_std::Vec3{T}
    outage_start::T
    outage_end::T
end

function GNSSReceiver(;
    pos_noise_std::AbstractVector=Vec3(1.5, 1.5, 2.5),
    vel_noise_std::AbstractVector=Vec3(0.1, 0.1, 0.2),
    outage_start::Real=Inf,
    outage_end::Real=-Inf,
)
    T = float(promote_type(eltype(pos_noise_std), eltype(vel_noise_std), typeof(outage_start), typeof(outage_end)))
    return GNSSReceiver{T}(
        Vec3{T}(pos_noise_std[1], pos_noise_std[2], pos_noise_std[3]),
        Vec3{T}(vel_noise_std[1], vel_noise_std[2], vel_noise_std[3]),
        T(outage_start), T(outage_end),
    )
end

"""
    GNSSMeasurement{T<:Real}

Loosely-coupled NED GNSS measurement containing position `pos_n` [m], velocity `vel_n` [m/s],
and validity flag `valid`.
"""
struct GNSSMeasurement{T<:Real}
    pos_n::Vec3{T}
    vel_n::Vec3{T}
    valid::Bool
end

"""
    sample_gnss(gnss::GNSSReceiver, pos_n::AbstractVector, vel_n::AbstractVector, t::Real=0.0;
                rng=Random.default_rng()) -> GNSSMeasurement

Sample noisy NED GNSS position and velocity (returning `valid=false` during outage windows).
"""
function sample_gnss(
    gnss::GNSSReceiver{T},
    pos_n::AbstractVector,
    vel_n::AbstractVector,
    t::Real=0.0;
    rng::AbstractRNG=Random.default_rng(),
) where {T}
    FT = float(promote_type(T, eltype(pos_n), eltype(vel_n), typeof(t)))
    if FT(t) >= FT(gnss.outage_start) && FT(t) <= FT(gnss.outage_end)
        z3 = Vec3{FT}(zero(FT), zero(FT), zero(FT))
        return GNSSMeasurement{FT}(z3, z3, false)
    end
    p_std = Vec3{FT}(gnss.pos_noise_std[1], gnss.pos_noise_std[2], gnss.pos_noise_std[3])
    v_std = Vec3{FT}(gnss.vel_noise_std[1], gnss.vel_noise_std[2], gnss.vel_noise_std[3])
    p_m = Vec3{FT}(pos_n[1], pos_n[2], pos_n[3]) + p_std .* _randn3(rng, FT)
    v_m = Vec3{FT}(vel_n[1], vel_n[2], vel_n[3]) + v_std .* _randn3(rng, FT)
    return GNSSMeasurement{FT}(p_m, v_m, true)
end

"""
    AirDataSensor{T<:Real}

Pitot-static / alpha-beta vane air-data sensor error model.
"""
struct AirDataSensor{T<:Real}
    airspeed_noise_std::T
    angle_noise_std::T
end
function AirDataSensor(; airspeed_noise_std::Real=0.3, angle_noise_std::Real=deg2rad(0.2))
    T = float(promote_type(typeof(airspeed_noise_std), typeof(angle_noise_std)))
    return AirDataSensor{T}(T(airspeed_noise_std), T(angle_noise_std))
end

"""
    sample_air_data(sensor::AirDataSensor, air::AirData; rng=Random.default_rng()) -> AirData

Sample noisy airspeed, angle of attack, sideslip, Mach number, and dynamic pressure.
"""
function sample_air_data(
    sensor::AirDataSensor{T},
    air::AirData;
    rng::AbstractRNG=Random.default_rng(),
) where {T}
    FT = float(promote_type(T, typeof(air.airspeed), typeof(air.alpha), typeof(air.beta), typeof(air.mach), typeof(air.qbar)))
    V_m = max(FT(air.airspeed) + FT(sensor.airspeed_noise_std) * FT(randn(rng)), zero(FT))
    α_m = FT(air.alpha) + FT(sensor.angle_noise_std) * FT(randn(rng))
    β_m = FT(air.beta) + FT(sensor.angle_noise_std) * FT(randn(rng))
    a_sound = air.airspeed > 1e-3 && air.mach > 1e-6 ? FT(air.airspeed) / FT(air.mach) : FT(340.29)
    M_m = V_m / a_sound
    rho_est = air.airspeed > 1e-3 ? FT(2) * FT(air.qbar) / (FT(air.airspeed)^2) : FT(1.225)
    qbar_m = FT(0.5) * rho_est * V_m^2
    return AirData{FT}(V_m, α_m, β_m, M_m, qbar_m)
end
