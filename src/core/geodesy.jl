# WGS-84 Geodesy & Earth Geometry

"""
    radii_of_curvature(lat::Real) -> NamedTuple{(:R_M, :R_N)}

Compute WGS-84 meridian radius of curvature `R_M` [m] and prime vertical radius
of curvature `R_N` [m] at geodetic latitude `lat` [rad].
"""
function radii_of_curvature(lat::Real)
    FT = float(typeof(lat))
    sϕ = sin(FT(lat))
    denom = one(FT) - FT(WGS84_E2) * sϕ * sϕ
    sq = sqrt(denom)
    R_N = FT(WGS84_A) / sq
    R_M = FT(WGS84_A) * (one(FT) - FT(WGS84_E2)) / (denom * sq)
    return (R_M=R_M, R_N=R_N)
end

"""
    lla_to_ecef(pos::GeodeticPosition) -> Vec3

Convert WGS-84 geodetic coordinates `(lat [rad], lon [rad], alt [m])` to ECEF `[x, y, z]` [m].
"""
function lla_to_ecef(pos::GeodeticPosition{T}) where {T<:Real}
    FT = float(T)
    sϕ, cϕ = sincos(FT(pos.lat))
    sλ, cλ = sincos(FT(pos.lon))
    R_N = FT(WGS84_A) / sqrt(one(FT) - FT(WGS84_E2) * sϕ * sϕ)

    x = (R_N + FT(pos.alt)) * cϕ * cλ
    y = (R_N + FT(pos.alt)) * cϕ * sλ
    z = (R_N * (one(FT) - FT(WGS84_E2)) + FT(pos.alt)) * sϕ
    return Vec3{FT}(x, y, z)
end

"""
    ecef_to_lla(r_ecef::AbstractVector) -> GeodeticPosition

Convert ECEF coordinates `[x, y, z]` [m] to WGS-84 geodetic `(lat [rad], lon [rad], alt [m])`
using Bowring's iterative refinement (sub-nanometer precision, AD-friendly).
"""
function ecef_to_lla(r_ecef::AbstractVector)
    x, y, z = float(r_ecef[1]), float(r_ecef[2]), float(r_ecef[3])
    T = promote_type(typeof(x), typeof(y), typeof(z))
    a = T(WGS84_A)
    b = T(WGS84_B)
    e2 = T(WGS84_E2)
    ep2 = (a * a - b * b) / (b * b)

    lon = atan(y, x)
    p = hypot(x, y)

    if p <= eps(T) * a
        # Polar axis
        lat = z >= zero(T) ? T(π / 2) : -T(π / 2)
        alt = abs(z) - b
        return GeodeticPosition{T}(lat, zero(T), alt)
    end

    # Bowring initial guess
    θ = atan(z * a, p * b)
    sθ, cθ = sincos(θ)
    lat = atan(z + ep2 * b * sθ^3, p - e2 * a * cθ^3)

    # Fixed small number of Newton/Bowring iterations (4 iterations gives < 1e-12 m everywhere)
    for _ in 1:4
        sϕ, cϕ = sincos(lat)
        R_N = a / sqrt(one(T) - e2 * sϕ * sϕ)
        lat = atan(z + e2 * R_N * sϕ, p)
    end

    sϕ, cϕ = sincos(lat)
    R_N = a / sqrt(one(T) - e2 * sϕ * sϕ)
    alt = if abs(cϕ) > T(1e-6)
        p / cϕ - R_N
    else
        z / sϕ - R_N * (one(T) - e2)
    end
    return GeodeticPosition{T}(lat, lon, alt)
end

"""
    dcm_n_from_e(lat::Real, lon::Real) -> Mat3

Direction cosine matrix ``C_{n \\leftarrow e}`` transforming vectors from ECEF (`e`)
to local NED (`n`) at geodetic `(lat, lon)` [rad].
"""
function dcm_n_from_e(lat::Real, lon::Real)
    T = float(promote_type(typeof(lat), typeof(lon)))
    sϕ, cϕ = sincos(T(lat))
    sλ, cλ = sincos(T(lon))
    return Mat3{T}(
        -sϕ * cλ, -sλ, -cϕ * cλ,
        -sϕ * sλ,  cλ, -cϕ * sλ,
              cϕ, zero(T),  -sϕ,
    )
end

"""Direction cosine matrix ``C_{e \\leftarrow n}`` from local NED (`n`) to ECEF (`e`)."""
dcm_e_from_n(lat::Real, lon::Real) = transpose(dcm_n_from_e(lat, lon))

"""
    lla_to_ned(pos::GeodeticPosition, ref::GeodeticPosition) -> Vec3

Convert geodetic position `pos` to local NED coordinates `[N, E, D]` [m]
relative to reference origin `ref`.
"""
function lla_to_ned(pos::GeodeticPosition, ref::GeodeticPosition)
    Δr_e = lla_to_ecef(pos) - lla_to_ecef(ref)
    return dcm_n_from_e(ref.lat, ref.lon) * Δr_e
end

"""
    ned_to_lla(ned::AbstractVector, ref::GeodeticPosition) -> GeodeticPosition

Convert local NED offset `[N, E, D]` [m] relative to reference origin `ref`
back to WGS-84 geodetic coordinates.
"""
function ned_to_lla(ned::AbstractVector, ref::GeodeticPosition)
    r_ref_e = lla_to_ecef(ref)
    Δr_e = dcm_e_from_n(ref.lat, ref.lon) * Vec3(ned[1], ned[2], ned[3])
    return ecef_to_lla(r_ref_e + Δr_e)
end

"""
    great_circle_distance(pos1::GeodeticPosition, pos2::GeodeticPosition; R=6_371_008.8) -> Real

Compute spherical great-circle surface distance [m] between two geodetic positions
using the Haversine formula.
"""
function great_circle_distance(pos1::GeodeticPosition, pos2::GeodeticPosition; R::Real=6_371_008.8)
    T = float(promote_type(typeof(pos1.lat), typeof(pos2.lat), typeof(R)))
    Δϕ = T(pos2.lat) - T(pos1.lat)
    Δλ = T(pos2.lon) - T(pos1.lon)
    a = sin(Δϕ / 2)^2 + cos(T(pos1.lat)) * cos(T(pos2.lat)) * sin(Δλ / 2)^2
    c = 2 * atan(sqrt(clamp(a, zero(T), one(T))), sqrt(clamp(one(T) - a, zero(T), one(T))))
    return T(R) * c
end

"""
    initial_bearing(pos1::GeodeticPosition, pos2::GeodeticPosition) -> Real

Compute initial forward azimuth (bearing) [rad] in `[0, 2π)` from `pos1` to `pos2`,
measured clockwise from true North.
"""
function initial_bearing(pos1::GeodeticPosition, pos2::GeodeticPosition)
    T = float(promote_type(typeof(pos1.lat), typeof(pos2.lat)))
    ϕ1, λ1 = T(pos1.lat), T(pos1.lon)
    ϕ2, λ2 = T(pos2.lat), T(pos2.lon)
    Δλ = λ2 - λ1
    y = sin(Δλ) * cos(ϕ2)
    x = cos(ϕ1) * sin(ϕ2) - sin(ϕ1) * cos(ϕ2) * cos(Δλ)
    return mod(atan(y, x), T(2π))
end

"""
    destination_point(pos::GeodeticPosition, bearing::Real, distance::Real; R=6_371_008.8) -> GeodeticPosition

Compute destination geodetic position after traveling `distance` [m] along
initial `bearing` [rad] on a spherical Earth of radius `R` [m] (preserving `pos.alt`).
"""
function destination_point(pos::GeodeticPosition, bearing::Real, distance::Real; R::Real=6_371_008.8)
    T = float(promote_type(typeof(pos.lat), typeof(bearing), typeof(distance), typeof(R)))
    ϕ1, λ1 = T(pos.lat), T(pos.lon)
    δ = T(distance) / T(R)
    sϕ1, cϕ1 = sincos(ϕ1)
    sδ, cδ = sincos(δ)
    sθ, cθ = sincos(T(bearing))

    ϕ2 = asin(clamp(sϕ1 * cδ + cϕ1 * sδ * cθ, -one(T), one(T)))
    λ2 = λ1 + atan(sθ * sδ * cϕ1, cδ - sϕ1 * sin(ϕ2))
    # Wrap longitude into [-π, π]
    λ2 = mod(λ2 + T(π), T(2π)) - T(π)
    return GeodeticPosition{T}(ϕ2, λ2, T(pos.alt))
end

"""
    gravity_wgs84(lat::Real, alt::Real=0.0) -> Real

Compute local gravitational acceleration magnitude [m/s²] using the WGS-84 Somigliana
normal gravity formula with free-air altitude correction.
"""
function gravity_wgs84(lat::Real, alt::Real=false)
    T = float(promote_type(typeof(lat), typeof(alt)))
    g_e = T(9.7803253359)
    k = T(0.00193185265241)
    sϕ2 = sin(T(lat))^2
    g0_lat = g_e * (one(T) + k * sϕ2) / sqrt(one(T) - T(WGS84_E2) * sϕ2)
    return g0_lat * (T(WGS84_A) / (T(WGS84_A) + T(alt)))^2
end
