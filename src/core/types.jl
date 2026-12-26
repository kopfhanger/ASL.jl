# Core Stack-Allocated, AD-Friendly Types

"""3D static vector alias."""
const Vec3{T<:Real} = SVector{3,T}

"""3×3 static matrix alias."""
const Mat3{T<:Real} = SMatrix{3,3,T,9}

"""
    EulerAngles{T<:Real}(phi, theta, psi)

Aerospace 3-2-1 (Z-Y-X) intrinsic Euler angles in radians:
- `phi`: roll angle [rad]
- `theta`: pitch angle [rad]
- `psi`: yaw angle [rad]
"""
struct EulerAngles{T<:Real}
    phi::T
    theta::T
    psi::T
end

function EulerAngles(phi::Real, theta::Real, psi::Real)
    T = float(promote_type(typeof(phi), typeof(theta), typeof(psi)))
    return EulerAngles{T}(T(phi), T(theta), T(psi))
end

"""
    GeodeticPosition{T<:Real}(lat, lon, alt)

WGS-84 geodetic coordinates:
- `lat`: geodetic latitude [rad]
- `lon`: geodetic longitude [rad]
- `alt`: altitude above ellipsoid [m]
"""
struct GeodeticPosition{T<:Real}
    lat::T
    lon::T
    alt::T
end

function GeodeticPosition(lat::Real, lon::Real, alt::Real)
    T = float(promote_type(typeof(lat), typeof(lon), typeof(alt)))
    return GeodeticPosition{T}(T(lat), T(lon), T(alt))
end

"""
    AirData{T<:Real}(airspeed, alpha, beta, mach, qbar)

Aerodynamic flight condition summary:
- `airspeed`: true airspeed [m/s]
- `alpha`: angle of attack [rad]
- `beta`: sideslip angle [rad]
- `mach`: Mach number (dimensionless)
- `qbar`: dynamic pressure [Pa]
"""
struct AirData{T<:Real}
    airspeed::T
    alpha::T
    beta::T
    mach::T
    qbar::T
end

function AirData(airspeed::Real, alpha::Real, beta::Real, mach::Real, qbar::Real)
    T = float(promote_type(typeof(airspeed), typeof(alpha), typeof(beta), typeof(mach), typeof(qbar)))
    return AirData{T}(T(airspeed), T(alpha), T(beta), T(mach), T(qbar))
end
