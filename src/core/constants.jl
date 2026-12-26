# Physical and Geodetic Constants (SI Units)

"""Standard gravity at sea level [m/s²]."""
const G0 = 9.80665

"""Specific gas constant for dry air [J/(kg·K)]."""
const R_AIR = 287.05287

"""Ratio of specific heats for dry air (dimensionless)."""
const GAMMA_AIR = 1.4

# WGS-84 Reference Ellipsoid
"""WGS-84 semi-major axis [m]."""
const WGS84_A = 6_378_137.0

"""WGS-84 flattening (dimensionless)."""
const WGS84_F = 1.0 / 298.257223563

"""WGS-84 semi-minor axis [m]."""
const WGS84_B = WGS84_A * (1.0 - WGS84_F)

"""WGS-84 first eccentricity squared (dimensionless)."""
const WGS84_E2 = WGS84_F * (2.0 - WGS84_F)

"""WGS-84 Earth angular velocity [rad/s]."""
const WGS84_OMEGA = 7.292115e-5

"""WGS-84 geocentric gravitational constant [m³/s²]."""
const WGS84_GM = 3.986004418e14
