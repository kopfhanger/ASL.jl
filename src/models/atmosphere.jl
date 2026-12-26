# US Standard Atmosphere 1976 (ISA, 0–86 km) & Air Data

"""
    AtmosphereState{T<:Real}

Local atmospheric properties in SI units:
- `temperature`: static temperature [K]
- `pressure`: static pressure [Pa]
- `density`: air density [kg/m³]
- `speed_of_sound`: local speed of sound [m/s]
- `viscosity`: dynamic viscosity [Pa·s] (Sutherland's law)
"""
struct AtmosphereState{T<:Real}
    temperature::T
    pressure::T
    density::T
    speed_of_sound::T
    viscosity::T
end

# US Standard Atmosphere 1976 layer base geopotential altitudes [m], temperatures [K],
# pressures [Pa] (computed analytically from G0 and R_AIR for continuity), and lapse rates [K/m]
const _ISA_H_BASE = (0.0, 11_000.0, 20_000.0, 32_000.0, 47_000.0, 51_000.0, 71_000.0)
const _ISA_T_BASE = (288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65)
const _ISA_LAPSE  = (-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002)
const _ISA_RE     = 6_356_766.0

function _compute_isa_p_base()
    p = Vector{Float64}(undef, length(_ISA_H_BASE))
    p[1] = 101_325.0
    for i in 1:(length(_ISA_H_BASE) - 1)
        dh = _ISA_H_BASE[i + 1] - _ISA_H_BASE[i]
        Tb = _ISA_T_BASE[i]
        L  = _ISA_LAPSE[i]
        if iszero(L)
            p[i + 1] = p[i] * exp(-G0 * dh / (R_AIR * Tb))
        else
            p[i + 1] = p[i] * ((Tb + L * dh) / Tb)^(-G0 / (R_AIR * L))
        end
    end
    return Tuple(p)
end
const _ISA_P_BASE = _compute_isa_p_base()

"""
    isa_atmosphere(altitude::Real; delta_T::Real=0.0) -> AtmosphereState

Evaluate the 1976 US Standard Atmosphere (ISA) at geometric `altitude` [m]
(valid from sea level up to 86 km; clamped cleanly above 86 km).
Optional `delta_T` [K] shifts static temperature (hot/cold day) while preserving pressure.
"""
function isa_atmosphere(altitude::Real; delta_T::Real=0.0)
    FT = float(promote_type(typeof(altitude), typeof(delta_T)))
    z = clamp(FT(altitude), FT(-5_000.0), FT(86_000.0))
    # Geometric to geopotential altitude
    h = FT(_ISA_RE) * z / (FT(_ISA_RE) + z)

    # Select atmospheric layer (unrolled branchless-friendly search over 7 layers)
    idx = 1
    if h >= FT(_ISA_H_BASE[7])
        idx = 7
    elseif h >= FT(_ISA_H_BASE[6])
        idx = 6
    elseif h >= FT(_ISA_H_BASE[5])
        idx = 5
    elseif h >= FT(_ISA_H_BASE[4])
        idx = 4
    elseif h >= FT(_ISA_H_BASE[3])
        idx = 3
    elseif h >= FT(_ISA_H_BASE[2])
        idx = 2
    end

    h_b = FT(_ISA_H_BASE[idx])
    T_b = FT(_ISA_T_BASE[idx])
    P_b = FT(_ISA_P_BASE[idx])
    L   = FT(_ISA_LAPSE[idx])
    Δh  = h - h_b

    T_std = T_b + L * Δh
    P = if iszero(L)
        P_b * exp(-FT(G0) * Δh / (FT(R_AIR) * T_b))
    else
        P_b * (T_std / T_b)^(-FT(G0) / (FT(R_AIR) * L))
    end

    T = max(T_std + FT(delta_T), FT(1.0))
    ρ = P / (FT(R_AIR) * T)
    a = sqrt(FT(GAMMA_AIR) * FT(R_AIR) * T)
    # Sutherland's law for dynamic viscosity of air
    μ = FT(1.458e-6) * T * sqrt(T) / (T + FT(110.4))

    return AtmosphereState{FT}(T, P, ρ, a, μ)
end

"""
    air_data(v_air_b::AbstractVector, atm::AtmosphereState) -> AirData

Compute complete `AirData(airspeed, alpha, beta, mach, qbar)` from body-frame
air-relative velocity `v_air_b` [m/s] and local `AtmosphereState`.
"""
function air_data(v_air_b::AbstractVector, atm::AtmosphereState)
    ang = air_angles(v_air_b)
    V = ang.airspeed
    FT = promote_type(typeof(V), typeof(atm.density))
    mach = FT(V) / FT(atm.speed_of_sound)
    qbar = FT(0.5) * FT(atm.density) * FT(V) * FT(V)
    return AirData{FT}(FT(V), FT(ang.alpha), FT(ang.beta), mach, qbar)
end
