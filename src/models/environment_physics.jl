# High-Fidelity Environment & Flight Physics Extensions:
# 1. IGRF-13 Spherical Harmonic Geomagnetic Field Model
# 2. J2/J3 Zonal Harmonic Gravity for Suborbital / Re-entry Dynamics
# 3. Multi-Mode Aero-Servo-Elasticity (ASE) & Flutter Eigenvalue Sweep
# 4. Fuel Slosh Equivalent Pendulum & Variable-CG Coupling
# 5. Runway Roughness PSD, Wet/Icy mu-Slip & Arrestor/Catapult Events

# ------------------------------------------------------------------------------
# 1. IGRF-13 Spherical Harmonic Geomagnetic Model (Degree N = 4, Epoch 2020.0)
# ------------------------------------------------------------------------------

const _IGRF_R_REF = 6371.2e3  # IGRF reference spherical radius [m]

# IGRF-13 (2020.0) main-field Gauss coefficients g_nm, h_nm [nT] and secular variation [nT/yr]
# Indexed by (n, m+1) for n = 1..4, m = 0..n
const _IGRF_G2020 = (
    (-29404.8, -1450.9,     0.0,    0.0,   0.0),  # n=1
    ( -2499.6,  2982.0,  1677.0,    0.0,   0.0),  # n=2
    (  1363.2, -2381.2,  1236.2,  525.7,   0.0),  # n=3
    (   903.0,   809.5,    86.3, -309.4,  48.0),  # n=4
)
const _IGRF_H2020 = (
    (     0.0,  4652.5,     0.0,    0.0,   0.0),  # n=1
    (     0.0, -2991.6,  -734.6,    0.0,   0.0),  # n=2
    (     0.0,   -82.1,   241.9, -543.4,   0.0),  # n=3
    (     0.0,   281.9,  -158.4,  199.7, -349.7), # n=4
)
const _IGRF_DG = (
    (   5.7,   7.4,   0.0,  0.0,  0.0),
    ( -11.0,  -7.0,  -2.1,  0.0,  0.0),
    (   2.2,  -5.9,   3.1, -12.0, 0.0),
    (  -1.2,  -1.6,  -5.9,   5.2, -5.1),
)
const _IGRF_DH = (
    (   0.0, -25.9,   0.0,  0.0,  0.0),
    (   0.0, -30.2, -22.4,  0.0,  0.0),
    (   0.0,   6.0,  -1.1,  0.5,  0.0),
    (   0.0,  -0.1,   6.5,  3.6, -5.0),
)

"""
    GeomagneticFieldResult{T<:Real}

IGRF geomagnetic field evaluation in geodetic NED frame:
- `ned_nT`: `[B_N, B_E, B_D]` in nanoTesla [nT]
- `ned_gauss`: `[B_N, B_E, B_D]` in Gauss [G] (`1 G = 1e5 nT`)
- `declination`: magnetic declination [rad] (positive East)
- `inclination`: magnetic inclination / dip angle [rad] (positive downward)
- `horizontal_intensity_nT`: horizontal field magnitude `H` [nT]
- `total_intensity_nT`: total field magnitude `F` [nT]
"""
struct GeomagneticFieldResult{T<:Real}
    ned_nT::Vec3{T}
    ned_gauss::Vec3{T}
    declination::T
    inclination::T
    horizontal_intensity_nT::T
    total_intensity_nT::T
end

"""
    igrf_magnetic_field(pos::GeodeticPosition; year::Real=2025.0) -> GeomagneticFieldResult

Evaluate IGRF-13 spherical harmonic geomagnetic reference vector at geodetic
`(lat, lon, alt)` and decimal `year`. Zero heap allocations, AD-friendly.
"""
function igrf_magnetic_field(pos::GeodeticPosition{T}; year::Real=2025.0) where {T<:Real}
    FT = float(promote_type(T, typeof(year)))
    dt_yr = clamp(FT(year) - FT(2020.0), FT(-10.0), FT(15.0))

    r_ecef = lla_to_ecef(pos)
    r = norm(r_ecef)
    # Geocentric latitude phi_c and co-latitude theta (AD-safe at poles lat = ±π/2)
    sϕ_c = clamp(r_ecef[3] / r, FT(-1.0), FT(1.0))
    one_minus_s2 = one(FT) - sϕ_c * sϕ_c
    cϕ_c = one_minus_s2 > FT(1e-16) ? sqrt(one_minus_s2) : zero(FT)
    ϕ_c = atan(sϕ_c, cϕ_c)
    sθ = max(cϕ_c, FT(1e-8))
    cθ = sϕ_c
    λ = FT(pos.lon)

    # Schmidt semi-normalized P[n, m+1] and dP/dtheta for n=1..4 (immutable SMatrix -> 0 alloc)
    P = zero(SMatrix{5,5,FT})
    dP = zero(SMatrix{5,5,FT})
    P = Base.setindex(P, one(FT), 1, 1)
    for n in 1:4
        # Diagonal sectorial term (m = n)
        if n == 1
            P = Base.setindex(P, sθ, 2, 2)
            dP = Base.setindex(dP, cθ, 2, 2)
        else
            k = sqrt(FT(2n - 1) / FT(2n))
            P = Base.setindex(P, k * sθ * P[n, n], n + 1, n + 1)
            dP = Base.setindex(dP, k * (sθ * dP[n, n] + cθ * P[n, n]), n + 1, n + 1)
        end
        # Sub-diagonal and zonal terms (m = 0..n-1)
        for m in 0:(n - 1)
            if n == 1 && m == 0
                P = Base.setindex(P, cθ, 2, 1)
                dP = Base.setindex(dP, -sθ, 2, 1)
            elseif m == n - 1
                k = sqrt(FT(2n - 1))
                P = Base.setindex(P, k * cθ * P[n, m + 1], n + 1, m + 1)
                dP = Base.setindex(dP, k * (cθ * dP[n, m + 1] - sθ * P[n, m + 1]), n + 1, m + 1)
            else
                denom = sqrt(FT(n * n - m * m))
                a1 = FT(2n - 1) / denom
                a2 = sqrt(FT((n - 1)^2 - m * m)) / denom
                P = Base.setindex(P, a1 * cθ * P[n, m + 1] - a2 * P[n - 1, m + 1], n + 1, m + 1)
                dP = Base.setindex(dP, a1 * (cθ * dP[n, m + 1] - sθ * P[n, m + 1]) - a2 * dP[n - 1, m + 1], n + 1, m + 1)
            end
        end
    end

    ratio = FT(_IGRF_R_REF) / r
    Br = zero(FT)
    Bθ = zero(FT)
    Bλ = zero(FT)
    r_pow = ratio * ratio  # (a/r)^2 for n=1 -> (a/r)^(n+2) starts at n=1 => (a/r)^3

    for n in 1:4
        r_pow *= ratio
        gn_row = _IGRF_G2020[n]
        hn_row = _IGRF_H2020[n]
        dg_row = _IGRF_DG[n]
        dh_row = _IGRF_DH[n]
        for m in 0:n
            g_nm = FT(gn_row[m + 1]) + dt_yr * FT(dg_row[m + 1])
            h_nm = FT(hn_row[m + 1]) + dt_yr * FT(dh_row[m + 1])
            smλ, cmλ = sincos(FT(m) * λ)
            gh_c = g_nm * cmλ + h_nm * smλ
            gh_s = g_nm * smλ - h_nm * cmλ
            p_val = P[n + 1, m + 1]
            dp_val = dP[n + 1, m + 1]
            Br += r_pow * FT(n + 1) * gh_c * p_val
            Bθ -= r_pow * gh_c * dp_val
            Bλ += r_pow * FT(m) * gh_s * p_val / sθ
        end
    end

    # Geocentric NED components (X' = -Bθ, Y' = Bλ, Z' = -Br) -> rotate by (lat - phi_c) to geodetic NED
    X_gc = -Bθ
    Y_gc = Bλ
    Z_gc = -Br
    ψ_rot = FT(pos.lat) - ϕ_c
    sψ, cψ = sincos(ψ_rot)
    B_N = X_gc * cψ + Z_gc * sψ
    B_E = Y_gc
    B_D = -X_gc * sψ + Z_gc * cψ

    ned_nT = Vec3{FT}(B_N, B_E, B_D)
    ned_G = ned_nT * FT(1e-5)
    H = hypot(B_N, B_E)
    F = norm(ned_nT)
    decl = atan(B_E, B_N)
    incl = atan(B_D, H)
    return GeomagneticFieldResult{FT}(ned_nT, ned_G, decl, incl, H, F)
end

# ------------------------------------------------------------------------------
# 2. J2 / J3 Zonal Harmonic Gravity (ECEF & Geodetic NED)
# ------------------------------------------------------------------------------

"WGS-84 second zonal harmonic gravity coefficient ``J_2`` (dimensionless)."
const WGS84_J2 = 1.08262668355315e-3
"WGS-84 third zonal harmonic gravity coefficient ``J_3`` (dimensionless)."
const WGS84_J3 = -2.53265648533224e-6

"""
    gravity_j2_j3_ecef(r_ecef::AbstractVector) -> Vec3

Pure gravitational acceleration `[gx, gy, gz]` [m/s²] in ECEF including WGS-84
monopole, ``J_2`` oblateness, and ``J_3`` pear-shaped zonal harmonics.
"""
function gravity_j2_j3_ecef(r_ecef::AbstractVector{T}) where {T<:Real}
    FT = float(T)
    x, y, z = FT(r_ecef[1]), FT(r_ecef[2]), FT(r_ecef[3])
    r2 = x * x + y * y + z * z
    r = sqrt(r2)
    inv_r = inv(r)
    inv_r2 = inv_r * inv_r
    μ_r3 = FT(WGS84_GM) * inv_r2 * inv_r

    z_r = z * inv_r
    z_r2 = z_r * z_r
    Re_r = FT(WGS84_A) * inv_r
    Re_r2 = Re_r * Re_r

    # J2 contribution
    c2 = FT(1.5) * FT(WGS84_J2) * Re_r2
    f2_xy = one(FT) + c2 * (one(FT) - FT(5.0) * z_r2)
    f2_z = one(FT) + c2 * (FT(3.0) - FT(5.0) * z_r2)

    # J3 contribution
    c3 = FT(2.5) * FT(WGS84_J3) * Re_r2 * Re_r
    f3_xy = c3 * z_r * (FT(3.0) - FT(7.0) * z_r2)
    # z-term uses ∂U_3/∂z = +(GM / r^2) * (5/2) * J3 * (Re/r)^3 * (7 z_r^4 - 6 z_r^2 + 3/5)
    g3_z_add = +FT(WGS84_GM) * inv_r2 * c3 * (FT(7.0) * z_r2 * z_r2 - FT(6.0) * z_r2 + FT(0.6))

    gx = -μ_r3 * x * (f2_xy + f3_xy)
    gy = -μ_r3 * y * (f2_xy + f3_xy)
    gz = -μ_r3 * z * f2_z + g3_z_add
    return Vec3{FT}(gx, gy, gz)
end

"""
    gravity_j2_j3_ned(pos::GeodeticPosition) -> Vec3

Apparent local gravity vector `[g_N, g_E, g_D]` [m/s²] in geodetic NED including
WGS-84 ``J_2/J_3`` gravitational harmonics and Earth-rotation centrifugal acceleration.
"""
function gravity_j2_j3_ned(pos::GeodeticPosition{T}) where {T<:Real}
    FT = float(T)
    r_e = lla_to_ecef(pos)
    g_grav_e = gravity_j2_j3_ecef(r_e)
    # Centrifugal acceleration in ECEF: a_cent = -omega x (omega x r) = omega^2 * [x, y, 0]
    ω2 = FT(WGS84_OMEGA) * FT(WGS84_OMEGA)
    g_app_e = g_grav_e + Vec3{FT}(ω2 * r_e[1], ω2 * r_e[2], zero(FT))
    return dcm_n_from_e(pos.lat, pos.lon) * g_app_e
end

# ------------------------------------------------------------------------------
# 3. Multi-Mode Aero-Servo-Elasticity (ASE) & Flutter Eigenvalue Sweep
# ------------------------------------------------------------------------------

"""
    AeroElasticMode{T<:Real}

Single structural generalized mode (e.g. wing first bending or torsion):
- `name`: mode identifier
- `omega_n`: natural frequency [rad/s]
- `zeta`: structural damping ratio
- `gen_mass`: generalized mass [kg·m² or kg]
"""
struct AeroElasticMode{T<:Real}
    name::String
    omega_n::T
    zeta::T
    gen_mass::T
    function AeroElasticMode{T}(name::AbstractString, omega_n::T, zeta::T, gen_mass::T) where {T<:Real}
        omega_n > zero(T) || throw(ArgumentError("omega_n must be positive, got $omega_n"))
        zeta >= zero(T) || throw(ArgumentError("zeta must be non-negative, got $zeta"))
        gen_mass > zero(T) || throw(ArgumentError("gen_mass must be positive, got $gen_mass"))
        return new{T}(String(name), omega_n, zeta, gen_mass)
    end
end
function AeroElasticMode(name::AbstractString, omega_n::Real, zeta::Real, gen_mass::Real)
    T = float(promote_type(typeof(omega_n), typeof(zeta), typeof(gen_mass)))
    return AeroElasticMode{T}(name, T(omega_n), T(zeta), T(gen_mass))
end
function AeroElasticMode(name::AbstractString, omega_n::Real, zeta::Real; gen_mass::Real=1.0)
    return AeroElasticMode(name, omega_n, zeta, gen_mass)
end

"""
    ASEModel{T<:Real}

Linearized coupled multi-mode aero-servo-elastic model:
``M \\ddot{\\eta} + (C_s + q_\\infty / V_a \\, C_a) \\dot{\\eta} + (K_s + q_\\infty K_a) \\eta = q_\\infty B_u u``
"""
struct ASEModel{T<:Real}
    modes::Vector{AeroElasticMode{T}}
    K_aero::Matrix{T}
    C_aero::Matrix{T}
    B_aero::Matrix{T}
end

function ASEModel(
    modes::Vector{<:AeroElasticMode},
    K_aero::AbstractMatrix,
    C_aero::AbstractMatrix;
    B_aero::AbstractMatrix=zeros(length(modes), 1),
)
    n = length(modes)
    n >= 1 || throw(ArgumentError("ASEModel requires at least 1 structural mode"))
    all(m -> m.omega_n > 0 && m.zeta >= 0 && m.gen_mass > 0, modes) || throw(ArgumentError("All AeroElasticModes must have omega_n > 0, zeta >= 0, and gen_mass > 0"))
    size(K_aero) == (n, n) || throw(ArgumentError("K_aero must be $(n)×$(n)"))
    size(C_aero) == (n, n) || throw(ArgumentError("C_aero must be $(n)×$(n)"))
    size(B_aero, 1) == n || throw(ArgumentError("B_aero must have $n rows, got $(size(B_aero, 1))"))
    T = float(promote_type(eltype(first(modes).omega_n), eltype(K_aero), eltype(C_aero), eltype(B_aero)))
    m_vec = [AeroElasticMode{T}(m.name, T(m.omega_n), T(m.zeta), T(m.gen_mass)) for m in modes]
    return ASEModel{T}(m_vec, Matrix{T}(K_aero), Matrix{T}(C_aero), Matrix{T}(B_aero))
end

"""Construct state-space matrices `(A, B)` for `ASEModel` at airspeed `Va` and dynamic pressure `qbar`."""
function ase_state_space(ase::ASEModel{T}, qbar::Real, Va::Real) where {T}
    n = length(ase.modes)
    FT = float(promote_type(T, typeof(qbar), typeof(Va)))
    M_inv = Diagonal([inv(FT(m.gen_mass)) for m in ase.modes])
    K_s = Diagonal([FT(m.gen_mass) * FT(m.omega_n)^2 for m in ase.modes])
    C_s = Diagonal([2 * FT(m.zeta) * FT(m.omega_n) * FT(m.gen_mass) for m in ase.modes])

    V_eff = max(FT(Va), FT(1.0))
    K_tot = K_s + FT(qbar) * Matrix{FT}(ase.K_aero)
    C_tot = C_s + (FT(qbar) / V_eff) * Matrix{FT}(ase.C_aero)

    A = zeros(FT, 2n, 2n)
    A[1:n, (n + 1):2n] = I(n)
    A[(n + 1):2n, 1:n] = -M_inv * K_tot
    A[(n + 1):2n, (n + 1):2n] = -M_inv * C_tot

    nu = size(ase.B_aero, 2)
    B = zeros(FT, 2n, nu)
    B[(n + 1):2n, :] = FT(qbar) * M_inv * Matrix{FT}(ase.B_aero)
    return (A=A, B=B)
end

"""
    FlutterResult{T<:Real}

Result of [`flutter_eigenvalue_sweep`](@ref) containing swept `airspeeds`, `max_real_parts`,
`min_damping`, critical `flutter_speed` [m/s], `flutter_frequency_rad` [rad/s], and `flutter_detected`.
"""
struct FlutterResult{T<:Real}
    airspeeds::Vector{T}
    max_real_parts::Vector{T}
    min_damping::Vector{T}
    flutter_speed::T
    flutter_frequency_rad::T
    flutter_detected::Bool
end

"""
    flutter_eigenvalue_sweep(ase::ASEModel, airspeeds::AbstractVector; altitude::Real=0.0) -> FlutterResult

Sweep airspeeds at `altitude`, compute coupled ASE eigenvalues, and linearly interpolate
the critical flutter onset speed where ``\\max \\text{Re}(\\lambda) = 0``.
"""
function flutter_eigenvalue_sweep(ase::ASEModel{T}, airspeeds::AbstractVector{<:Real}; altitude::Real=0.0) where {T}
    nV = length(airspeeds)
    nV >= 1 || throw(ArgumentError("airspeeds must be non-empty"))
    atm = isa_atmosphere(altitude)
    Vs = Float64.(airspeeds)
    max_re = Vector{Float64}(undef, nV)
    min_zeta = Vector{Float64}(undef, nV)
    crit_freq = Vector{Float64}(undef, nV)

    for i in 1:nV
        Va = Vs[i]
        qbar = 0.5 * atm.density * Va * Va
        ss_ase = ase_state_space(ase, qbar, Va)
        ev = eigvals(ss_ase.A)
        idx = argmax(real.(ev))
        max_re[i] = real(ev[idx])
        crit_freq[i] = abs(imag(ev[idx]))
        # Minimum damping ratio across oscillatory modes
        zetas = [abs(λ) > 1e-8 ? -real(λ) / abs(λ) : 0.0 for λ in ev]
        min_zeta[i] = minimum(zetas)
    end

    flutter_detected = false
    v_flut = Inf
    w_flut = NaN
    if max_re[1] > 0.0
        flutter_detected = true
        v_flut = Vs[1]
        w_flut = crit_freq[1]
    else
        for i in 1:(nV - 1)
            if max_re[i] <= 0.0 && max_re[i + 1] > 0.0
                frac = -max_re[i] / (max_re[i + 1] - max_re[i])
                v_flut = Vs[i] + frac * (Vs[i + 1] - Vs[i])
                w_flut = crit_freq[i] + frac * (crit_freq[i + 1] - crit_freq[i])
                flutter_detected = true
                break
            end
        end
    end

    return FlutterResult{Float64}(Vs, max_re, min_zeta, v_flut, w_flut, flutter_detected)
end

# ------------------------------------------------------------------------------
# 4. Fuel Slosh Equivalent Pendulum & Variable-CG Coupling
# ------------------------------------------------------------------------------

"""
    FuelSloshModel{T<:Real}

Equivalent 2-axis spherical pendulum model for propellant slosh + tank depletion:
- `tank_pos_b`: tank hinge position in body FRD frame [m]
- `pendulum_length`: equivalent pendulum arm [m]
- `damping_ratio`: baffle damping ratio
- `initial_fuel_mass`: initial sloshing propellant mass [kg]
- `mass_flow_rate`: burn rate ``\\dot{m} \\ge 0`` [kg/s]
"""
struct FuelSloshModel{T<:Real}
    tank_pos_b::Vec3{T}
    pendulum_length::T
    damping_ratio::T
    initial_fuel_mass::T
    mass_flow_rate::T
end
function FuelSloshModel(;
    tank_pos_b::AbstractVector=Vec3(0.0, 0.0, 0.0),
    pendulum_length::Real=0.45,
    damping_ratio::Real=0.08,
    initial_fuel_mass::Real=200.0,
    mass_flow_rate::Real=0.2,
)
    pendulum_length > 0 || throw(ArgumentError("pendulum_length must be positive, got $pendulum_length"))
    damping_ratio >= 0 || throw(ArgumentError("damping_ratio must be non-negative, got $damping_ratio"))
    initial_fuel_mass >= 0 || throw(ArgumentError("initial_fuel_mass must be non-negative, got $initial_fuel_mass"))
    mass_flow_rate >= 0 || throw(ArgumentError("mass_flow_rate must be non-negative, got $mass_flow_rate"))
    T = float(promote_type(eltype(tank_pos_b), typeof(pendulum_length), typeof(damping_ratio),
                           typeof(initial_fuel_mass), typeof(mass_flow_rate)))
    return FuelSloshModel{T}(
        Vec3{T}(tank_pos_b[1], tank_pos_b[2], tank_pos_b[3]),
        T(pendulum_length), T(damping_ratio), T(initial_fuel_mass), T(mass_flow_rate),
    )
end

"""
    FuelSloshState{T<:Real}

State of the 2-axis equivalent fuel-slosh pendulum (`theta_x`, `theta_y`, `omega_x`, `omega_y`)
and remaining propellant mass `fuel_mass` [kg].
"""
struct FuelSloshState{T<:Real}
    theta_x::T
    theta_y::T
    omega_x::T
    omega_y::T
    fuel_mass::T
end
FuelSloshState(m::FuelSloshModel{T}) where {T} = FuelSloshState{T}(zero(T), zero(T), zero(T), zero(T), m.initial_fuel_mass)

"""
    fuel_slosh_rhs(slosh::FuelSloshModel, st::FuelSloshState, f_b::AbstractVector, dry_mass::Real)

Compute slosh pendulum state derivatives, body-frame slosh disturbance force/moment,
and instantaneous CG shift due to fuel depletion and pendulum swing.
"""
function fuel_slosh_rhs(
    slosh::FuelSloshModel{T},
    st::FuelSloshState{S},
    f_b::AbstractVector,
    dry_mass::Real,
) where {T,S}
    FT = float(promote_type(T, S, eltype(f_b), typeof(dry_mass)))
    m_f = max(zero(FT), FT(st.fuel_mass))
    L = FT(slosh.pendulum_length)
    g_eff = max(FT(1.0), -FT(f_b[3]))  # downward specific force drives restoring stiffness
    ω_n = sqrt(g_eff / L)
    c = FT(2) * FT(slosh.damping_ratio) * ω_n

    # Pendulum driven by lateral/longitudinal body specific forces (f_x, f_y)
    α_x =  (FT(f_b[2]) / L) - ω_n^2 * FT(st.theta_x) - c * FT(st.omega_x)
    α_y = -(FT(f_b[1]) / L) - ω_n^2 * FT(st.theta_y) - c * FT(st.omega_y)
    m_dot = m_f > zero(FT) ? -FT(slosh.mass_flow_rate) : zero(FT)

    st_dot = FuelSloshState{FT}(FT(st.omega_x), FT(st.omega_y), α_x, α_y, m_dot)

    # Slosh reaction force & moment on airframe
    F_slosh_b = m_f * Vec3{FT}(
        -L * α_y,
         L * α_x,
        zero(FT),
    )
    tank_p = Vec3{FT}(slosh.tank_pos_b)
    M_slosh_b = cross(tank_p, F_slosh_b)

    # Instantaneous CG offset contributed by sloshing mass
    p_mass = tank_p + L * Vec3{FT}(sin(FT(st.theta_y)), -sin(FT(st.theta_x)), cos(FT(st.theta_x)) * cos(FT(st.theta_y)))
    cg_shift = (m_f / (FT(dry_mass) + m_f)) * p_mass
    return (state_dot=st_dot, force_b=F_slosh_b, moment_b=M_slosh_b, cg_shift_b=cg_shift)
end

# ------------------------------------------------------------------------------
# 5. Runway Surface Roughness, Wet/Icy mu-Slip & Arrestor/Catapult Events
# ------------------------------------------------------------------------------

"""
    RunwaySurfaceModel{T<:Real}

Runway surface condition & roughness profile:
- `condition`: `:dry`, `:wet`, or `:icy`
- `roughness_amp`: RMS spatial bump amplitude [m]
- `mu_peak`: dry peak tire-runway friction coefficient
"""
struct RunwaySurfaceModel{T<:Real}
    condition::Symbol
    roughness_amp::T
    mu_peak::T
end
function RunwaySurfaceModel(; condition::Symbol=:dry, roughness_amp::Real=0.008, mu_peak::Real=0.85)
    condition in (:dry, :wet, :icy) || throw(ArgumentError("condition must be :dry, :wet, or :icy"))
    T = float(promote_type(typeof(roughness_amp), typeof(mu_peak)))
    return RunwaySurfaceModel{T}(condition, T(roughness_amp), T(mu_peak))
end

"""Deterministic multi-wavelength runway elevation profile `z_ground(x)` [m] (positive up)."""
@inline function runway_elevation_profile(surf::RunwaySurfaceModel{T}, x_m::Real) where {T}
    FT = float(promote_type(T, typeof(x_m)))
    x = FT(x_m)
    A = FT(surf.roughness_amp)
    return A * (FT(0.6) * sin(FT(2π) * x / FT(18.0)) + FT(0.3) * sin(FT(2π) * x / FT(4.5)) + FT(0.1) * cos(FT(2π) * x / FT(1.3)))
end

"""Pacejka-style tire ``\\mu(s)`` curve for `:dry`, `:wet`, or `:icy` runway vs. slip ratio `s ∈ [0, 1]`."""
@inline function tire_mu_slip(surf::RunwaySurfaceModel{T}, slip_ratio::Real) where {T}
    FT = float(promote_type(T, typeof(slip_ratio)))
    s = clamp(abs(FT(slip_ratio)), zero(FT), one(FT))
    scale = surf.condition === :dry ? one(FT) : (surf.condition === :wet ? FT(0.55) : FT(0.22))
    μ_max = FT(surf.mu_peak) * scale
    # Magic-formula approximation peaking around s ≈ 0.15
    B = surf.condition === :icy ? FT(8.0) : FT(12.0)
    C = FT(1.65)
    return μ_max * sin(C * atan(B * s))
end

"""Carrier / runway arrestor hook cable model."""
struct ArrestorHookModel{T<:Real}
    wire_x::T
    max_runout::T
    stiffness::T
    damping::T
end
function ArrestorHookModel(; wire_x::Real=100.0, max_runout::Real=90.0, stiffness::Real=45_000.0, damping::Real=12_000.0)
    max_runout > 0 || throw(ArgumentError("max_runout must be positive, got $max_runout"))
    stiffness >= 0 || throw(ArgumentError("stiffness must be non-negative, got $stiffness"))
    damping >= 0 || throw(ArgumentError("damping must be non-negative, got $damping"))
    T = float(promote_type(typeof(wire_x), typeof(max_runout), typeof(stiffness), typeof(damping)))
    return ArrestorHookModel{T}(T(wire_x), T(max_runout), T(stiffness), T(damping))
end

"""
    arrestor_force(hook::ArrestorHookModel, pos_n, vel_n;
                   engaged=true, runway_heading=0.0, wire_pos_n=nothing) -> Vec3

Compute arrestor-wire braking force `[F_N, F_E, F_D]` [N] in NED along `runway_heading` [rad].
When `wire_pos_n` is `nothing`, the wire is placed at `hook.wire_x * [cos(ψ), sin(ψ), 0]` in NED.
Velocity `vel_n` is in NED and projected onto the runway unit vector `u_rwy`.
"""
function arrestor_force(
    hook::ArrestorHookModel{T},
    pos_n::AbstractVector,
    vel_n::AbstractVector;
    engaged::Bool=true,
    runway_heading::Real=0.0,
    wire_pos_n::Union{Nothing,AbstractVector}=nothing,
) where {T}
    FT = float(promote_type(
        T, eltype(pos_n), eltype(vel_n), typeof(runway_heading),
        wire_pos_n === nothing ? T : eltype(wire_pos_n),
    ))
    engaged || return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    sψ, cψ = sincos(FT(runway_heading))
    u_rwy = Vec3{FT}(cψ, sψ, zero(FT))
    if wire_pos_n === nothing
        dx = FT(pos_n[1]) * cψ + FT(pos_n[2]) * sψ - FT(hook.wire_x)
    else
        rel = Vec3{FT}(pos_n[1], pos_n[2], pos_n[3]) - Vec3{FT}(wire_pos_n[1], wire_pos_n[2], wire_pos_n[3])
        dx = dot(rel, u_rwy)
    end
    v_rwy = dot(Vec3{FT}(vel_n[1], vel_n[2], vel_n[3]), u_rwy)
    if dx <= zero(FT) || dx >= FT(hook.max_runout) || v_rwy <= zero(FT)
        return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    end
    F_mag = FT(hook.stiffness) * dx + FT(hook.damping) * v_rwy
    return -F_mag * u_rwy
end

"""Catapult launch shuttle force model."""
struct CatapultModel{T<:Real}
    stroke_length::T
    thrust_force::T
end
function CatapultModel(; stroke_length::Real=90.0, thrust_force::Real=320_000.0)
    stroke_length >= 0 || throw(ArgumentError("stroke_length must be non-negative, got $stroke_length"))
    thrust_force >= 0 || throw(ArgumentError("thrust_force must be non-negative, got $thrust_force"))
    T = float(promote_type(typeof(stroke_length), typeof(thrust_force)))
    return CatapultModel{T}(T(stroke_length), T(thrust_force))
end

"""
    catapult_force(cat::CatapultModel, pos_n;
                   armed=true, runway_heading=0.0, origin_n=Vec3(0.0, 0.0, 0.0)) -> Vec3

Compute catapult launch force `[F_N, F_E, F_D]` [N] in NED along `runway_heading` while
displacement along `u_rwy = [cos(ψ), sin(ψ), 0]` from `origin_n` satisfies `0 <= s <= stroke_length`.
"""
function catapult_force(
    cat::CatapultModel{T},
    pos_n::AbstractVector;
    armed::Bool=true,
    runway_heading::Real=0.0,
    origin_n::AbstractVector=Vec3(0.0, 0.0, 0.0),
) where {T}
    FT = float(promote_type(T, eltype(pos_n), typeof(runway_heading), eltype(origin_n)))
    armed || return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    sψ, cψ = sincos(FT(runway_heading))
    u_rwy = Vec3{FT}(cψ, sψ, zero(FT))
    x = (FT(pos_n[1]) - FT(origin_n[1])) * cψ + (FT(pos_n[2]) - FT(origin_n[2])) * sψ
    if x >= zero(FT) && x <= FT(cat.stroke_length)
        return FT(cat.thrust_force) * u_rwy
    end
    return Vec3{FT}(zero(FT), zero(FT), zero(FT))
end
