# Aerodynamic Models (Stability & Control Derivatives)

"""Abstract supertype for all aerodynamic models."""
abstract type AbstractAeroModel end

"""
    ControlDeflections{T<:Real}

Standard fixed-wing control surface deflections [rad] (or normalized in `[0, 1]` for speedbrake):
- `aileron`: aileron deflection ``\\delta_a`` [rad]
- `elevator`: elevator deflection ``\\delta_e`` [rad]
- `rudder`: rudder deflection ``\\delta_r`` [rad]
- `flaps`: flap deflection ``\\delta_f`` [rad]
- `speedbrake`: speedbrake deflection ``\\delta_{sb}``
"""
struct ControlDeflections{T<:Real}
    aileron::T
    elevator::T
    rudder::T
    flaps::T
    speedbrake::T
end

function ControlDeflections(;
    aileron::Real=0.0,
    elevator::Real=0.0,
    rudder::Real=0.0,
    flaps::Real=0.0,
    speedbrake::Real=0.0,
)
    T = float(promote_type(typeof(aileron), typeof(elevator), typeof(rudder),
                           typeof(flaps), typeof(speedbrake)))
    return ControlDeflections{T}(T(aileron), T(elevator), T(rudder), T(flaps), T(speedbrake))
end

"""
    AeroGeometry{T<:Real}

Reference aerodynamic geometry:
- `S`: reference wing area [m²]
- `b`: reference wingspan [m]
- `c_bar`: mean aerodynamic chord [m]
- `aero_ref`: aerodynamic moment reference center in body frame [m]
"""
struct AeroGeometry{T<:Real}
    S::T
    b::T
    c_bar::T
    aero_ref::Vec3{T}
end

function AeroGeometry(; S::Real, b::Real, c_bar::Real, aero_ref::AbstractVector=Vec3(0.0, 0.0, 0.0))
    S > 0 && b > 0 && c_bar > 0 || throw(ArgumentError("S, b, c_bar must be positive"))
    T = float(promote_type(typeof(S), typeof(b), typeof(c_bar), eltype(aero_ref)))
    return AeroGeometry{T}(T(S), T(b), T(c_bar), Vec3{T}(aero_ref[1], aero_ref[2], aero_ref[3]))
end

"""
    LinearAeroModel{T<:Real}

Classical stability-and-control-derivative aerodynamic model:
- Lift:  ``C_L = C_{L0} + C_{L\\alpha}\\alpha + C_{Lq}\\hat{q} + C_{L\\delta_e}\\delta_e + C_{L\\delta_f}\\delta_f``
- Drag:  ``C_D = C_{D0} + k C_L^2 + C_{D\\delta_{sb}}\\delta_{sb}``
- Side:  ``C_Y = C_{Y\\beta}\\beta + C_{Yp}\\hat{p} + C_{Yr}\\hat{r} + C_{Y\\delta_a}\\delta_a + C_{Y\\delta_r}\\delta_r``
- Roll:  ``C_l = C_{l\\beta}\\beta + C_{lp}\\hat{p} + C_{lr}\\hat{r} + C_{l\\delta_a}\\delta_a + C_{l\\delta_r}\\delta_r``
- Pitch: ``C_m = C_{m0} + C_{m\\alpha}\\alpha + C_{mq}\\hat{q} + C_{m\\delta_e}\\delta_e``
- Yaw:   ``C_n = C_{n\\beta}\\beta + C_{np}\\hat{p} + C_{nr}\\hat{r} + C_{n\\delta_a}\\delta_a + C_{n\\delta_r}\\delta_r``

where dimensionless rates are ``\\hat{p} = p b / (2 V_a)``, ``\\hat{q} = q \\bar{c} / (2 V_a)``,
``\\hat{r} = r b / (2 V_a)``.
"""
struct LinearAeroModel{T<:Real} <: AbstractAeroModel
    geom::AeroGeometry{T}
    # Lift & Drag
    CL0::T; CLa::T; CLq::T; CLde::T; CLdf::T
    CD0::T; k_ind::T; CDsb::T
    # Sideforce
    CYb::T; CYp::T; CYr::T; CYda::T; CYdr::T
    # Roll moment
    Clb::T; Clp::T; Clr::T; Clda::T; Cldr::T
    # Pitch moment
    Cm0::T; Cma::T; Cmq::T; Cmde::T
    # Yaw moment
    Cnb::T; Cnp::T; Cnr::T; Cnda::T; Cndr::T
end

function LinearAeroModel(
    geom::AeroGeometry;
    CL0::Real=0.2, CLa::Real=5.0, CLq::Real=4.0, CLde::Real=0.4, CLdf::Real=0.5,
    CD0::Real=0.025, k_ind::Real=0.05, CDsb::Real=0.05,
    CYb::Real=-0.4, CYp::Real=0.0, CYr::Real=0.2, CYda::Real=0.0, CYdr::Real=0.15,
    Clb::Real=-0.08, Clp::Real=-0.45, Clr::Real=0.12, Clda::Real=0.18, Cldr::Real=0.02,
    Cm0::Real=0.02, Cma::Real=-0.6, Cmq::Real=-12.0, Cmde::Real=-1.1,
    Cnb::Real=0.12, Cnp::Real=-0.03, Cnr::Real=-0.18, Cnda::Real=-0.01, Cndr::Real=-0.09,
)
    T = float(promote_type(
        typeof(geom.S),
        typeof(CL0), typeof(CLa), typeof(CLq), typeof(CLde), typeof(CLdf),
        typeof(CD0), typeof(k_ind), typeof(CDsb),
        typeof(CYb), typeof(CYp), typeof(CYr), typeof(CYda), typeof(CYdr),
        typeof(Clb), typeof(Clp), typeof(Clr), typeof(Clda), typeof(Cldr),
        typeof(Cm0), typeof(Cma), typeof(Cmq), typeof(Cmde),
        typeof(Cnb), typeof(Cnp), typeof(Cnr), typeof(Cnda), typeof(Cndr),
    ))
    g = AeroGeometry{T}(T(geom.S), T(geom.b), T(geom.c_bar), Vec3{T}(geom.aero_ref))
    return LinearAeroModel{T}(
        g,
        T(CL0), T(CLa), T(CLq), T(CLde), T(CLdf),
        T(CD0), T(k_ind), T(CDsb),
        T(CYb), T(CYp), T(CYr), T(CYda), T(CYdr),
        T(Clb), T(Clp), T(Clr), T(Clda), T(Cldr),
        T(Cm0), T(Cma), T(Cmq), T(Cmde),
        T(Cnb), T(Cnp), T(Cnr), T(Cnda), T(Cndr),
    )
end

"""
    aero_wrench(aero::LinearAeroModel, air::AirData, omega_b::AbstractVector,
                ctrl::ControlDeflections; cg=Vec3(0.0, 0.0, 0.0), agl=Inf)
        -> NamedTuple{(:force_b, :moment_b)}

Compute aerodynamic force [N] and moment about CG [N·m] in body FRD frame.
"""
function aero_wrench(
    aero::LinearAeroModel,
    air::AirData,
    omega_b::AbstractVector,
    ctrl::ControlDeflections;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    agl::Real=Inf,
)
    FT = float(promote_type(
        typeof(aero.geom.S), typeof(air.airspeed), eltype(omega_b),
        typeof(ctrl.elevator), eltype(cg), typeof(agl),
    ))
    V = FT(air.airspeed)
    α = FT(air.alpha)
    β = FT(air.beta)
    qbar = FT(air.qbar)
    S = FT(aero.geom.S)
    b = FT(aero.geom.b)
    c = FT(aero.geom.c_bar)

    p, q, r = FT(omega_b[1]), FT(omega_b[2]), FT(omega_b[3])
    inv_2V = V > FT(1e-3) ? inv(FT(2) * V) : zero(FT)
    p̂ = p * b * inv_2V
    q̂ = q * c * inv_2V
    r̂ = r * b * inv_2V

    δa = FT(ctrl.aileron)
    δe = FT(ctrl.elevator)
    δr = FT(ctrl.rudder)
    δf = FT(ctrl.flaps)
    δsb = FT(ctrl.speedbrake)

    CL = FT(aero.CL0) + FT(aero.CLa) * α + FT(aero.CLq) * q̂ + FT(aero.CLde) * δe + FT(aero.CLdf) * δf

    # Optional gentle ground effect on induced drag when flying below one wingspan AGL
    ge_factor = if isfinite(agl) && agl < b
        h_ratio = max(FT(agl), zero(FT)) / b
        (FT(16) * h_ratio)^2 / (one(FT) + (FT(16) * h_ratio)^2)
    else
        one(FT)
    end
    CD = FT(aero.CD0) + ge_factor * FT(aero.k_ind) * CL * CL + FT(aero.CDsb) * δsb
    CY = FT(aero.CYb) * β + FT(aero.CYp) * p̂ + FT(aero.CYr) * r̂ + FT(aero.CYda) * δa + FT(aero.CYdr) * δr

    Cl = FT(aero.Clb) * β + FT(aero.Clp) * p̂ + FT(aero.Clr) * r̂ + FT(aero.Clda) * δa + FT(aero.Cldr) * δr
    Cm = FT(aero.Cm0) + FT(aero.Cma) * α + FT(aero.Cmq) * q̂ + FT(aero.Cmde) * δe
    Cn = FT(aero.Cnb) * β + FT(aero.Cnp) * p̂ + FT(aero.Cnr) * r̂ + FT(aero.Cnda) * δa + FT(aero.Cndr) * δr

    # Wind-frame force vector: [-Drag, Sideforce, -Lift] -> transform to body FRD
    qS = qbar * S
    F_w = Vec3{FT}(-qS * CD, qS * CY, -qS * CL)
    F_b = dcm_b_from_w(α, β) * F_w

    M_ref = Vec3{FT}(qS * b * Cl, qS * c * Cm, qS * b * Cn)
    r_arm = Vec3{FT}(aero.geom.aero_ref) - Vec3{FT}(cg[1], cg[2], cg[3])
    M_cg = M_ref + cross(r_arm, F_b)

    return (force_b=F_b, moment_b=M_cg)
end
