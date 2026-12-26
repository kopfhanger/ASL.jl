# Atmospheric Wind Shear, Microburst & MIL-F-8785C Dryden Turbulence Models

"""
    DrydenTurbulence{T<:Real}

MIL-F-8785C / MIL-HDBK-1797 continuous atmospheric turbulence model:
- `W20`: wind speed at 20 ft (6.096 m) AGL [m/s] (Light ≈ 7.7 m/s, Moderate ≈ 15.4 m/s, Severe ≈ 23.2 m/s)
- `wingspan`: aircraft wingspan `b` [m] (used for angular gust scaling)
- `sigma_high`: high-altitude (> 610 m) isotropic turbulence intensity [m/s]
"""
struct DrydenTurbulence{T<:Real}
    W20::T
    wingspan::T
    sigma_high::T
end

function DrydenTurbulence(; W20::Real=7.7, wingspan::Real=10.0, sigma_high::Real=1.5)
    T = float(promote_type(typeof(W20), typeof(wingspan), typeof(sigma_high)))
    return DrydenTurbulence{T}(T(W20), T(wingspan), T(sigma_high))
end

"""
    DrydenState{T<:Real}

Internal discrete filter state for 3-axis translational & rotational Dryden gusts.
"""
struct DrydenState{T<:Real}
    u_g::T
    v_state::SVector{2,T}
    w_state::SVector{2,T}
    p_g::T
    q_g::T
    r_g::T
end

DrydenState(::Type{T}=Float64) where {T<:Real} =
    DrydenState{T}(zero(T), SVector{2,T}(zero(T), zero(T)), SVector{2,T}(zero(T), zero(T)), zero(T), zero(T), zero(T))

@inline function _dryden_params(model::DrydenTurbulence, alt_agl::FT) where {FT}
    h = max(alt_agl, FT(3.0))
    # MIL-F-8785C low-altitude (< 305 m = 1000 ft) vs high-altitude (> 610 m = 2000 ft) blend
    h_ft = h / FT(0.3048)
    σ_w_low = FT(0.1) * FT(model.W20)
    L_w_low = h
    L_u_low = h / (FT(0.177) + FT(0.000823) * h_ft)^FT(1.2)
    σ_u_low = σ_w_low / (FT(0.177) + FT(0.000823) * h_ft)^FT(0.4)

    L_high = FT(533.4) # 1750 ft
    σ_high = FT(model.sigma_high)

    α = clamp((h - FT(304.8)) / FT(304.8), zero(FT), one(FT))
    L_u = (one(FT) - α) * L_u_low + α * L_high
    L_v = L_u
    L_w = (one(FT) - α) * L_w_low + α * L_high
    σ_u = (one(FT) - α) * σ_u_low + α * σ_high
    σ_v = σ_u
    σ_w = (one(FT) - α) * σ_w_low + α * σ_high
    return L_u, L_v, L_w, σ_u, σ_v, σ_w
end

@inline function _step_fo_gust(x::FT, L::FT, σ::FT, V::FT, dt::FT, w_rand::FT) where {FT}
    τ = max(L / max(V, FT(1.0)), FT(1e-3))
    a = exp(-dt / τ)
    b = σ * sqrt(max(one(FT) - a * a, zero(FT)))
    return a * x + b * w_rand
end

@inline function _step_so_gust(st::SVector{2,FT}, L::FT, σ::FT, V::FT, dt::FT, w1::FT, w2::FT) where {FT}
    # Exact 2-state MIL-F-8785C discrete Lyapunov discretization of
    # H(s) = σ * sqrt(τ) * (1 + sqrt(3)*τ*s) / (1 + τ*s)^2
    # Guarantees exact stationary variance σ^2 and exact numerator zero for any dt > 0.
    τ = max(L / max(V, FT(1.0)), FT(1e-3))
    α = dt / τ
    a = exp(-α)
    α_thresh = FT === Float32 ? FT(0.05) : FT(0.01)
    if α < α_thresh
        α2 = α * α
        α3 = α2 * α
        q11 = (α3 / FT(3)) * (one(FT) - FT(1.5) * α + FT(1.2) * α2 - (FT(2) / FT(3)) * α3)
        q12 = (α2 / FT(2)) * (one(FT) - (FT(4) / FT(3)) * α + α2 - (FT(8) / FT(15)) * α3)
        q22 = -FT(0.5) * expm1(-FT(2) * α)
    else
        a2 = a * a
        q11 = FT(0.25) - a2 * (FT(0.25) + FT(0.5) * α + FT(0.5) * α * α)
        q12 = FT(0.25) - a2 * (FT(0.25) + FT(0.5) * α)
        q22 = FT(0.5) * (one(FT) - a2)
    end
    l11 = sqrt(max(q11, zero(FT)))
    l21 = l11 > zero(FT) ? q12 / l11 : zero(FT)
    l22 = sqrt(max(q22 - l21 * l21, zero(FT)))

    x1 = a * (st[1] + α * st[2]) + l11 * w1
    x2 = a * st[2] + l21 * w1 + l22 * w2
    s3 = FT(1.7320508075688772) # sqrt(3)
    y = σ * ((one(FT) - s3) * x1 + s3 * x2)
    return y, SVector{2,FT}(x1, x2)
end

"""
    step_dryden(model::DrydenTurbulence, state::DrydenState, airspeed::Real,
                alt_agl::Real, dt::Real; rng=Random.default_rng())
        -> (v_turb_b::Vec3, omega_turb_b::Vec3, next_state::DrydenState)

Advance the discrete Dryden turbulence filter by `dt` [s] and return zero-allocation
body-frame translational gust velocity `v_turb_b` [m/s] and angular gust rates `omega_turb_b` [rad/s].
"""
function step_dryden(
    model::DrydenTurbulence{T},
    state::DrydenState{TS},
    airspeed::Real,
    alt_agl::Real,
    dt::Real;
    rng::AbstractRNG=Random.default_rng(),
) where {T,TS}
    dt >= 0 || throw(ArgumentError("dt must be non-negative, got $dt"))
    FT = float(promote_type(T, TS, typeof(airspeed), typeof(alt_agl), typeof(dt)))
    V = max(FT(airspeed), FT(1.0))
    dt_T = FT(dt)
    L_u, L_v, L_w, σ_u, σ_v, σ_w = _dryden_params(model, FT(alt_agl))

    u_g = _step_fo_gust(FT(state.u_g), L_u, σ_u, V, dt_T, FT(randn(rng)))
    v_g, v_st = _step_so_gust(SVector{2,FT}(state.v_state), L_v, σ_v, V, dt_T, FT(randn(rng)), FT(randn(rng)))
    w_g, w_st = _step_so_gust(SVector{2,FT}(state.w_state), L_w, σ_w, V, dt_T, FT(randn(rng)), FT(randn(rng)))

    # Rotational gusts (MIL-F-8785C angular PSD approximations)
    b = max(FT(model.wingspan), FT(0.5))
    σ_p = σ_w * sqrt(FT(0.8) / max(L_w * b, FT(1.0))) * (FT(π) * L_w / (FT(4) * b))^(FT(1) / FT(6)) * FT(0.35)
    p_g = _step_fo_gust(FT(state.p_g), FT(4) * b / FT(π), σ_p, V, dt_T, FT(randn(rng)))
    q_g = _step_fo_gust(FT(state.q_g), FT(4) * b / FT(π), σ_w / max(b, FT(1.0)) * FT(0.25), V, dt_T, FT(randn(rng)))
    r_g = _step_fo_gust(FT(state.r_g), FT(3) * b / FT(π), σ_v / max(b, FT(1.0)) * FT(0.25), V, dt_T, FT(randn(rng)))

    return (
        v_turb_b=Vec3{FT}(u_g, v_g, w_g),
        omega_turb_b=Vec3{FT}(p_g, q_g, r_g),
        next_state=DrydenState{FT}(u_g, v_st, w_st, p_g, q_g, r_g),
    )
end

"""
    WindShearModel{T<:Real}

Atmospheric boundary-layer power-law wind profile + linear shear in NED frame:
- `wind_ref_n`: horizontal wind vector at `h_ref` [m/s]
- `h_ref`: reference altitude AGL [m]
- `exponent`: boundary-layer power-law exponent (≈ 0.143 for neutral stability)
- `shear_dn`, `shear_de`: additional linear vertical shear gradients [1/s]
"""
struct WindShearModel{T<:Real}
    wind_ref_n::Vec3{T}
    h_ref::T
    exponent::T
    shear_dn::T
    shear_de::T
end

function WindShearModel(;
    wind_ref_n::AbstractVector=Vec3(10.0, 0.0, 0.0),
    h_ref::Real=100.0,
    exponent::Real=0.143,
    shear_dn::Real=0.0,
    shear_de::Real=0.0,
)
    T = float(promote_type(eltype(wind_ref_n), typeof(h_ref), typeof(exponent), typeof(shear_dn), typeof(shear_de)))
    return WindShearModel{T}(
        Vec3{T}(wind_ref_n[1], wind_ref_n[2], wind_ref_n[3]),
        T(h_ref), T(exponent), T(shear_dn), T(shear_de),
    )
end

"""
    wind_shear_ned(ws::WindShearModel, alt_agl::Real) -> Vec3

Evaluate the altitude-dependent NED wind vector [m/s] from power-law boundary-layer profile
plus linear vertical shear gradients at height `alt_agl` [m].
"""
function wind_shear_ned(ws::WindShearModel{T}, alt_agl::Real) where {T}
    FT = float(promote_type(T, typeof(alt_agl)))
    h = max(FT(alt_agl), FT(0.1))
    scale = (h / max(FT(ws.h_ref), FT(0.1)))^FT(ws.exponent)
    return Vec3{FT}(
        FT(ws.wind_ref_n[1]) * scale + FT(ws.shear_dn) * h,
        FT(ws.wind_ref_n[2]) * scale + FT(ws.shear_de) * h,
        FT(ws.wind_ref_n[3]),
    )
end

"""
    MicroburstModel{T<:Real}

3D axisymmetric microburst downburst & radial outflow model in NED:
- `center_n`: horizontal `[N_c, E_c, 0]` center of downburst [m]
- `radius`: core outflow radius `R_mb` [m]
- `height_scale`: vertical decay height `H_mb` [m]
- `w_peak`: peak downdraft speed (> 0, producing `+D` downward wind) [m/s]
"""
struct MicroburstModel{T<:Real}
    center_n::Vec3{T}
    radius::T
    height_scale::T
    w_peak::T
end

function MicroburstModel(;
    center_n::AbstractVector=Vec3(500.0, 0.0, 0.0),
    radius::Real=400.0,
    height_scale::Real=250.0,
    w_peak::Real=15.0,
)
    radius > 0 || throw(ArgumentError("radius must be positive, got $radius"))
    height_scale > 0 || throw(ArgumentError("height_scale must be positive, got $height_scale"))
    T = float(promote_type(eltype(center_n), typeof(radius), typeof(height_scale), typeof(w_peak)))
    return MicroburstModel{T}(Vec3{T}(center_n[1], center_n[2], zero(T)), T(radius), T(height_scale), T(w_peak))
end

"""
    microburst_wind_ned(mb::MicroburstModel, pos_n::AbstractVector) -> Vec3

Evaluate smooth 3D microburst wind velocity `[w_N, w_E, w_D]` [m/s] at NED `pos_n`.
"""
function microburst_wind_ned(mb::MicroburstModel, pos_n::AbstractVector)
    FT = float(promote_type(typeof(mb.w_peak), eltype(pos_n)))
    dx = FT(pos_n[1]) - FT(mb.center_n[1])
    dy = FT(pos_n[2]) - FT(mb.center_n[2])
    r2 = dx * dx + dy * dy
    h = max(-FT(pos_n[3]), zero(FT))

    R = FT(mb.radius)
    H = FT(mb.height_scale)
    h_n = h / H

    # Smooth C∞ radial outflow peaking near r = R, h -> 0; downdraft peaking near r = 0
    env_r = exp(-r2 / (R * R))
    env_h = exp(-h_n)
    v_rad_over_r = (FT(mb.w_peak) / R) * env_r * env_h * FT(1.6487212707)
    w_down = FT(mb.w_peak) * env_r * (one(FT) - env_h)

    return Vec3{FT}(v_rad_over_r * dx, v_rad_over_r * dy, w_down)
end
