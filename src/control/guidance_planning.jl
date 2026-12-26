# 3D Dubins Path Planning, L1 Path-Following Guidance & Multi-UAV Formation Control (Track 5)

@inline function _wrap_2pi(θ::T) where {T<:Real}
    two_pi = T(2π)
    r = mod(θ, two_pi)
    return (two_pi - r <= T(1e-12)) ? zero(T) : r
end
@inline _wrap_pi(θ::T) where {T<:Real} = mod(θ + T(π), T(2π)) - T(π)

"""
    DubinsPath

Shortest-path Dubins curve in NED horizontal plane with linear altitude ramp:
- `type`: `:LSL`, `:RSR`, `:LSR`, `:RSL`, `:RLR`, `:LRL`
  (in standard NED coordinates where `x = North`, `y = East`, and `psi = atan(dy, dx)`,
  `:L` denotes increasing heading `dpsi/ds = +1/R` and `:R` denotes decreasing heading `dpsi/ds = -1/R`)
- `x0`, `y0`, `z0`, `psi0`: start pose in NED
- `x1`, `y1`, `z1`, `psi1`: goal pose in NED
- `turn_radius`: minimum turning radius `R_min` [m]
- `seg_lengths`: normalized arc lengths `(t, p, q)` (multiply by `turn_radius` for meters)
- `total_length`: total horizontal arc length [m]
"""
struct DubinsPath
    type::Symbol
    x0::Float64
    y0::Float64
    z0::Float64
    psi0::Float64
    x1::Float64
    y1::Float64
    z1::Float64
    psi1::Float64
    turn_radius::Float64
    seg_lengths::NTuple{3,Float64}
    total_length::Float64
end

function _dubins_word(word::Symbol, α::Float64, β::Float64, d::Float64)
    sa, ca = sincos(α)
    sb, cb = sincos(β)
    s_half = sin(0.5 * (α - β))
    c_diff = 4.0 * s_half * s_half # exact 2 - 2*cos(α - β), cancellation-free
    if word === :LSL
        tmp0 = d + sa - sb
        p2 = d^2 + c_diff + 2.0 * d * (sa - sb)
        p2 < 0.0 && return nothing
        tmp1 = atan(cb - ca, tmp0)
        t = _wrap_2pi(-α + tmp1)
        p = sqrt(p2)
        q = _wrap_2pi(β - tmp1)
        return (t, p, q)
    elseif word === :RSR
        tmp0 = d - sa + sb
        p2 = d^2 + c_diff + 2.0 * d * (sb - sa)
        p2 < 0.0 && return nothing
        tmp1 = atan(ca - cb, tmp0)
        t = _wrap_2pi(α - tmp1)
        p = sqrt(p2)
        q = _wrap_2pi(-β + tmp1)
        return (t, p, q)
    elseif word === :LSR
        p2 = d^2 - c_diff + 2.0 * d * (sa + sb)
        p2 < 0.0 && return nothing
        p = sqrt(p2)
        tmp2 = atan(-ca - cb, d + sa + sb) - atan(-2.0, p)
        t = _wrap_2pi(-α + tmp2)
        q = _wrap_2pi(-_wrap_2pi(β) + tmp2)
        return (t, p, q)
    elseif word === :RSL
        p2 = d^2 - c_diff - 2.0 * d * (sa + sb)
        p2 < 0.0 && return nothing
        p = sqrt(p2)
        tmp2 = atan(ca + cb, d - sa - sb) - atan(2.0, p)
        t = _wrap_2pi(α - tmp2)
        q = _wrap_2pi(β - tmp2)
        return (t, p, q)
    elseif word === :RLR
        tmp = (8.0 - d^2 - c_diff + 2.0 * d * (sa - sb)) / 8.0
        abs(tmp) > 1.0 && return nothing
        # Keep p ∈ [π, 2π] (never fold 2π -> 0.0 via _wrap_2pi)
        p = 2π - acos(tmp)
        t = _wrap_2pi(α - atan(ca - cb, d - sa + sb) + p / 2.0)
        q = _wrap_2pi(α - β - t + p)
        return (t, p, q)
    elseif word === :LRL
        tmp = (8.0 - d^2 - c_diff + 2.0 * d * (-sa + sb)) / 8.0
        abs(tmp) > 1.0 && return nothing
        p = 2π - acos(tmp)
        t = _wrap_2pi(-α - atan(ca - cb, d + sa - sb) + p / 2.0)
        q = _wrap_2pi(_wrap_2pi(β) - α - t + p)
        return (t, p, q)
    end
    return nothing
end

"""
    plan_dubins_path(p0::AbstractVector, psi0::Real, p1::AbstractVector, psi1::Real,
                     turn_radius::Real) -> DubinsPath

Plan the shortest 3D Dubins path between NED positions `p0 = [N0, E0, D0]` with heading `psi0`
and `p1 = [N1, E1, D1]` with heading `psi1` for minimum turn radius `turn_radius` [m].
"""
function plan_dubins_path(
    p0::AbstractVector,
    psi0::Real,
    p1::AbstractVector,
    psi1::Real,
    turn_radius::Real,
)
    R = Float64(turn_radius)
    R > 0.0 || throw(ArgumentError("turn_radius must be > 0"))
    dx = Float64(p1[1]) - Float64(p0[1])
    dy = Float64(p1[2]) - Float64(p0[2])
    D = hypot(dx, dy)
    dpsi = abs(_wrap_pi(Float64(psi1) - Float64(psi0)))
    if D <= 1e-12 && dpsi <= 1e-12
        return DubinsPath(
            :LSL,
            Float64(p0[1]), Float64(p0[2]), Float64(p0[3]), Float64(psi0),
            Float64(p1[1]), Float64(p1[2]), Float64(p1[3]), Float64(psi1),
            R, (0.0, 0.0, 0.0), 0.0,
        )
    end
    if dpsi <= 1e-12
        s0, c0 = sincos(Float64(psi0))
        e_lon = dx * c0 + dy * s0
        e_lat = -dx * s0 + dy * c0
        if e_lon >= 0.0 && abs(e_lat) <= 1e-12 * max(R, D)
            return DubinsPath(
                :LSL,
                Float64(p0[1]), Float64(p0[2]), Float64(p0[3]), Float64(psi0),
                Float64(p1[1]), Float64(p1[2]), Float64(p1[3]), Float64(psi1),
                R, (0.0, D / R, 0.0), D,
            )
        end
    end
    d = D / R
    θ = atan(dy, dx)
    α = _wrap_2pi(Float64(psi0) - θ)
    β = _wrap_2pi(Float64(psi1) - θ)

    best_word = :LSL
    best_seg = (0.0, 0.0, 0.0)
    best_cost = Inf
    for w in (:LSL, :RSR, :LSR, :RSL, :RLR, :LRL)
        seg = _dubins_word(w, α, β, d)
        seg === nothing && continue
        cost = seg[1] + seg[2] + seg[3]
        if cost < best_cost
            best_cost = cost
            best_word = w
            best_seg = seg
        end
    end
    return DubinsPath(
        best_word,
        Float64(p0[1]), Float64(p0[2]), Float64(p0[3]), Float64(psi0),
        Float64(p1[1]), Float64(p1[2]), Float64(p1[3]), Float64(psi1),
        R, best_seg, best_cost * R,
    )
end

@inline function _dubins_seg_step(x::Float64, y::Float64, psi::Float64, len_norm::Float64, seg_type::Symbol, R::Float64)
    if seg_type === :L
        ψ1 = psi + len_norm
        x1 = x + R * (sin(ψ1) - sin(psi))
        y1 = y - R * (cos(ψ1) - cos(psi))
        return x1, y1, ψ1
    elseif seg_type === :R
        ψ1 = psi - len_norm
        x1 = x - R * (sin(ψ1) - sin(psi))
        y1 = y + R * (cos(ψ1) - cos(psi))
        return x1, y1, ψ1
    else # :S
        d = len_norm * R
        return x + d * cos(psi), y + d * sin(psi), psi
    end
end

@inline function _dubins_word_types(word::Symbol)
    word === :LSL && return (:L, :S, :L)
    word === :RSR && return (:R, :S, :R)
    word === :LSR && return (:L, :S, :R)
    word === :RSL && return (:R, :S, :L)
    word === :RLR && return (:R, :L, :R)
    return (:L, :R, :L)
end

"""
    sample_dubins_path(path::DubinsPath, s::Real)
        -> NamedTuple{(:pos_n, :heading, :curvature)}

Sample a `DubinsPath` at arc length `s` [m] (`0 <= s <= path.total_length`).
"""
function sample_dubins_path(path::DubinsPath, s::Real)
    R = path.turn_radius
    L_tot = max(path.total_length, 1e-9)
    s_clamped = clamp(Float64(s), 0.0, path.total_length)
    s_norm = s_clamped / R
    t1, t2, t3 = path.seg_lengths
    w1, w2, w3 = _dubins_word_types(path.type)

    x, y, ψ = path.x0, path.y0, path.psi0
    κ = 0.0
    if s_norm <= t1
        x, y, ψ = _dubins_seg_step(x, y, ψ, s_norm, w1, R)
        κ = w1 === :L ? (1.0 / R) : (w1 === :R ? (-1.0 / R) : 0.0)
    elseif s_norm <= t1 + t2
        x, y, ψ = _dubins_seg_step(x, y, ψ, t1, w1, R)
        x, y, ψ = _dubins_seg_step(x, y, ψ, s_norm - t1, w2, R)
        κ = w2 === :L ? (1.0 / R) : (w2 === :R ? (-1.0 / R) : 0.0)
    else
        x, y, ψ = _dubins_seg_step(x, y, ψ, t1, w1, R)
        x, y, ψ = _dubins_seg_step(x, y, ψ, t2, w2, R)
        x, y, ψ = _dubins_seg_step(x, y, ψ, s_norm - t1 - t2, w3, R)
        κ = w3 === :L ? (1.0 / R) : (w3 === :R ? (-1.0 / R) : 0.0)
    end
    z = path.z0 + (s_clamped / L_tot) * (path.z1 - path.z0)
    return (pos_n=Vec3(x, y, z), heading=_wrap_pi(ψ), curvature=κ)
end

"""
    l1_guidance_accel(pos_n::AbstractVector, vel_n::AbstractVector,
                      target_pt_n::AbstractVector; L1=60.0, a_max=30.0) -> Vec3

Compute 3D L1 nonlinear path-following lateral acceleration command in NED [m/s²]
toward a lookahead point `target_pt_n` on the reference path.
"""
function l1_guidance_accel(
    pos_n::AbstractVector,
    vel_n::AbstractVector,
    target_pt_n::AbstractVector;
    L1::Real=60.0,
    a_max::Real=30.0,
)
    L1 > 0 || throw(ArgumentError("L1 must be positive, got $L1"))
    a_max > 0 || throw(ArgumentError("a_max must be positive, got $a_max"))
    FT = float(promote_type(eltype(pos_n), eltype(vel_n), eltype(target_pt_n), typeof(L1), typeof(a_max)))
    vx, vy = FT(vel_n[1]), FT(vel_n[2])
    V_h = hypot(vx, vy)
    if V_h < FT(1e-3)
        return Vec3{FT}(zero(FT), zero(FT), zero(FT))
    end
    dx = FT(target_pt_n[1]) - FT(pos_n[1])
    dy = FT(target_pt_n[2]) - FT(pos_n[2])
    dist = max(hypot(dx, dy), FT(1e-3))

    ψ_v = atan(vy, vx)
    ψ_los = atan(dy, dx)
    η = clamp(_wrap_pi(ψ_los - ψ_v), -FT(π / 2), FT(π / 2))
    a_lat = FT(2) * (V_h^2 / max(FT(L1), dist)) * sin(η)
    a_lat = clamp(a_lat, -FT(a_max), FT(a_max))

    # Lateral unit vector perpendicular to horizontal velocity (right-hand in NED)
    s_v, c_v = sincos(ψ_v)
    a_n = -a_lat * s_v
    a_e =  a_lat * c_v
    return Vec3{FT}(a_n, a_e, zero(FT))
end

"""
    FormationSlot{T<:Real}

Desired follower offset relative to leader in leader's heading frame `[dx_fwd, dy_right, dz_down]` [m].
"""
struct FormationSlot{T<:Real}
    offset_leader::Vec3{T}
    kp::T
    kv::T
end

function FormationSlot(offset::AbstractVector; kp::Real=0.6, kv::Real=1.2)
    T = float(promote_type(eltype(offset), typeof(kp), typeof(kv)))
    return FormationSlot{T}(Vec3{T}(offset[1], offset[2], offset[3]), T(kp), T(kv))
end

"""
    formation_guidance_accel(pos_f::AbstractVector, vel_f::AbstractVector,
                             pos_l::AbstractVector, vel_l::AbstractVector,
                             slot::FormationSlot; a_max=20.0) -> Vec3

Compute NED acceleration command for a follower UAV tracking `slot` relative to the leader.
"""
function formation_guidance_accel(
    pos_f::AbstractVector,
    vel_f::AbstractVector,
    pos_l::AbstractVector,
    vel_l::AbstractVector,
    slot::FormationSlot;
    a_max::Real=20.0,
)
    a_max > 0 || throw(ArgumentError("a_max must be positive, got $a_max"))
    FT = float(promote_type(
        eltype(pos_f), eltype(vel_f), eltype(pos_l), eltype(vel_l),
        eltype(slot.offset_leader), typeof(slot.kp), typeof(slot.kv), typeof(a_max),
    ))
    ψ_l = hypot(FT(vel_l[1]), FT(vel_l[2])) > FT(1e-3) ? atan(FT(vel_l[2]), FT(vel_l[1])) : zero(FT)
    sψ, cψ = sincos(ψ_l)
    off = slot.offset_leader
    off_n = Vec3{FT}(
        cψ * FT(off[1]) - sψ * FT(off[2]),
        sψ * FT(off[1]) + cψ * FT(off[2]),
        FT(off[3]),
    )
    p_des = Vec3{FT}(pos_l[1], pos_l[2], pos_l[3]) + off_n
    e_p = p_des - Vec3{FT}(pos_f[1], pos_f[2], pos_f[3])
    e_v = Vec3{FT}(vel_l[1], vel_l[2], vel_l[3]) - Vec3{FT}(vel_f[1], vel_f[2], vel_f[3])
    a_cmd = FT(slot.kp) * e_p + FT(slot.kv) * e_v
    nrm = norm(a_cmd)
    if nrm > FT(a_max)
        a_cmd = a_cmd * (FT(a_max) / nrm)
    end
    return a_cmd
end

"""
    artificial_potential_avoidance(pos_self::AbstractVector, neighbors::AbstractVector;
                                   d_safe=15.0, k_rep=400.0, a_max=25.0) -> Vec3

Smooth repulsive Artificial Potential Field (APF) collision-avoidance acceleration in NED.
"""
function artificial_potential_avoidance(
    pos_self::AbstractVector,
    neighbors;
    d_safe::Real=15.0,
    k_rep::Real=400.0,
    a_max::Real=25.0,
)
    d_safe > 0 || throw(ArgumentError("d_safe must be positive, got $d_safe"))
    k_rep >= 0 || throw(ArgumentError("k_rep must be non-negative, got $k_rep"))
    a_max > 0 || throw(ArgumentError("a_max must be positive, got $a_max"))
    nb_T = isempty(neighbors) ? eltype(pos_self) : mapreduce(eltype, promote_type, neighbors)
    FT = float(promote_type(eltype(pos_self), nb_T, typeof(d_safe), typeof(k_rep), typeof(a_max)))
    ps = Vec3{FT}(pos_self[1], pos_self[2], pos_self[3])
    a_rep = Vec3{FT}(zero(FT), zero(FT), zero(FT))
    ds = FT(d_safe)
    ds2 = ds * ds
    for nb in neighbors
        pn = Vec3{FT}(nb[1], nb[2], nb[3])
        diff = ps - pn
        d2 = dot(diff, diff)
        if d2 < ds2 && k_rep > zero(k_rep)
            if d2 <= FT(1e-6)
                dir = d2 > zero(FT) ? (diff / sqrt(d2)) : Vec3{FT}(one(FT), zero(FT), zero(FT))
                a_rep += FT(a_max) * dir
            else
                d = sqrt(d2)
                mag = FT(k_rep) * (inv(d) - inv(ds)) / d2
                a_rep += (mag / d) * diff
            end
        end
    end
    nrm = norm(a_rep)
    if nrm > FT(a_max)
        a_rep = a_rep * (FT(a_max) / nrm)
    end
    return a_rep
end
