# Nonlinear Tabulated Aerodynamic Model (TableAeroModel)
# Supports 1D (alpha/beta), 2D (alpha, Mach or alpha, beta), and 3D (alpha, beta, Mach)
# LookupTables with zero-allocation evaluation and full ForwardDiff compatibility.

# Allocation-free ASCII axis-name classification: 1 => alpha, 2 => beta, 3 => mach
@inline function _ascii_lower(b::UInt8)
    return (UInt8('A') <= b <= UInt8('Z')) ? (b + UInt8(32)) : b
end

@inline function _startswith_ci(s::String, prefix::String)
    cu_s = codeunits(s)
    cu_p = codeunits(prefix)
    np = length(cu_p)
    ns = length(cu_s)
    # skip leading ASCII whitespace
    i0 = 1
    while i0 <= ns && (cu_s[i0] == UInt8(' ') || cu_s[i0] == UInt8('\t'))
        i0 += 1
    end
    (ns - i0 + 1) < np && return false
    @inbounds for k in 1:np
        _ascii_lower(cu_s[i0 + k - 1]) == cu_p[k] || return false
    end
    return true
end

@inline function _equals_ci(s::String, target::String)
    cu_s = codeunits(s)
    cu_t = codeunits(target)
    i0 = 1
    i1 = length(cu_s)
    while i0 <= i1 && (cu_s[i0] == UInt8(' ') || cu_s[i0] == UInt8('\t'))
        i0 += 1
    end
    while i1 >= i0 && (cu_s[i1] == UInt8(' ') || cu_s[i1] == UInt8('\t'))
        i1 -= 1
    end
    (i1 - i0 + 1) == length(cu_t) || return false
    @inbounds for k in eachindex(cu_t)
        _ascii_lower(cu_s[i0 + k - 1]) == cu_t[k] || return false
    end
    return true
end

@inline function _aero_axis_id(name::String)::Int
    if _startswith_ci(name, "alpha") || _startswith_ci(name, "aoa") || _equals_ci(name, "a")
        return 1
    elseif _startswith_ci(name, "beta") || _startswith_ci(name, "aos") || _equals_ci(name, "b")
        return 2
    elseif _startswith_ci(name, "mach") || _equals_ci(name, "m")
        return 3
    else
        throw(ArgumentError("Unknown aerodynamic table axis name $(repr(name)). Expected alpha, beta, or mach."))
    end
end

function _validate_aero_table_axes(tbl::LookupTable{N}) where {N}
    (1 <= N <= 3) || throw(ArgumentError("TableAeroModel supports 1D, 2D, and 3D LookupTables, got $(N)D"))
    for d in 1:N
        _aero_axis_id(tbl.axis_names[d])
    end
    return nothing
end

@inline function _pick_aero_axis(id::Int, α::T, β::T, M::T) where {T<:Real}
    return id == 1 ? α : (id == 2 ? β : M)
end

@inline function _eval_aero_table(tbl::LookupTable{1}, α::T, β::T, M::T) where {T<:Real}
    x1 = _pick_aero_axis(_aero_axis_id(tbl.axis_names[1]), α, β, M)
    return tbl(x1)
end

@inline function _eval_aero_table(tbl::LookupTable{2}, α::T, β::T, M::T) where {T<:Real}
    x1 = _pick_aero_axis(_aero_axis_id(tbl.axis_names[1]), α, β, M)
    x2 = _pick_aero_axis(_aero_axis_id(tbl.axis_names[2]), α, β, M)
    return tbl(x1, x2)
end

@inline function _eval_aero_table(tbl::LookupTable{3}, α::T, β::T, M::T) where {T<:Real}
    x1 = _pick_aero_axis(_aero_axis_id(tbl.axis_names[1]), α, β, M)
    x2 = _pick_aero_axis(_aero_axis_id(tbl.axis_names[2]), α, β, M)
    x3 = _pick_aero_axis(_aero_axis_id(tbl.axis_names[3]), α, β, M)
    return tbl(x1, x2, x3)
end

"""
    TableAeroModel{T<:Real, TCL, TCD, TCY, TCl, TCm, TCn} <: AbstractAeroModel

Nonlinear tabulated aerodynamic model combining static `LookupTable`s (`1D`, `2D`, or `3D`)
with dynamic damping and control-surface derivatives:
- `CL_table`, `CD_table`, `CY_table`, `Cl_table`, `Cm_table`, `Cn_table`: static force/moment tables
- Dynamic rate derivatives: `CLq`, `CYp`, `CYr`, `Clp`, `Clr`, `Cmq`, `Cnp`, `Cnr`
- Control derivatives: `CLde`, `CLdf`, `CDde`, `CDsb`, `CYda`, `CYdr`, `Clda`, `Cldr`, `Cmde`, `Cnda`, `Cndr`
"""
struct TableAeroModel{T<:Real,TCL<:LookupTable,TCD<:LookupTable,TCY<:LookupTable,TCl<:LookupTable,TCm<:LookupTable,TCn<:LookupTable} <: AbstractAeroModel
    geom::AeroGeometry{T}
    CL_table::TCL
    CD_table::TCD
    CY_table::TCY
    Cl_table::TCl
    Cm_table::TCm
    Cn_table::TCn
    # Dynamic rate derivatives
    CLq::T; CYp::T; CYr::T; Clp::T; Clr::T; Cmq::T; Cnp::T; Cnr::T
    # Control surface derivatives
    CLde::T; CLdf::T; CDde::T; CDsb::T
    CYda::T; CYdr::T; Clda::T; Cldr::T
    Cmde::T; Cnda::T; Cndr::T
end

function TableAeroModel(
    geom::AeroGeometry;
    CL_table::LookupTable,
    CD_table::LookupTable,
    CY_table::LookupTable,
    Cl_table::LookupTable,
    Cm_table::LookupTable,
    Cn_table::LookupTable,
    CLq::Real=0.0, CYp::Real=0.0, CYr::Real=0.0,
    Clp::Real=0.0, Clr::Real=0.0, Cmq::Real=0.0,
    Cnp::Real=0.0, Cnr::Real=0.0,
    CLde::Real=0.0, CLdf::Real=0.0, CDde::Real=0.0, CDsb::Real=0.0,
    CYda::Real=0.0, CYdr::Real=0.0, Clda::Real=0.0, Cldr::Real=0.0,
    Cmde::Real=0.0, Cnda::Real=0.0, Cndr::Real=0.0,
)
    _validate_aero_table_axes(CL_table)
    _validate_aero_table_axes(CD_table)
    _validate_aero_table_axes(CY_table)
    _validate_aero_table_axes(Cl_table)
    _validate_aero_table_axes(Cm_table)
    _validate_aero_table_axes(Cn_table)
    T = float(promote_type(
        typeof(geom.S),
        typeof(CLq), typeof(CYp), typeof(CYr), typeof(Clp), typeof(Clr),
        typeof(Cmq), typeof(Cnp), typeof(Cnr),
        typeof(CLde), typeof(CLdf), typeof(CDde), typeof(CDsb),
        typeof(CYda), typeof(CYdr), typeof(Clda), typeof(Cldr),
        typeof(Cmde), typeof(Cnda), typeof(Cndr),
    ))
    g = AeroGeometry{T}(T(geom.S), T(geom.b), T(geom.c_bar), Vec3{T}(geom.aero_ref))
    return TableAeroModel{
        T, typeof(CL_table), typeof(CD_table), typeof(CY_table),
        typeof(Cl_table), typeof(Cm_table), typeof(Cn_table),
    }(
        g, CL_table, CD_table, CY_table, Cl_table, Cm_table, Cn_table,
        T(CLq), T(CYp), T(CYr), T(Clp), T(Clr), T(Cmq), T(Cnp), T(Cnr),
        T(CLde), T(CLdf), T(CDde), T(CDsb), T(CYda), T(CYdr), T(Clda), T(Cldr),
        T(Cmde), T(Cnda), T(Cndr),
    )
end

function aero_wrench(
    aero::TableAeroModel,
    air::AirData,
    omega_b::AbstractVector,
    ctrl::ControlDeflections;
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
    agl::Real=Inf,
)
    FT = float(promote_type(
        typeof(aero.geom.S),
        eltype(aero.CL_table), eltype(aero.CD_table), eltype(aero.CY_table),
        eltype(aero.Cl_table), eltype(aero.Cm_table), eltype(aero.Cn_table),
        typeof(air.airspeed), eltype(omega_b),
        typeof(ctrl.elevator), eltype(cg), typeof(agl),
    ))
    V = FT(air.airspeed)
    α = FT(air.alpha)
    β = FT(air.beta)
    M = FT(air.mach)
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

    CL_tbl = FT(_eval_aero_table(aero.CL_table, α, β, M))
    CD_tbl = FT(_eval_aero_table(aero.CD_table, α, β, M))
    CY_tbl = FT(_eval_aero_table(aero.CY_table, α, β, M))
    Cl_tbl = FT(_eval_aero_table(aero.Cl_table, α, β, M))
    Cm_tbl = FT(_eval_aero_table(aero.Cm_table, α, β, M))
    Cn_tbl = FT(_eval_aero_table(aero.Cn_table, α, β, M))

    CL = CL_tbl + FT(aero.CLq) * q̂ + FT(aero.CLde) * δe + FT(aero.CLdf) * δf
    # Smooth C∞ approximation to |δe| at δe = 0 for AD differentiability
    abs_de_smooth = sqrt(δe * δe + FT(1e-12)) - FT(1e-6)
    CD_free = CD_tbl + FT(aero.CDde) * abs_de_smooth + FT(aero.CDsb) * δsb
    # Ground effect reduction on induced drag when flying below one wingspan AGL
    if isfinite(agl) && agl < b
        h_ratio = max(FT(agl), zero(FT)) / b
        t_ge = FT(16) * h_ratio
        ge_factor = (t_ge * t_ge) / (one(FT) + t_ge * t_ge)
        ar = (b * b) / S
        CD_free -= (one(FT) - ge_factor) * (CL * CL) / (FT(π) * ar)
    end
    CD = max(CD_free, zero(FT))
    CY = CY_tbl + FT(aero.CYp) * p̂ + FT(aero.CYr) * r̂ + FT(aero.CYda) * δa + FT(aero.CYdr) * δr

    Cl = Cl_tbl + FT(aero.Clp) * p̂ + FT(aero.Clr) * r̂ + FT(aero.Clda) * δa + FT(aero.Cldr) * δr
    Cm = Cm_tbl + FT(aero.Cmq) * q̂ + FT(aero.Cmde) * δe
    Cn = Cn_tbl + FT(aero.Cnp) * p̂ + FT(aero.Cnr) * r̂ + FT(aero.Cnda) * δa + FT(aero.Cndr) * δr

    qS = qbar * S
    F_w = Vec3{FT}(-qS * CD, qS * CY, -qS * CL)
    F_b = dcm_b_from_w(α, β) * F_w

    M_ref = Vec3{FT}(qS * b * Cl, qS * c * Cm, qS * b * Cn)
    r_arm = Vec3{FT}(aero.geom.aero_ref) - Vec3{FT}(cg[1], cg[2], cg[3])
    M_cg = M_ref + cross(r_arm, F_b)
    return (force_b=F_b, moment_b=M_cg)
end
