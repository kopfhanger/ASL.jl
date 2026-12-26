# Mass & Inertia Properties

"""
    MassProperties{T<:Real}

Rigid-body mass, center of gravity in body frame, and inertia tensor (with cached inverse):
- `mass`: total mass [kg]
- `cg`: center of gravity position in structural/body reference frame [m]
- `inertia`: 3×3 inertia tensor about CG in body FRD frame [kg·m²]
- `inv_inertia`: precomputed inverse of `inertia` [1/(kg·m²)]
"""
struct MassProperties{T<:Real}
    mass::T
    cg::Vec3{T}
    inertia::Mat3{T}
    inv_inertia::Mat3{T}
end

function MassProperties(mass::Real, inertia::AbstractMatrix; cg::AbstractVector=Vec3(0.0, 0.0, 0.0))
    mass > 0 || throw(ArgumentError("Mass must be positive, got $mass"))
    size(inertia) == (3, 3) || throw(DimensionMismatch("Inertia tensor must be 3×3, got $(size(inertia))"))
    T = float(promote_type(typeof(mass), eltype(inertia), eltype(cg)))
    J = Mat3{T}(inertia)
    tol_sym = T(1e-9) * max(one(T), maximum(abs, J))
    (abs(J[1, 2] - J[2, 1]) <= tol_sym && abs(J[1, 3] - J[3, 1]) <= tol_sym && abs(J[2, 3] - J[3, 2]) <= tol_sym) ||
        throw(ArgumentError("Inertia tensor must be symmetric"))
    m1 = J[1, 1]
    m2 = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
    m3 = det(J)
    (m1 > zero(T) && m2 > zero(T) && m3 > zero(T)) ||
        throw(ArgumentError("Inertia tensor must be positive definite"))
    return MassProperties{T}(T(mass), Vec3{T}(cg[1], cg[2], cg[3]), J, inv(J))
end

"""
    MassProperties(mass, Ixx, Iyy, Izz; Ixz=0.0, Ixy=0.0, Iyz=0.0, cg=Vec3(0.0, 0.0, 0.0))

Construct `MassProperties` from scalar moments and products of inertia in body FRD frame.
Uses standard aerospace sign convention:
```
J = [ Ixx  -Ixy  -Ixz
     -Ixy   Iyy  -Iyz
     -Ixz  -Iyz   Izz ]
```
"""
function MassProperties(
    mass::Real,
    Ixx::Real,
    Iyy::Real,
    Izz::Real;
    Ixz::Real=0.0,
    Ixy::Real=0.0,
    Iyz::Real=0.0,
    cg::AbstractVector=Vec3(0.0, 0.0, 0.0),
)
    T = float(promote_type(typeof(mass), typeof(Ixx), typeof(Iyy), typeof(Izz),
                           typeof(Ixz), typeof(Ixy), typeof(Iyz), eltype(cg)))
    J = Mat3{T}(
         T(Ixx), -T(Ixy), -T(Ixz),
        -T(Ixy),  T(Iyy), -T(Iyz),
        -T(Ixz), -T(Iyz),  T(Izz),
    )
    return MassProperties(T(mass), J; cg=Vec3{T}(cg[1], cg[2], cg[3]))
end

"""
    VariableMassModel{T<:Real}

Linearly interpolates mass, CG, and inertia tensor between `empty` (fuel = 0)
and `full` (fuel = 1) configurations as fuel burns.
"""
struct VariableMassModel{T<:Real}
    empty::MassProperties{T}
    full::MassProperties{T}
end

"""
    mass_properties(model::VariableMassModel, fuel_fraction::Real) -> MassProperties

Evaluate `MassProperties` at clamped `fuel_fraction ∈ [0, 1]`.
"""
function mass_properties(model::VariableMassModel{T}, fuel_fraction::Real) where {T<:Real}
    FT = float(promote_type(T, typeof(fuel_fraction)))
    f = clamp(FT(fuel_fraction), zero(FT), one(FT))
    w0 = one(FT) - f
    m = w0 * model.empty.mass + f * model.full.mass
    cg = w0 * model.empty.cg + f * model.full.cg
    J = w0 * model.empty.inertia + f * model.full.inertia
    return MassProperties{FT}(m, cg, J, inv(J))
end
