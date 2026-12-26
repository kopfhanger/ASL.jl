module ASLModelingToolkitExt

using ASL
using ModelingToolkit
using LinearAlgebra

"""
    ASL.build_mtk_aircraft_system(lin::LinearizedModel; name::Symbol=:aircraft_lin)

Construct and symbolically compile (`mtkcompile`) a `ModelingToolkit.System`
representing the 12-state linearized aircraft dynamics ``\\dot{x} = A x + B u``.
"""
function ASL.build_mtk_aircraft_system(lin::LinearizedModel; name::Symbol=:aircraft_lin)
    nx = size(lin.A, 1)
    nu = size(lin.B, 2)
    @independent_variables t
    @variables x(t)[1:nx] = zeros(nx)
    @variables u(t)[1:nu] = zeros(nu)
    D = Differential(t)

    zero_cols = [j for j in 1:nu if all(k -> abs(lin.B[k, j]) <= 1e-12, 1:nx)]
    eqs = Equation[]
    for i in 1:nx
        rhs_expr = sum(lin.A[i, j] * x[j] for j in 1:nx if abs(lin.A[i, j]) > 1e-12; init=0.0) +
                   sum(lin.B[i, j] * u[j] for j in 1:nu if abs(lin.B[i, j]) > 1e-12; init=0.0)
        push!(eqs, D(x[i]) ~ rhs_expr)
    end
    ps = Num[]
    if !isempty(zero_cols) && nx > 0
        @parameters _zero_input_gain = 0.0
        zero_term = sum(_zero_input_gain * u[j] for j in zero_cols)
        eqs[1] = eqs[1].lhs ~ (eqs[1].rhs + zero_term)
        push!(ps, _zero_input_gain)
    end
    sys = System(eqs, t, [collect(x); collect(u)], ps; name=name)
    compiled = mtkcompile(sys; inputs=collect(u))
    return (system=sys, compiled=compiled, t=t, x=x, u=u)
end

"""
    ASL.build_mtk_aircraft_system(model::AircraftModel; name::Symbol=:aircraft_lin,
                                  condition::TrimCondition=TrimCondition(airspeed=100.0, altitude=0.0))

Trim and linearize `model` at `condition`, then build and compile its symbolic
`ModelingToolkit.System`.
"""
function ASL.build_mtk_aircraft_system(
    model::AircraftModel;
    name::Symbol=:aircraft_lin,
    condition::TrimCondition=TrimCondition(airspeed=100.0, altitude=0.0),
)
    tr = trim_aircraft(model, condition)
    tr.converged || error("build_mtk_aircraft_system: trim_aircraft did not converge at condition $condition (residual_norm=$(tr.residual_norm))")
    lin = linearize_aircraft(model, tr)
    return ASL.build_mtk_aircraft_system(lin; name=name)
end

end # module ASLModelingToolkitExt
