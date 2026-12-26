# Declarative Multi-Physics System Graph & Composable Simulation Compiler (M8)
# Provides block-diagram composition of 6-DOF airframes, actuators, sensors, and controllers
# with topological sorting, algebraic-loop detection, and SciML ODEProblem compilation.

using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve

"""Abstract supertype for composable declarative system blocks."""
abstract type AbstractSystemBlock end

"""
    AirframeBlock(name::Symbol, model::AircraftModel, x0::RigidBodyState;
                  ground_elevation=0.0, gear_ctrl=GearControls(deployed=false))

6-DOF aircraft plant block with 13 states (`pos_n`, `vel_b`, `quat`, `omega_b`),
4 control inputs `[aileron, elevator, rudder, throttle]`, and 13-state output.
"""
struct AirframeBlock{M<:AircraftModel,T<:Real} <: AbstractSystemBlock
    name::Symbol
    model::M
    x0::RigidBodyState{T}
    ground_elevation::T
    gear_ctrl::GearControls{T}
end

function AirframeBlock(
    name::Symbol,
    model::AircraftModel,
    x0::RigidBodyState;
    ground_elevation::Real=0.0,
    gear_ctrl::GearControls=GearControls(deployed=false),
)
    T = float(promote_type(eltype(x0.pos_n), typeof(ground_elevation), typeof(gear_ctrl.steering)))
    x0_T = RigidBodyState{T}(
        Vec3{T}(x0.pos_n), Vec3{T}(x0.vel_b), SVector{4,T}(x0.quat), Vec3{T}(x0.omega_b),
    )
    gc_T = GearControls{T}(T(gear_ctrl.steering), T(gear_ctrl.brake_left), T(gear_ctrl.brake_right), Bool(gear_ctrl.deployed))
    return AirframeBlock{typeof(model),T}(
        name, model, x0_T, T(ground_elevation), gc_T,
    )
end

"""
    ActuatorBlock(name::Symbol, act::Union{FirstOrderActuator,SecondOrderActuator};
                  x0=0.0, v0=0.0, u0=0.0)

1st-order (1-state) or 2nd-order (2-state) servo actuator block with saturation.
"""
struct ActuatorBlock{A<:Union{FirstOrderActuator,SecondOrderActuator},T<:Real} <: AbstractSystemBlock
    name::Symbol
    actuator::A
    x0::T
    v0::T
    u0::T
end

function ActuatorBlock(
    name::Symbol,
    act::Union{FirstOrderActuator,SecondOrderActuator};
    x0::Real=0.0,
    v0::Real=0.0,
    u0::Real=x0,
)
    T = float(promote_type(typeof(x0), typeof(v0), typeof(u0)))
    return ActuatorBlock{typeof(act),T}(name, act, T(x0), T(v0), T(u0))
end

"""
    SensorLagBlock(name::Symbol; tau=0.02, x0=0.0)

1st-order low-pass sensor/filter dynamics ``\\dot{y} = (u - y) / \\tau``.
"""
struct SensorLagBlock{T<:Real} <: AbstractSystemBlock
    name::Symbol
    tau::T
    x0::T
end

function SensorLagBlock(name::Symbol; tau::Real=0.02, x0::Real=0.0)
    tau > 0 || throw(ArgumentError("tau must be > 0"))
    T = float(promote_type(typeof(tau), typeof(x0)))
    return SensorLagBlock{T}(name, T(tau), T(x0))
end

"""
    GainLawBlock(name::Symbol, fn, nu::Int, ny::Int)

Static algebraic control/guidance law block `y = fn(u, t)` mapping `nu` inputs to `ny` outputs.
"""
struct GainLawBlock{F} <: AbstractSystemBlock
    name::Symbol
    fn::F
    nu::Int
    ny::Int
    function GainLawBlock(name::Symbol, fn::F, nu::Int, ny::Int) where {F}
        nu >= 0 || throw(ArgumentError("nu must be >= 0, got $nu"))
        ny >= 0 || throw(ArgumentError("ny must be >= 0, got $ny"))
        return new{F}(name, fn, nu, ny)
    end
end

block_nstates(::AirframeBlock) = 13
block_nstates(b::ActuatorBlock{<:FirstOrderActuator}) = 1
block_nstates(b::ActuatorBlock{<:SecondOrderActuator}) = 2
block_nstates(::SensorLagBlock) = 1
block_nstates(::GainLawBlock) = 0

block_ninputs(::AirframeBlock) = 4
block_ninputs(::ActuatorBlock) = 1
block_ninputs(::SensorLagBlock) = 1
block_ninputs(b::GainLawBlock) = b.nu

block_noutputs(::AirframeBlock) = 13
block_noutputs(::ActuatorBlock) = 1
block_noutputs(::SensorLagBlock) = 1
block_noutputs(b::GainLawBlock) = b.ny

"""
    SignalConnection(src_block::Symbol, src_idx::Int, dst_block::Symbol, dst_idx::Int)

Directed scalar signal connection from `src_block[src_idx]` to `dst_block[dst_idx]`.
"""
struct SignalConnection
    src_block::Symbol
    src_idx::Int
    dst_block::Symbol
    dst_idx::Int
end

"""
    SystemGraph

Declarative multi-physics block-diagram container holding blocks, directed signal
connections, and default constant inputs for unconnected ports.
"""
struct SystemGraph
    blocks::Vector{AbstractSystemBlock}
    connections::Vector{SignalConnection}
    defaults::Dict{Tuple{Symbol,Int},Float64}
end

function SystemGraph(
    blocks::AbstractVector{<:AbstractSystemBlock},
    connections::AbstractVector{SignalConnection}=SignalConnection[];
    defaults::Dict{Tuple{Symbol,Int},Float64}=Dict{Tuple{Symbol,Int},Float64}(),
)
    names = [b.name for b in blocks]
    length(unique(names)) == length(names) || throw(ArgumentError("Block names must be unique"))
    return SystemGraph(Vector{AbstractSystemBlock}(blocks), Vector{SignalConnection}(connections), defaults)
end

"""
    CompiledSystem

Compiled, topologically ordered multi-physics ODE system ready for SciML integration.
"""
struct CompiledSystem
    graph::SystemGraph
    order::Vector{Int}
    state_ranges::Dict{Symbol,UnitRange{Int}}
    total_states::Int
    u0::Vector{Float64}
end

_is_direct_feedthrough(::GainLawBlock) = true
_is_direct_feedthrough(::AbstractSystemBlock) = false

"""
    compile_system(graph::SystemGraph) -> CompiledSystem

Validate connections, check for algebraic loops among direct-feedthrough blocks,
compute topological evaluation order, and pack initial states.
"""
function compile_system(graph::SystemGraph)
    n = length(graph.blocks)
    name_to_idx = Dict(b.name => i for (i, b) in enumerate(graph.blocks))

    connected_dst = Set{Tuple{Symbol,Int}}()
    for conn in graph.connections
        haskey(name_to_idx, conn.src_block) || throw(ArgumentError("Unknown source block :$(conn.src_block)"))
        haskey(name_to_idx, conn.dst_block) || throw(ArgumentError("Unknown destination block :$(conn.dst_block)"))
        sb = graph.blocks[name_to_idx[conn.src_block]]
        db = graph.blocks[name_to_idx[conn.dst_block]]
        1 <= conn.src_idx <= block_noutputs(sb) || throw(BoundsError(sb, conn.src_idx))
        1 <= conn.dst_idx <= block_ninputs(db) || throw(BoundsError(db, conn.dst_idx))
        dst_key = (conn.dst_block, conn.dst_idx)
        dst_key in connected_dst && throw(ArgumentError("Duplicate connection to destination port $(conn.dst_block)[$(conn.dst_idx)]"))
        push!(connected_dst, dst_key)
    end

    for ((blk_name, port_idx), val) in graph.defaults
        haskey(name_to_idx, blk_name) || throw(ArgumentError("Default input references unknown block :$blk_name"))
        blk = graph.blocks[name_to_idx[blk_name]]
        1 <= port_idx <= block_ninputs(blk) || throw(BoundsError(blk, port_idx))
        isfinite(val) || throw(ArgumentError("Default input for $blk_name[$port_idx] must be finite, got $val"))
    end

    # Topological sort over direct-feedthrough dependencies (strictly causal blocks break cycles)
    adj = [Int[] for _ in 1:n]
    indeg = zeros(Int, n)
    for conn in graph.connections
        si = name_to_idx[conn.src_block]
        di = name_to_idx[conn.dst_block]
        if _is_direct_feedthrough(graph.blocks[di]) && _is_direct_feedthrough(graph.blocks[si])
            if !(di in adj[si])
                push!(adj[si], di)
                indeg[di] += 1
            end
        end
    end

    # Evaluate causal state-output blocks first, then topologically sort feedthrough blocks
    queue = [i for i in 1:n if indeg[i] == 0]
    order = Int[]
    while !isempty(queue)
        u = popfirst!(queue)
        push!(order, u)
        for v in adj[u]
            indeg[v] -= 1
            if indeg[v] == 0
                push!(queue, v)
            end
        end
    end
    length(order) == n || throw(ArgumentError("Algebraic loop detected among direct-feedthrough blocks"))

    # Put strictly-causal blocks before feedthrough blocks so outputs are fresh
    causal_order = [i for i in order if !_is_direct_feedthrough(graph.blocks[i])]
    feed_order = [i for i in order if _is_direct_feedthrough(graph.blocks[i])]
    eval_order = vcat(causal_order, feed_order)

    state_ranges = Dict{Symbol,UnitRange{Int}}()
    u0 = Float64[]
    offset = 1
    for blk in graph.blocks
        ns = block_nstates(blk)
        state_ranges[blk.name] = offset:(offset + ns - 1)
        offset += ns
        if blk isa AirframeBlock
            append!(u0, pack_state(blk.x0))
        elseif blk isa ActuatorBlock{<:FirstOrderActuator}
            push!(u0, Float64(blk.x0))
        elseif blk isa ActuatorBlock{<:SecondOrderActuator}
            push!(u0, Float64(blk.x0), Float64(blk.v0))
        elseif blk isa SensorLagBlock
            push!(u0, Float64(blk.x0))
        end
    end

    return CompiledSystem(graph, eval_order, state_ranges, length(u0), u0)
end

"""
    simulate_system(sys::CompiledSystem, tspan::Tuple{Real,Real};
                    alg=Tsit5(), reltol=1e-6, abstol=1e-8, saveat=Float64[]) -> ODESolution

Simulate a compiled multi-physics `CompiledSystem` with `OrdinaryDiffEqTsit5`.
"""
function simulate_system(
    sys::CompiledSystem,
    tspan::Tuple{Real,Real};
    alg=Tsit5(),
    reltol::Real=1e-6,
    abstol::Real=1e-8,
    saveat=Float64[],
)
    graph = sys.graph
    blocks = graph.blocks
    n = length(blocks)
    name_to_idx = Dict(b.name => i for (i, b) in enumerate(blocks))

    # Precompute input mapping per block
    in_maps = [Vector{Union{Nothing,Tuple{Int,Int}}}(nothing, block_ninputs(b)) for b in blocks]
    for conn in graph.connections
        si = name_to_idx[conn.src_block]
        di = name_to_idx[conn.dst_block]
        in_maps[di][conn.dst_idx] = (si, conn.src_idx)
    end
    default_vecs = [
        Float64[
            haskey(graph.defaults, (b.name, j)) ? graph.defaults[(b.name, j)] :
            (b isa ActuatorBlock && j == 1 ? Float64(b.u0) : 0.0)
            for j in 1:block_ninputs(b)
        ] for b in blocks
    ]

    outputs_f64 = [zeros(Float64, block_noutputs(b)) for b in blocks]
    inputs_f64 = [copy(default_vecs[i]) for i in 1:n]

    function rhs!(du, u, p, t)
        FT = float(promote_type(eltype(u), typeof(t)))
        outputs = FT === Float64 ? outputs_f64 : [zeros(FT, block_noutputs(b)) for b in blocks]
        inputs = FT === Float64 ? inputs_f64 : [FT.(default_vecs[i]) for i in 1:n]

        # 1. Compute outputs in topological order
        for idx in sys.order
            blk = blocks[idx]
            if _is_direct_feedthrough(blk)
                for j in 1:block_ninputs(blk)
                    m = in_maps[idx][j]
                    inputs[idx][j] = m === nothing ? FT(default_vecs[idx][j]) : outputs[m[1]][m[2]]
                end
                y = blk.fn(inputs[idx], t)
                length(y) >= block_noutputs(blk) ||
                    throw(DimensionMismatch("GainLawBlock :$(blk.name) returned $(length(y)) outputs, expected >= $(block_noutputs(blk))"))
                @inbounds for j in 1:block_noutputs(blk)
                    outputs[idx][j] = y[j]
                end
            else
                r = sys.state_ranges[blk.name]
                if blk isa AirframeBlock
                    @inbounds for j in 1:13
                        outputs[idx][j] = u[r[j]]
                    end
                else
                    outputs[idx][1] = u[r[1]]
                end
            end
        end

        # 2. Compute state derivatives for all stateful blocks
        for idx in 1:n
            blk = blocks[idx]
            ns = block_nstates(blk)
            ns == 0 && continue
            for j in 1:block_ninputs(blk)
                m = in_maps[idx][j]
                inputs[idx][j] = m === nothing ? FT(default_vecs[idx][j]) : outputs[m[1]][m[2]]
            end
            r = sys.state_ranges[blk.name]

            if blk isa AirframeBlock
                u13 = SVector{13,FT}(ntuple(k -> @inbounds(FT(u[r[k]])), Val(13)))
                in_v = inputs[idx]
                ctrl = ControlDeflections(aileron=in_v[1], elevator=in_v[2], rudder=in_v[3])
                du13 = aircraft_rhs(
                    u13, blk.model, ctrl, in_v[4], t;
                    gear_ctrl=blk.gear_ctrl, ground_elevation=blk.ground_elevation,
                )
                @inbounds for k in 1:13
                    du[r[k]] = du13[k]
                end
            elseif blk isa ActuatorBlock{<:FirstOrderActuator}
                du[r[1]] = actuator_derivative(blk.actuator, u[r[1]], inputs[idx][1])
            elseif blk isa ActuatorBlock{<:SecondOrderActuator}
                dp, dv = actuator_derivative(blk.actuator, u[r[1]], u[r[2]], inputs[idx][1])
                du[r[1]] = dp
                du[r[2]] = dv
            elseif blk isa SensorLagBlock
                du[r[1]] = (inputs[idx][1] - u[r[1]]) / blk.tau
            end
        end
        return nothing
    end

    prob = ODEProblem(rhs!, copy(sys.u0), (Float64(tspan[1]), Float64(tspan[2])))
    return solve(prob, alg; reltol=reltol, abstol=abstol, saveat=saveat)
end

"""
    system_state_slice(sys::CompiledSystem, sol, block_name::Symbol, idx::Int) -> Vector{Float64}

Extract the state vector of `block_name` at solution step `idx`.
"""
function system_state_slice(sys::CompiledSystem, sol, block_name::Symbol, idx::Int)
    r = sys.state_ranges[block_name]
    return sol.u[idx][r]
end
