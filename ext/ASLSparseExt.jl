module ASLSparseExt

using ASL
using DifferentiationInterface
using SparseConnectivityTracer
using SparseMatrixColorings
using ForwardDiff

const _SPARSE_AD_BACKEND = AutoSparse(
    AutoForwardDiff();
    sparsity_detector=TracerSparsityDetector(),
    coloring_algorithm=GreedyColoringAlgorithm(),
)

"""
    ASL.sparse_jacobian_pattern(f, x::AbstractVector) -> SparseMatrixCSC{Bool,Int}

Trace the exact sparsity pattern of `f(x)` using `SparseConnectivityTracer.TracerSparsityDetector`.
"""
function ASL.sparse_jacobian_pattern(f, x::AbstractVector)
    return SparseConnectivityTracer.jacobian_sparsity(f, x, TracerSparsityDetector())
end

"""
    ASL.sparse_jacobian_pattern(f!, y::AbstractVector, x::AbstractVector) -> SparseMatrixCSC{Bool,Int}

Trace the exact sparsity pattern of in-place `f!(y, x)`.
"""
function ASL.sparse_jacobian_pattern(f!, y::AbstractVector, x::AbstractVector)
    return SparseConnectivityTracer.jacobian_sparsity(f!, y, x, TracerSparsityDetector())
end

"""
    ASL.prepare_sparse_jacobian(f, x::AbstractVector)
    ASL.prepare_sparse_jacobian(f!, y::AbstractVector, x::AbstractVector)

Pre-compute and cache sparsity detection and graph coloring for repeated sparse
Jacobian evaluations via `sparse_jacobian(f, x; prep=...)` or `sparse_jacobian(f!, y, x; prep=...)`.
"""
function ASL.prepare_sparse_jacobian(f, x::AbstractVector)
    return DifferentiationInterface.prepare_jacobian(f, _SPARSE_AD_BACKEND, x)
end

function ASL.prepare_sparse_jacobian(f!, y::AbstractVector, x::AbstractVector)
    return DifferentiationInterface.prepare_jacobian(f!, y, _SPARSE_AD_BACKEND, x)
end

"""
    ASL.sparse_jacobian(f, x::AbstractVector; prep=nothing) -> SparseMatrixCSC

Compute the colored sparse Jacobian of `f(x)` using `DifferentiationInterface.AutoSparse`
with `ForwardDiff`, `TracerSparsityDetector`, and `GreedyColoringAlgorithm`.
Pass `prep = prepare_sparse_jacobian(f, x)` to reuse sparsity tracing and coloring across calls.
"""
function ASL.sparse_jacobian(f, x::AbstractVector; prep=nothing)
    if prep === nothing
        return DifferentiationInterface.jacobian(f, _SPARSE_AD_BACKEND, x)
    end
    return DifferentiationInterface.jacobian(f, prep, _SPARSE_AD_BACKEND, x)
end

"""
    ASL.sparse_jacobian(f!, y::AbstractVector, x::AbstractVector; prep=nothing) -> SparseMatrixCSC

Compute the colored sparse Jacobian of in-place `f!(y, x)`.
Pass `prep = prepare_sparse_jacobian(f!, y, x)` to reuse sparsity tracing and coloring across calls.
"""
function ASL.sparse_jacobian(f!, y::AbstractVector, x::AbstractVector; prep=nothing)
    if prep === nothing
        return DifferentiationInterface.jacobian(f!, y, _SPARSE_AD_BACKEND, x)
    end
    return DifferentiationInterface.jacobian(f!, y, prep, _SPARSE_AD_BACKEND, x)
end

end # module ASLSparseExt
