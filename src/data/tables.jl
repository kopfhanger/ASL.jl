# Multi-Dimensional Gridded Linear Lookup Tables
# Supports arbitrary N-D tables with zero-allocation evaluation and ForwardDiff compatibility.

"""
    LookupTable{N, T, I}

Type-stable N-dimensional gridded linear lookup table with metadata for axis names and units.
Evaluate via callable syntax `tbl(x1, x2, ..., xN)`.
"""
struct LookupTable{N,T<:Real,I}
    itp::I
    axis_names::NTuple{N,String}
    axis_units::NTuple{N,String}
    value_name::String
    value_unit::String
end

Base.ndims(::LookupTable{N}) where {N} = N
Base.eltype(::LookupTable{N,T}) where {N,T} = T

@inline function (tbl::LookupTable{N})(xs::Vararg{Real,N}) where {N}
    return tbl.itp(xs...)
end

"""
    LookupTable(axes::NTuple{N,AbstractVector}, values::AbstractArray{<:Real,N};
                extrapolation=Flat(), axis_names=..., axis_units=...,
                value_name="Value", value_unit="-")

Construct an N-dimensional linear `LookupTable` from strictly increasing axis vectors
and an N-dimensional array `values` matching `size(values) == map(length, axes)`.
"""
function LookupTable(
    axes::NTuple{N,AbstractVector{<:Real}},
    values::AbstractArray{<:Real,N};
    extrapolation=Flat(),
    axis_names::NTuple{N,AbstractString}=ntuple(i -> "x$i", N),
    axis_units::NTuple{N,AbstractString}=ntuple(_ -> "-", N),
    value_name::AbstractString="Value",
    value_unit::AbstractString="-",
) where {N}
    T = float(promote_type(eltype(values), map(eltype, axes)...))
    ax_vecs = ntuple(i -> Vector{T}(axes[i]), N)
    for i in 1:N
        length(ax_vecs[i]) >= 2 || throw(ArgumentError("Axis $i must have at least 2 points"))
        issorted(ax_vecs[i]; lt=<=) || throw(ArgumentError("Axis $i must be strictly increasing"))
        length(ax_vecs[i]) == size(values, i) ||
            throw(DimensionMismatch("Axis $i length $(length(ax_vecs[i])) != size(values, $i) = $(size(values, i))"))
    end
    vals = Array{T,N}(values)
    itp = extrapolate(interpolate(ax_vecs, vals, Gridded(Linear())), extrapolation)
    return LookupTable{N,T,typeof(itp)}(
        itp,
        ntuple(i -> String(axis_names[i]), N),
        ntuple(i -> String(axis_units[i]), N),
        String(value_name),
        String(value_unit),
    )
end

# Convenience 1D constructor
function LookupTable(
    x::AbstractVector{<:Real},
    values::AbstractVector{<:Real};
    kwargs...,
)
    return LookupTable((x,), values; kwargs...)
end

function _parse_header_token(tok::AbstractString)
    m = match(r"^([^\(]+)\((.*)\)$", strip(tok))
    if m === nothing
        return String(strip(tok)), "-"
    end
    return String(strip(m.captures[1])), String(strip(m.captures[2]))
end

"""
    parse_table(io::IO; extrapolation=Flat()) -> LookupTable

Parse a whitespace-delimited Cartesian-grid lookup table from `io`.
Format:
- First non-empty, non-comment (`#`) line is header: `Axis1(unit1) ... AxisN(unitN) Value(unitV)`
- Remaining lines contain `N + 1` numeric columns defining a full Cartesian grid.
"""
function parse_table(io::IO; extrapolation=Flat())
    lines = String[]
    for raw in eachline(io)
        s = strip(raw)
        isempty(s) && continue
        startswith(s, '#') && continue
        push!(lines, s)
    end
    length(lines) >= 3 || throw(ArgumentError("Table must contain a header and at least 2 data rows"))

    header_tokens = split(lines[1])
    ncols = length(header_tokens)
    ncols >= 2 || throw(ArgumentError("Table header must have at least 2 columns"))
    N = ncols - 1

    parsed_headers = [_parse_header_token(tok) for tok in header_tokens]
    axis_names = ntuple(i -> parsed_headers[i][1], N)
    axis_units = ntuple(i -> parsed_headers[i][2], N)
    value_name, value_unit = parsed_headers[end]

    nrows = length(lines) - 1
    coords = Matrix{Float64}(undef, nrows, N)
    vals_flat = Vector{Float64}(undef, nrows)

    for (r, line) in enumerate(@view lines[2:end])
        toks = split(line)
        length(toks) == ncols || throw(ArgumentError("Row $r has $(length(toks)) columns, expected $ncols"))
        for c in 1:N
            coords[r, c] = parse(Float64, toks[c])
        end
        vals_flat[r] = parse(Float64, toks[ncols])
    end

    axes_vecs = ntuple(c -> sort!(unique(@view coords[:, c])), N)
    dims = ntuple(c -> length(axes_vecs[c]), N)
    expected_rows = prod(dims)
    nrows == expected_rows ||
        throw(ArgumentError("Expected full Cartesian grid of $expected_rows rows (dims=$dims), got $nrows rows"))

    # Map each coordinate to its axis index
    idx_maps = ntuple(c -> Dict(v => i for (i, v) in enumerate(axes_vecs[c])), N)
    grid_vals = Array{Float64,N}(undef, dims)
    filled = falses(dims)

    for r in 1:nrows
        I = CartesianIndex(ntuple(c -> idx_maps[c][coords[r, c]], N))
        filled[I] && throw(ArgumentError("Duplicate grid coordinate at row $r"))
        grid_vals[I] = vals_flat[r]
        filled[I] = true
    end
    all(filled) || throw(ArgumentError("Incomplete Cartesian grid in table"))

    return LookupTable(
        axes_vecs,
        grid_vals;
        extrapolation=extrapolation,
        axis_names=axis_names,
        axis_units=axis_units,
        value_name=value_name,
        value_unit=value_unit,
    )
end

"""
    load_table(path::AbstractString; extrapolation=Flat()) -> LookupTable

Load a multi-dimensional gridded linear lookup table from a text file at `path`.
"""
function load_table(path::AbstractString; extrapolation=Flat())
    return open(path, "r") do io
        parse_table(io; extrapolation=extrapolation)
    end
end
