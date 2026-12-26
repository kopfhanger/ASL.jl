# Golden Test Regression Pipeline (M0 / Verification)
# Provides CSV serialization and numerical error-budget comparison for external
# external / textbook / flight-test golden reference datasets.

"""
    GoldenTolerance

Error tolerances for Golden Test column comparisons:
- `atol`: absolute error tolerance
- `rtol`: relative L2 / peak-normalized tolerance
"""
struct GoldenTolerance
    atol::Float64
    rtol::Float64
end
GoldenTolerance(; atol::Real=1e-6, rtol::Real=1e-4) = GoldenTolerance(Float64(atol), Float64(rtol))

"""
    GoldenColumnReport

Per-column numerical comparison summary between reference and candidate trajectories.
"""
struct GoldenColumnReport
    name::Symbol
    max_abs_err::Float64
    rmse::Float64
    rel_l2_err::Float64
    passed::Bool
end

"""
    GoldenReport

Aggregate Golden Test regression report across all compared columns.
"""
struct GoldenReport
    n_rows::Int
    columns::Vector{GoldenColumnReport}
    passed::Bool
end

"""
    save_golden_csv(path::AbstractString, times::AbstractVector, data::AbstractMatrix;
                    col_names=nothing)

Save a trajectory matrix (`n_rows × n_cols`) with leading `time` column to CSV.
"""
function save_golden_csv(
    path::AbstractString,
    times::AbstractVector{<:Real},
    data::AbstractMatrix{<:Real};
    col_names::Union{Nothing,AbstractVector{<:Union{Symbol,AbstractString}}}=nothing,
)
    n_rows, n_cols = size(data)
    length(times) == n_rows || throw(DimensionMismatch("times length must match rows of data"))
    names = col_names === nothing ? ["c$i" for i in 1:n_cols] : String.(col_names)
    length(names) == n_cols || throw(DimensionMismatch("col_names length must match cols of data"))

    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, join(vcat(["time"], names), ","))
        for r in 1:n_rows
            vals = vcat([string(Float64(times[r]))], [string(Float64(data[r, c])) for c in 1:n_cols])
            println(io, join(vals, ","))
        end
    end
    return String(path)
end

function _load_numeric_csv(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), '#'), readlines(path))
    length(lines) >= 2 || throw(ArgumentError("CSV must contain header + at least 1 data row: $path"))
    headers = Symbol.(strip.(split(lines[1], ',')))
    nrows = length(lines) - 1
    ncols = length(headers)
    mat = Matrix{Float64}(undef, nrows, ncols)
    for r in 1:nrows
        toks = split(lines[r + 1], ',')
        length(toks) == ncols || throw(DimensionMismatch("Row $r has $(length(toks)) cols, expected $ncols"))
        for c in 1:ncols
            mat[r, c] = parse(Float64, strip(toks[c]))
        end
    end
    return headers, mat
end

"""
    compare_golden_arrays(ref::AbstractMatrix{<:Real}, cand::AbstractMatrix{<:Real};
                          col_names=nothing, tol=GoldenTolerance()) -> GoldenReport

Compare two numeric matrices (`n_rows × n_cols`) column-by-column against `tol`.
"""
function compare_golden_arrays(
    ref::AbstractMatrix{<:Real},
    cand::AbstractMatrix{<:Real};
    col_names::Union{Nothing,AbstractVector{<:Union{Symbol,AbstractString}}}=nothing,
    tol::GoldenTolerance=GoldenTolerance(),
)
    size(ref) == size(cand) || throw(DimensionMismatch("ref $(size(ref)) != cand $(size(cand))"))
    n_rows, n_cols = size(ref)
    n_rows >= 1 || throw(ArgumentError("ref and cand must contain at least 1 row"))
    names = col_names === nothing ? [Symbol("col$i") for i in 1:n_cols] : Symbol.(col_names)
    length(names) == n_cols || throw(DimensionMismatch("col_names length ($(length(names))) must match cols of ref ($n_cols)"))
    reports = Vector{GoldenColumnReport}(undef, n_cols)
    all_ok = true

    for c in 1:n_cols
        r_col = Float64.(@view ref[:, c])
        c_col = Float64.(@view cand[:, c])
        diff = c_col .- r_col
        max_err = maximum(abs, diff)
        rmse = sqrt(sum(abs2, diff) / n_rows)
        ref_norm = sqrt(sum(abs2, r_col))
        rel_l2 = ref_norm > 1e-12 ? sqrt(sum(abs2, diff)) / ref_norm : max_err
        peak_ref = maximum(abs, r_col)
        ok = (max_err <= tol.atol) || (rel_l2 <= tol.rtol && max_err <= tol.atol + tol.rtol * peak_ref)
        all_ok &= ok
        reports[c] = GoldenColumnReport(names[c], max_err, rmse, rel_l2, ok)
    end
    return GoldenReport(n_rows, reports, all_ok)
end

"""
    compare_golden_csv(ref_path::AbstractString, cand_path::AbstractString;
                       tol=GoldenTolerance()) -> GoldenReport

Load two CSV files (with matching headers and row counts) and compare all columns.
"""
function compare_golden_csv(
    ref_path::AbstractString,
    cand_path::AbstractString;
    tol::GoldenTolerance=GoldenTolerance(),
)
    h_ref, m_ref = _load_numeric_csv(ref_path)
    h_cand, m_cand = _load_numeric_csv(cand_path)
    h_ref == h_cand || throw(ArgumentError("CSV headers mismatch: $h_ref vs $h_cand"))
    return compare_golden_arrays(m_ref, m_cand; col_names=h_ref, tol=tol)
end
