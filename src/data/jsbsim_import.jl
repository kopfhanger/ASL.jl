# Pure-Julia JSBSim <fdm_config> XML Importer (Zero External Dependencies)
# Parses metrics, mass_balance, propulsion, and aerodynamics (1D/2D/3D tables & derivatives)
# into ASL.jl AircraftModel{MassProperties, TableAeroModel, SimpleJetEngine}.

struct _XMLNode
    tag::String
    attrs::Dict{String,String}
    children::Vector{_XMLNode}
    text::String
end

function _strip_xml_comments_and_pi(s::AbstractString)
    s1 = replace(s, r"<!--.*?-->"s => "")
    s2 = replace(s1, r"<\?.*?\?>"s => "")
    s3 = replace(s2, r"<!\[CDATA\[(.*?)\]\]>"s => s"\1")
    s4 = replace(s3, r"<!DOCTYPE\s+[^>\[]*(?:\[[^\]]*\])?\s*>"s => "")
    return s4
end

function _find_xml_tag_end(s::AbstractString, lt::Int)
    in_quote = '\0'
    idx = nextind(s, lt)
    n = lastindex(s)
    while idx <= n
        ch = s[idx]
        if in_quote == '\0'
            if ch == '"' || ch == '\''
                in_quote = ch
            elseif ch == '>'
                return idx
            end
        elseif ch == in_quote
            in_quote = '\0'
        end
        idx = nextind(s, idx)
    end
    return nothing
end

function _parse_xml_attrs(attr_str::AbstractString)
    attrs = Dict{String,String}()
    for m in eachmatch(r"([A-Za-z0-9_:\-]+)\s*=\s*(?:\"([^\"]*)\"|'([^']*)')", attr_str)
        k = m.captures[1]
        v = m.captures[2] !== nothing ? m.captures[2] : something(m.captures[3], "")
        attrs[k] = v
    end
    return attrs
end

function _parse_xml(xml_str::AbstractString)
    clean = _strip_xml_comments_and_pi(xml_str)
    stack = _XMLNode[]
    roots = _XMLNode[]
    pos = firstindex(clean)
    n = lastindex(clean)

    while pos <= n
        lt = findnext('<', clean, pos)
        if lt === nothing
            break
        end
        if lt > pos && !isempty(stack)
            txt = strip(clean[pos:prevind(clean, lt)])
            if !isempty(txt)
                top = stack[end]
                new_txt = isempty(top.text) ? String(txt) : (top.text * "\n" * String(txt))
                stack[end] = _XMLNode(top.tag, top.attrs, top.children, new_txt)
            end
        end

        gt = _find_xml_tag_end(clean, lt)
        gt === nothing && throw(ArgumentError("Malformed XML: unclosed '<'"))
        inside = strip(clean[nextind(clean, lt):prevind(clean, gt)])
        pos = nextind(clean, gt)

        isempty(inside) && continue
        if startswith(inside, "/")
            close_tag = strip(inside[2:end])
            isempty(stack) && throw(ArgumentError("Unexpected closing tag </$close_tag>"))
            node = pop!(stack)
            lowercase(node.tag) == lowercase(close_tag) || throw(ArgumentError(
                "Mismatched closing tag </$close_tag> for <$(node.tag)>",
            ))
            if isempty(stack)
                push!(roots, node)
            else
                push!(stack[end].children, node)
            end
        else
            self_close = endswith(inside, "/")
            body = self_close ? strip(inside[1:prevind(inside, lastindex(inside))]) : inside
            sp = findfirst(isspace, body)
            if sp === nothing
                tag = String(body)
                attrs = Dict{String,String}()
            else
                tag = String(body[1:prevind(body, sp)])
                attrs = _parse_xml_attrs(body[nextind(body, sp):end])
            end
            node = _XMLNode(tag, attrs, _XMLNode[], "")
            if self_close
                if isempty(stack)
                    push!(roots, node)
                else
                    push!(stack[end].children, node)
                end
            else
                push!(stack, node)
            end
        end
    end

    isempty(stack) || throw(ArgumentError("Unclosed XML tag <$(stack[end].tag)>"))
    isempty(roots) && throw(ArgumentError("No root XML element found"))
    return roots[1]
end

_xml_find(node::_XMLNode, tag::AbstractString) =
    [c for c in node.children if lowercase(c.tag) == lowercase(tag)]

function _xml_find_first(node::_XMLNode, tag::AbstractString)
    for c in node.children
        lowercase(c.tag) == lowercase(tag) && return c
    end
    return nothing
end

function _jsbsim_unit_factor(unit_str::AbstractString, kind::Symbol; warnings::Union{Nothing,Vector{String}}=nothing)
    u = uppercase(strip(unit_str))
    if kind === :area
        (u == "FT2" || u == "FT^2") && return 0.09290304
        (u == "M2" || u == "M^2" || isempty(u)) && return 1.0
    elseif kind === :length
        u == "FT" && return 0.3048
        u == "IN" && return 0.0254
        (u == "M" || isempty(u)) && return 1.0
    elseif kind === :mass
        u == "LBS" && return 0.45359237
        u == "SLUG" && return 14.593902937
        (u == "KG" || isempty(u)) && return 1.0
    elseif kind === :inertia
        (u == "SLUG*FT2" || u == "SLUG*FT^2") && return 1.3558179483314
        (u == "KG*M2" || u == "KG*M^2" || isempty(u)) && return 1.0
    elseif kind === :force
        u == "LBF" && return 4.4482216152605
        (u == "N" || isempty(u)) && return 1.0
    end
    msg = "Unknown JSBSim unit '$unit_str' for $kind; assuming SI scale 1.0"
    if warnings !== nothing
        push!(warnings, msg)
    else
        @warn msg
    end
    return 1.0
end

# Convert JSBSim structural coordinates (+X aft, +Y right, +Z up; default unit IN)
# to ASL body FRD coordinates (+X forward, +Y right, +Z down) in meters.
function _parse_jsbsim_location(node::_XMLNode; warnings::Union{Nothing,Vector{String}}=nothing)
    xc = _xml_find_first(node, "x")
    yc = _xml_find_first(node, "y")
    zc = _xml_find_first(node, "z")
    f = _jsbsim_unit_factor(get(node.attrs, "unit", "IN"), :length; warnings=warnings)
    x = xc === nothing ? 0.0 : parse(Float64, strip(xc.text)) * f
    y = yc === nothing ? 0.0 : parse(Float64, strip(yc.text)) * f
    z = zc === nothing ? 0.0 : parse(Float64, strip(zc.text)) * f
    return Vec3(-x, y, -z)
end

function _jsbsim_axis_name(var_name::AbstractString)
    v = lowercase(var_name)
    occursin("alpha", v) && return "alpha"
    occursin("beta", v) && return "beta"
    occursin("mach", v) && return "mach"
    return String(strip(var_name))
end

function _jsbsim_axis_scale(var_name::AbstractString)
    v = lowercase(var_name)
    occursin("deg", v) && return deg2rad(1.0)
    return 1.0
end

function _parse_jsbsim_table_node(tbl_node::_XMLNode)
    ivars = _xml_find(tbl_node, "independentVar")
    row_var = "alpha"; col_var = "mach"; tbl_var = "mach"
    for iv in ivars
        lk = lowercase(get(iv.attrs, "lookup", "row"))
        nm = strip(iv.text)
        if lk == "row"
            row_var = nm
        elseif lk == "column"
            col_var = nm
        elseif lk == "table"
            tbl_var = nm
        end
    end

    td_nodes = _xml_find(tbl_node, "tableData")
    isempty(td_nodes) && throw(ArgumentError("JSBSim <table> missing <tableData>"))

    if length(td_nodes) == 1 && !haskey(td_nodes[1].attrs, "breakPoint")
        lines = [strip(l) for l in split(td_nodes[1].text, '\n') if !isempty(strip(l))]
        isempty(lines) && throw(ArgumentError("JSBSim <tableData> is empty"))
        first_toks = split(lines[1])
        if length(first_toks) == 2 && length(ivars) <= 1
            # 1D table: rows of [x val]
            xs = Float64[]
            vs = Float64[]
            s1 = _jsbsim_axis_scale(row_var)
            for l in lines
                toks = split(l)
                length(toks) == 2 || continue
                push!(xs, parse(Float64, toks[1]) * s1)
                push!(vs, parse(Float64, toks[2]))
            end
            length(xs) >= 2 || throw(ArgumentError("JSBSim 1D <tableData> requires at least 2 rows"))
            p = sortperm(xs)
            return LookupTable(xs[p], vs[p]; axis_names=(_jsbsim_axis_name(row_var),))
        else
            # 2D table: first line = column breakpoints, remaining lines = row_val v1 v2 ...
            col_ax = parse.(Float64, first_toks) .* _jsbsim_axis_scale(col_var)
            row_ax = Float64[]
            rows_v = Vector{Float64}[]
            s1 = _jsbsim_axis_scale(row_var)
            for l in lines[2:end]
                toks = split(l)
                length(toks) == length(col_ax) + 1 || continue
                push!(row_ax, parse(Float64, toks[1]) * s1)
                push!(rows_v, parse.(Float64, toks[2:end]))
            end
            (length(row_ax) >= 2 && length(col_ax) >= 2) ||
                throw(ArgumentError("JSBSim 2D <tableData> requires at least 2 rows and 2 columns"))
            mat = Matrix{Float64}(undef, length(row_ax), length(col_ax))
            for i in eachindex(rows_v)
                mat[i, :] .= rows_v[i]
            end
            pr = sortperm(row_ax)
            pc = sortperm(col_ax)
            return LookupTable(
                (row_ax[pr], col_ax[pc]),
                mat[pr, pc];
                axis_names=(_jsbsim_axis_name(row_var), _jsbsim_axis_name(col_var)),
            )
        end
    else
        # 3D table: multiple <tableData breakPoint="...">
        bps = Float64[]
        slices = Matrix{Float64}[]
        row_ax_ref = Float64[]
        col_ax_ref = Float64[]
        s3 = _jsbsim_axis_scale(tbl_var)
        for (slice_idx, td) in enumerate(td_nodes)
            haskey(td.attrs, "breakPoint") || throw(ArgumentError(
                "JSBSim 3D <tableData> slice $slice_idx is missing required 'breakPoint' attribute",
            ))
            bp = parse(Float64, td.attrs["breakPoint"]) * s3
            lines = [strip(l) for l in split(td.text, '\n') if !isempty(strip(l))]
            isempty(lines) && throw(ArgumentError("JSBSim 3D <tableData> slice $slice_idx is empty"))
            col_ax = parse.(Float64, split(lines[1])) .* _jsbsim_axis_scale(col_var)
            row_ax = Float64[]
            rows_v = Vector{Float64}[]
            s1 = _jsbsim_axis_scale(row_var)
            for l in lines[2:end]
                toks = split(l)
                length(toks) == length(col_ax) + 1 || continue
                push!(row_ax, parse(Float64, toks[1]) * s1)
                push!(rows_v, parse.(Float64, toks[2:end]))
            end
            (length(row_ax) >= 2 && length(col_ax) >= 2) ||
                throw(ArgumentError("JSBSim 3D <tableData> slice $slice_idx requires at least 2 rows and 2 columns"))
            mat = Matrix{Float64}(undef, length(row_ax), length(col_ax))
            for i in eachindex(rows_v)
                mat[i, :] .= rows_v[i]
            end
            if slice_idx == 1
                row_ax_ref = row_ax
                col_ax_ref = col_ax
            else
                (length(row_ax) == length(row_ax_ref) && all(isapprox.(row_ax, row_ax_ref; atol=1e-9))) ||
                    throw(ArgumentError("JSBSim 3D <tableData> slice $slice_idx row axis does not match slice 1"))
                (length(col_ax) == length(col_ax_ref) && all(isapprox.(col_ax, col_ax_ref; atol=1e-9))) ||
                    throw(ArgumentError("JSBSim 3D <tableData> slice $slice_idx column axis does not match slice 1"))
            end
            push!(bps, bp)
            push!(slices, mat)
        end
        p3 = sortperm(bps)
        pr = sortperm(row_ax_ref)
        pc = sortperm(col_ax_ref)
        arr = Array{Float64,3}(undef, length(pr), length(pc), length(p3))
        for (k, idx) in enumerate(p3)
            arr[:, :, k] .= slices[idx][pr, pc]
        end
        return LookupTable(
            (row_ax_ref[pr], col_ax_ref[pc], bps[p3]),
            arr;
            axis_names=(_jsbsim_axis_name(row_var), _jsbsim_axis_name(col_var), _jsbsim_axis_name(tbl_var)),
        )
    end
end

function _collect_xml_nodes(node::_XMLNode, tag::AbstractString, out=_XMLNode[])
    lowercase(node.tag) == lowercase(tag) && push!(out, node)
    for c in node.children
        _collect_xml_nodes(c, tag, out)
    end
    return out
end

"""
    JSBSimImportResult{M<:AircraftModel}

Result of importing a JSBSim `<fdm_config>` XML file:
- `aircraft`: constructed `AircraftModel{MassProperties, TableAeroModel, SimpleJetEngine}`
- `name`: aircraft name from `fdm_config`
- `tables`: dictionary of parsed aerodynamic `LookupTable`s keyed by function name
- `warnings`: non-fatal notes emitted during unit conversion or derivative mapping
"""
struct JSBSimImportResult{M<:AircraftModel}
    aircraft::M
    name::String
    tables::Dict{String,LookupTable}
    warnings::Vector{String}
end

const _JSBSIM_RE_P_RATE = r"(^|/|_)p(-|_|rad|$)"i
const _JSBSIM_RE_Q_RATE = r"(^|/|_)q(-|_|rad|$)"i
const _JSBSIM_RE_R_RATE = r"(^|/|_)r(-|_|rad|$)"i

function _has_prop(props::Vector{String}, re::Regex)
    return any(p -> occursin(re, p), props)
end

"""
    parse_jsbsim_xml(xml_str::AbstractString) -> JSBSimImportResult

Parse a JSBSim `<fdm_config>` XML string into an `ASL.AircraftModel` with `TableAeroModel`.
"""
function parse_jsbsim_xml(xml_str::AbstractString)
    root = _parse_xml(xml_str)
    name = get(root.attrs, "name", "JSBSimAircraft")
    warnings = String[]

    # 1. Metrics
    metrics = _xml_find_first(root, "metrics")
    S = 16.2; b = 11.0; c_bar = 1.5; aero_ref = Vec3(0.0, 0.0, 0.0)
    if metrics !== nothing
        wa = _xml_find_first(metrics, "wingarea")
        ws = _xml_find_first(metrics, "wingspan")
        ch = _xml_find_first(metrics, "chord")
        wa !== nothing && (S = parse(Float64, strip(wa.text)) * _jsbsim_unit_factor(get(wa.attrs, "unit", "FT2"), :area; warnings=warnings))
        ws !== nothing && (b = parse(Float64, strip(ws.text)) * _jsbsim_unit_factor(get(ws.attrs, "unit", "FT"), :length; warnings=warnings))
        ch !== nothing && (c_bar = parse(Float64, strip(ch.text)) * _jsbsim_unit_factor(get(ch.attrs, "unit", "FT"), :length; warnings=warnings))
        for loc in _xml_find(metrics, "location")
            if uppercase(get(loc.attrs, "name", "")) == "AERORP"
                aero_ref = _parse_jsbsim_location(loc; warnings=warnings)
            end
        end
    else
        push!(warnings, "Missing <metrics>; using default AeroGeometry")
    end
    geom = AeroGeometry(S=S, b=b, c_bar=c_bar, aero_ref=aero_ref)

    # 2. Mass & Balance
    mb = _xml_find_first(root, "mass_balance")
    mass_kg = 1200.0; ixx = 1200.0; iyy = 1800.0; izz = 2600.0; ixz = 0.0
    cg = Vec3(0.0, 0.0, 0.0)
    if mb !== nothing
        ew = _xml_find_first(mb, "emptywt")
        ew === nothing && (ew = _xml_find_first(mb, "mass"))
        ew !== nothing && (mass_kg = parse(Float64, strip(ew.text)) * _jsbsim_unit_factor(get(ew.attrs, "unit", "LBS"), :mass; warnings=warnings))
        for (tag, ref) in (("ixx", :ixx), ("iyy", :iyy), ("izz", :izz), ("ixz", :ixz))
            nd = _xml_find_first(mb, tag)
            nd === nothing && continue
            val = parse(Float64, strip(nd.text)) * _jsbsim_unit_factor(get(nd.attrs, "unit", "SLUG*FT2"), :inertia; warnings=warnings)
            ref === :ixx && (ixx = val)
            ref === :iyy && (iyy = val)
            ref === :izz && (izz = val)
            ref === :ixz && (ixz = val)
        end
        for loc in _xml_find(mb, "location")
            if uppercase(get(loc.attrs, "name", "")) == "CG"
                cg = _parse_jsbsim_location(loc; warnings=warnings)
            end
        end
    else
        push!(warnings, "Missing <mass_balance>; using default MassProperties")
    end
    mass = MassProperties(mass_kg, ixx, iyy, izz; Ixz=ixz, cg=cg)

    # 3. Propulsion
    T_max = 4500.0
    eng_pos = Vec3(0.0, 0.0, 0.0)
    prop = _xml_find_first(root, "propulsion")
    if prop !== nothing
        mil_nodes = _collect_xml_nodes(prop, "milthrust")
        isempty(mil_nodes) && (mil_nodes = _collect_xml_nodes(prop, "maxthrust"))
        if !isempty(mil_nodes)
            nd = mil_nodes[1]
            T_max = parse(Float64, strip(nd.text)) * _jsbsim_unit_factor(get(nd.attrs, "unit", "LBF"), :force; warnings=warnings)
        end
        for eng_node in _xml_find(prop, "engine")
            eng_locs = _collect_xml_nodes(eng_node, "location")
            if !isempty(eng_locs)
                eng_pos = _parse_jsbsim_location(eng_locs[1]; warnings=warnings)
                break
            end
        end
    end
    engine = SimpleJetEngine(T_max_sl=T_max, position=eng_pos)

    # 4. Aerodynamics
    zero_tbl = LookupTable([-1.0, 1.0], [0.0, 0.0]; axis_names=("alpha",))
    axis_tables = Dict{String,LookupTable}()
    parsed_tables = Dict{String,LookupTable}()
    derivs = Dict{Symbol,Float64}()

    aero_node = _xml_find_first(root, "aerodynamics")
    if aero_node !== nothing
        for ax in _xml_find(aero_node, "axis")
            ax_name = uppercase(get(ax.attrs, "name", ""))
            if ax_name in ("X", "Y", "Z")
                push!(warnings, "Ignoring unsupported body-axis aerodynamic <axis name=\"$ax_name\">; ASL TableAeroModel expects wind/stability axes (LIFT, DRAG, SIDE, ROLL, PITCH, YAW)")
                continue
            end
            for fn in _xml_find(ax, "function")
                fn_name = get(fn.attrs, "name", ax_name)
                tbl_nodes = _collect_xml_nodes(fn, "table")
                if !isempty(tbl_nodes)
                    tbl = _parse_jsbsim_table_node(tbl_nodes[1])
                    parsed_tables[fn_name] = tbl
                    if !haskey(axis_tables, ax_name)
                        # Verify leading table axes are recognized (alpha/beta/mach)
                        axes_ok = all(nm -> occursin(r"^(?:alpha|aoa|a$|beta|aos|b$|mach|m$)"i, strip(nm)), tbl.axis_names)
                        if axes_ok
                            axis_tables[ax_name] = tbl
                        else
                            push!(warnings, "Skipping table '$fn_name' under axis '$ax_name' with unsupported axis names $(tbl.axis_names) for primary TableAeroModel slot")
                        end
                    else
                        push!(warnings, "Multiple <table> entries under axis '$ax_name'; using first table as primary coefficient and storing '$fn_name' in result.tables")
                    end
                    if length(tbl_nodes) > 1
                        push!(warnings, "Function '$fn_name' under axis '$ax_name' contains $(length(tbl_nodes)) <table> nodes; only the first table was imported")
                    end
                else
                    # Extract linear derivative terms strictly from <product> subtrees (never multiply across <sum>/<difference>)
                    prod_nodes = _collect_xml_nodes(fn, "product")
                    for pnd in prod_nodes
                        direct_vals = _xml_find(pnd, "value")
                        direct_props = [lowercase(strip(p.text)) for p in _xml_find(pnd, "property")]
                        isempty(direct_vals) && continue
                        isempty(direct_props) && continue
                        coeff = prod(parse(Float64, strip(v.text)) for v in direct_vals)
                        has_p = _has_prop(direct_props, _JSBSIM_RE_P_RATE)
                        has_q = _has_prop(direct_props, _JSBSIM_RE_Q_RATE)
                        has_r = _has_prop(direct_props, _JSBSIM_RE_R_RATE)
                        has_ele = _has_prop(direct_props, r"(^|/|_)elevator"i)
                        has_ail = _has_prop(direct_props, r"(^|/|_)aileron"i)
                        has_rud = _has_prop(direct_props, r"(^|/|_)rudder"i)
                        has_flp = _has_prop(direct_props, r"(^|/|_)flap"i)
                        has_sb  = _has_prop(direct_props, r"(^|/|_)speedbrake"i)
                        # Assign each <product> term to at most one derivative slot
                        if ax_name == "LIFT"
                            if has_ele; derivs[:CLde] = get(derivs, :CLde, 0.0) + coeff
                            elseif has_flp; derivs[:CLdf] = get(derivs, :CLdf, 0.0) + coeff
                            elseif has_q; derivs[:CLq] = get(derivs, :CLq, 0.0) + coeff
                            end
                        elseif ax_name == "DRAG"
                            if has_sb; derivs[:CDsb] = get(derivs, :CDsb, 0.0) + coeff
                            elseif has_ele; derivs[:CDde] = get(derivs, :CDde, 0.0) + coeff
                            end
                        elseif ax_name == "SIDE"
                            if has_rud; derivs[:CYdr] = get(derivs, :CYdr, 0.0) + coeff
                            elseif has_ail; derivs[:CYda] = get(derivs, :CYda, 0.0) + coeff
                            elseif has_p; derivs[:CYp] = get(derivs, :CYp, 0.0) + coeff
                            elseif has_r; derivs[:CYr] = get(derivs, :CYr, 0.0) + coeff
                            end
                        elseif ax_name == "ROLL"
                            if has_ail; derivs[:Clda] = get(derivs, :Clda, 0.0) + coeff
                            elseif has_rud; derivs[:Cldr] = get(derivs, :Cldr, 0.0) + coeff
                            elseif has_p; derivs[:Clp] = get(derivs, :Clp, 0.0) + coeff
                            elseif has_r; derivs[:Clr] = get(derivs, :Clr, 0.0) + coeff
                            end
                        elseif ax_name == "PITCH"
                            if has_ele; derivs[:Cmde] = get(derivs, :Cmde, 0.0) + coeff
                            elseif has_q; derivs[:Cmq] = get(derivs, :Cmq, 0.0) + coeff
                            end
                        elseif ax_name == "YAW"
                            if has_rud; derivs[:Cndr] = get(derivs, :Cndr, 0.0) + coeff
                            elseif has_ail; derivs[:Cnda] = get(derivs, :Cnda, 0.0) + coeff
                            elseif has_p; derivs[:Cnp] = get(derivs, :Cnp, 0.0) + coeff
                            elseif has_r; derivs[:Cnr] = get(derivs, :Cnr, 0.0) + coeff
                            end
                        end
                    end
                end
            end
        end
    end

    aero = TableAeroModel(
        geom;
        CL_table=get(axis_tables, "LIFT", zero_tbl),
        CD_table=get(axis_tables, "DRAG", zero_tbl),
        CY_table=get(axis_tables, "SIDE", zero_tbl),
        Cl_table=get(axis_tables, "ROLL", zero_tbl),
        Cm_table=get(axis_tables, "PITCH", zero_tbl),
        Cn_table=get(axis_tables, "YAW", zero_tbl),
        CLq=get(derivs, :CLq, 0.0), CYp=get(derivs, :CYp, 0.0), CYr=get(derivs, :CYr, 0.0),
        Clp=get(derivs, :Clp, 0.0), Clr=get(derivs, :Clr, 0.0), Cmq=get(derivs, :Cmq, 0.0),
        Cnp=get(derivs, :Cnp, 0.0), Cnr=get(derivs, :Cnr, 0.0),
        CLde=get(derivs, :CLde, 0.0), CLdf=get(derivs, :CLdf, 0.0),
        CDde=get(derivs, :CDde, 0.0), CDsb=get(derivs, :CDsb, 0.0),
        CYda=get(derivs, :CYda, 0.0), CYdr=get(derivs, :CYdr, 0.0),
        Clda=get(derivs, :Clda, 0.0), Cldr=get(derivs, :Cldr, 0.0),
        Cmde=get(derivs, :Cmde, 0.0), Cnda=get(derivs, :Cnda, 0.0),
        Cndr=get(derivs, :Cndr, 0.0),
    )

    ac = AircraftModel(mass, aero, engine)
    return JSBSimImportResult{typeof(ac)}(ac, name, parsed_tables, warnings)
end

"""
    load_jsbsim_xml(path::AbstractString) -> JSBSimImportResult

Load and parse a JSBSim `<fdm_config>` XML file from `path`.
"""
function load_jsbsim_xml(path::AbstractString)
    return parse_jsbsim_xml(read(path, String))
end
