# 3D Dubins Airplane (Helical Climb/Descent) & RRT* Obstacle-Avoidance Replanner

"""
    DubinsAirplanePath

3D Dubins Airplane path in NED respecting both minimum turn radius `turn_radius`
and maximum flight-path climb/descent angle `max_climb_angle` (`γ_max` [rad]):
- `base_2d`: underlying horizontal `DubinsPath`
- `loiter_turns`: number of full `2π * R_min` helical loiter turns added when `|Δh| / L_2d > tan(γ_max)`
- `gamma`: flight-path angle [rad] (`> 0` climb, `< 0` descent)
- `total_length_3d`: total 3D arc length [m]
"""
struct DubinsAirplanePath
    base_2d::DubinsPath
    loiter_turns::Int
    gamma::Float64
    total_length_2d::Float64
    total_length_3d::Float64
end

"""
    plan_dubins_airplane(p0, psi0, p1, psi1, turn_radius, max_climb_angle) -> DubinsAirplanePath

Plan a 3D Dubins Airplane path from `p0 = [N0, E0, D0]` (`psi0`) to `p1 = [N1, E1, D1]` (`psi1`),
inserting helical loiter turns if the altitude change exceeds `max_climb_angle`.
"""
function plan_dubins_airplane(
    p0::AbstractVector,
    psi0::Real,
    p1::AbstractVector,
    psi1::Real,
    turn_radius::Real,
    max_climb_angle::Real,
)
    0 < max_climb_angle < π / 2 || throw(ArgumentError("max_climb_angle must be in (0, π/2)"))
    base = plan_dubins_path(p0, psi0, p1, psi1, turn_radius)
    dh = -(Float64(p1[3]) - Float64(p0[3])) # positive for climb (-D)
    tan_g = tan(Float64(max_climb_angle))
    L_req = abs(dh) / tan_g

    loiter_turns = 0
    L_2d = base.total_length
    if L_req > L_2d + 1e-9
        circ = 2π * Float64(turn_radius)
        loiter_turns = ceil(Int, (L_req - L_2d) / circ)
        L_2d += loiter_turns * circ
    end

    gamma = if L_2d > 1e-9
        atan(dh, L_2d)
    elseif abs(dh) <= 1e-9
        0.0
    else
        dh > 0 ? Float64(max_climb_angle) : -Float64(max_climb_angle)
    end
    L_3d = hypot(L_2d, dh)
    return DubinsAirplanePath(base, loiter_turns, gamma, L_2d, L_3d)
end

"""
    sample_dubins_airplane(path::DubinsAirplanePath, s_3d::Real)
        -> NamedTuple{(:pos_n, :heading, :gamma)}

Sample NED position, heading, and flight-path angle at 3D arc length `s_3d ∈ [0, total_length_3d]`.
"""
function sample_dubins_airplane(path::DubinsAirplanePath, s_3d::Real)
    u = path.total_length_3d > 1e-12 ? clamp(Float64(s_3d) / path.total_length_3d, 0.0, 1.0) : 0.0
    s_2d = u * path.total_length_2d
    circ = 2π * path.base_2d.turn_radius
    loiter_len = path.loiter_turns * circ

    if path.loiter_turns > 0 && s_2d <= loiter_len
        # Helical loiter circle tangent to start pose (left circle)
        R = path.base_2d.turn_radius
        ψ0 = path.base_2d.psi0
        θ = mod(s_2d, circ) / R
        cx = path.base_2d.x0 - R * sin(ψ0)
        cy = path.base_2d.y0 + R * cos(ψ0)
        x = cx + R * sin(ψ0 + θ)
        y = cy - R * cos(ψ0 + θ)
        ψ = _wrap_pi(ψ0 + θ)
    else
        pt = sample_dubins_path(path.base_2d, s_2d - loiter_len)
        x, y, ψ = pt.pos_n[1], pt.pos_n[2], pt.heading
    end
    z = path.base_2d.z0 + u * (path.base_2d.z1 - path.base_2d.z0)
    return (pos_n=Vec3(x, y, z), heading=ψ, gamma=path.gamma)
end

function _dubins_airplane_collision_free(
    path::DubinsAirplanePath,
    obstacles::AbstractVector{<:SphericalObstacle};
    ds::Real=10.0,
)
    isempty(obstacles) && return true
    n_check = max(ceil(Int, path.total_length_3d / Float64(ds)) + 1, 5)
    for i in 0:(n_check - 1)
        s = (i / (n_check - 1)) * path.total_length_3d
        p = sample_dubins_airplane(path, s).pos_n
        for obs in obstacles
            r_eff = Float64(obs.radius) + Float64(obs.margin)
            if norm(p - Vec3{Float64}(obs.center)) <= r_eff
                return false
            end
        end
    end
    return true
end

struct _RRTNode
    pos::Vec3{Float64}
    psi::Float64
    parent::Int
    cost::Float64
    path_from_parent::Union{Nothing,DubinsAirplanePath}
end

"""
    RRTStarResult

Result of 3D Dubins-RRT* obstacle-avoidance planning:
- `solved`: `true` if a collision-free path reached the goal
- `waypoints`: sequence of NED positions along the path
- `headings`: sequence of heading angles [rad] at each waypoint
- `segments`: sequence of `DubinsAirplanePath` segments connecting consecutive waypoints
- `total_length`: total 3D path length [m]
- `n_nodes`: total tree nodes explored
"""
struct RRTStarResult
    solved::Bool
    waypoints::Vector{Vec3{Float64}}
    headings::Vector{Float64}
    segments::Vector{DubinsAirplanePath}
    total_length::Float64
    n_nodes::Int
end

"""
    plan_dubins_rrt_star(p_start, psi_start, p_goal, psi_goal, obstacles;
                         bounds=((-500.0, 1500.0), (-500.0, 1500.0), (-600.0, -20.0)),
                         turn_radius=50.0, max_climb_angle=deg2rad(20.0),
                         max_iters=400, step_len=150.0, rewire_radius=250.0,
                         goal_bias=0.2, check_ds=10.0, rng=Random.default_rng()) -> RRTStarResult

Plan a collision-free 3D Dubins Airplane path around spherical obstacles using RRT*.
"""
function plan_dubins_rrt_star(
    p_start::AbstractVector,
    psi_start::Real,
    p_goal::AbstractVector,
    psi_goal::Real,
    obstacles::AbstractVector{<:SphericalObstacle};
    bounds::NTuple{3,Tuple{Real,Real}}=((-500.0, 1500.0), (-500.0, 1500.0), (-600.0, -20.0)),
    turn_radius::Real=50.0,
    max_climb_angle::Real=deg2rad(20.0),
    max_iters::Int=400,
    step_len::Real=150.0,
    rewire_radius::Real=250.0,
    goal_bias::Real=0.2,
    check_ds::Real=10.0,
    rng::AbstractRNG=Random.default_rng(),
)
    max_iters >= 1 || throw(ArgumentError("max_iters must be >= 1, got $max_iters"))
    step_len > 0 || throw(ArgumentError("step_len must be positive, got $step_len"))
    rewire_radius > 0 || throw(ArgumentError("rewire_radius must be positive, got $rewire_radius"))
    0.0 <= goal_bias <= 1.0 || throw(ArgumentError("goal_bias must be in [0, 1], got $goal_bias"))
    check_ds > 0 || throw(ArgumentError("check_ds must be positive, got $check_ds"))
    all(b -> b[1] < b[2], bounds) || throw(ArgumentError("each bound (lo, hi) must satisfy lo < hi, got $bounds"))
    p0 = Vec3{Float64}(p_start[1], p_start[2], p_start[3])
    pg = Vec3{Float64}(p_goal[1], p_goal[2], p_goal[3])
    ψ0 = Float64(psi_start)
    ψg = Float64(psi_goal)
    R = Float64(turn_radius)
    γ_max = Float64(max_climb_angle)

    # Fast direct check first
    direct = plan_dubins_airplane(p0, ψ0, pg, ψg, R, γ_max)
    if _dubins_airplane_collision_free(direct, obstacles; ds=check_ds)
        return RRTStarResult(true, [p0, pg], [ψ0, ψg], [direct], direct.total_length_3d, 2)
    end

    nodes = _RRTNode[_RRTNode(p0, ψ0, 0, 0.0, nothing)]
    children = Vector{Int}[Int[]]
    goal_indices = Int[]
    best_goal_idx = 0
    best_goal_cost = Inf

    for _ in 1:max_iters
        if rand(rng) < goal_bias
            p_rand = pg
            ψ_rand = ψg
        else
            n_r = bounds[1][1] + rand(rng) * (bounds[1][2] - bounds[1][1])
            e_r = bounds[2][1] + rand(rng) * (bounds[2][2] - bounds[2][1])
            d_r = bounds[3][1] + rand(rng) * (bounds[3][2] - bounds[3][1])
            p_rand = Vec3(n_r, e_r, d_r)
            ψ_rand = (2 * rand(rng) - 1) * π
        end

        # Find nearest node
        nearest_idx = 1
        nearest_d = Inf
        for (i, nd) in enumerate(nodes)
            d = norm(nd.pos - p_rand) + 0.25 * R * abs(_wrap_pi(nd.psi - ψ_rand))
            if d < nearest_d
                nearest_d = d
                nearest_idx = i
            end
        end

        nd_near = nodes[nearest_idx]
        dir_vec = p_rand - nd_near.pos
        dist_p = norm(dir_vec)
        dist_p < 1e-3 && continue

        if dist_p > step_len
            p_new = nd_near.pos + (Float64(step_len) / dist_p) * dir_vec
            ψ_new = atan(dir_vec[2], dir_vec[1])
        else
            p_new = p_rand
            ψ_new = ψ_rand
        end

        # Skip if endpoint is inside an obstacle
        in_obs = any(obs -> norm(p_new - Vec3{Float64}(obs.center)) <= Float64(obs.radius) + Float64(obs.margin), obstacles)
        in_obs && continue

        # Choose best collision-free parent among nearest node and all neighbors within rewire_radius
        best_parent = 0
        best_path = nothing
        best_cost = Inf

        nearest_path = plan_dubins_airplane(nd_near.pos, nd_near.psi, p_new, ψ_new, R, γ_max)
        if _dubins_airplane_collision_free(nearest_path, obstacles; ds=check_ds)
            best_parent = nearest_idx
            best_path = nearest_path
            best_cost = nd_near.cost + nearest_path.total_length_3d
        end

        near_indices = Int[]
        for (i, nd) in enumerate(nodes)
            if norm(nd.pos - p_new) <= rewire_radius
                push!(near_indices, i)
                i == nearest_idx && continue
                cand_path = plan_dubins_airplane(nd.pos, nd.psi, p_new, ψ_new, R, γ_max)
                cand_cost = nd.cost + cand_path.total_length_3d
                if cand_cost < best_cost && _dubins_airplane_collision_free(cand_path, obstacles; ds=check_ds)
                    best_parent = i
                    best_path = cand_path
                    best_cost = cand_cost
                end
            end
        end

        # Skip only if no collision-free parent exists at all
        best_parent == 0 && continue

        push!(nodes, _RRTNode(p_new, ψ_new, best_parent, best_cost, best_path))
        push!(children, Int[])
        new_idx = length(nodes)
        push!(children[best_parent], new_idx)

        # Rewire neighbors through new node and propagate cost delta to all descendants
        for i in near_indices
            i == best_parent && continue
            nd = nodes[i]
            # Never rewire a node to its own descendant
            rw_path = plan_dubins_airplane(p_new, ψ_new, nd.pos, nd.psi, R, γ_max)
            rw_cost = best_cost + rw_path.total_length_3d
            if rw_cost + 1e-6 < nd.cost && _dubins_airplane_collision_free(rw_path, obstacles; ds=check_ds)
                # Guard against creating a cycle
                cur_anc = new_idx
                creates_cycle = false
                while cur_anc != 0
                    if cur_anc == i
                        creates_cycle = true
                        break
                    end
                    cur_anc = nodes[cur_anc].parent
                end
                creates_cycle && continue

                old_parent = nd.parent
                delta_cost = rw_cost - nd.cost
                if old_parent != 0
                    filter!(!=(i), children[old_parent])
                end
                push!(children[new_idx], i)
                nodes[i] = _RRTNode(nd.pos, nd.psi, new_idx, rw_cost, rw_path)

                # Propagate delta_cost to descendants via DFS stack
                stack = copy(children[i])
                while !isempty(stack)
                    c_idx = pop!(stack)
                    c_nd = nodes[c_idx]
                    nodes[c_idx] = _RRTNode(c_nd.pos, c_nd.psi, c_nd.parent, c_nd.cost + delta_cost, c_nd.path_from_parent)
                    append!(stack, children[c_idx])
                end

                if !isempty(goal_indices)
                    best_goal_idx = goal_indices[1]
                    best_goal_cost = nodes[best_goal_idx].cost
                    for gi in goal_indices
                        if nodes[gi].cost < best_goal_cost
                            best_goal_cost = nodes[gi].cost
                            best_goal_idx = gi
                        end
                    end
                end
            end
        end

        # Try connecting directly to goal (require heading match if reusing p_new as goal)
        dist_to_goal = norm(p_new - pg)
        if dist_to_goal < 1e-6 && abs(_wrap_pi(ψ_new - ψg)) < 1e-3
            push!(goal_indices, new_idx)
            if best_cost < best_goal_cost
                best_goal_idx = new_idx
                best_goal_cost = best_cost
            end
        elseif dist_to_goal <= rewire_radius
            g_path = plan_dubins_airplane(p_new, ψ_new, pg, ψg, R, γ_max)
            g_cost = best_cost + g_path.total_length_3d
            if g_cost < best_goal_cost && _dubins_airplane_collision_free(g_path, obstacles; ds=check_ds)
                push!(nodes, _RRTNode(pg, ψg, new_idx, g_cost, g_path))
                push!(children, Int[])
                g_idx = length(nodes)
                push!(children[new_idx], g_idx)
                push!(goal_indices, g_idx)
                best_goal_idx = g_idx
                best_goal_cost = g_cost
            end
        end
    end

    if best_goal_idx == 0
        return RRTStarResult(false, Vec3{Float64}[], Float64[], DubinsAirplanePath[], Inf, length(nodes))
    end

    # Backtrack path
    waypoints = Vec3{Float64}[]
    headings = Float64[]
    segments = DubinsAirplanePath[]
    cur = best_goal_idx
    while cur != 0
        nd = nodes[cur]
        push!(waypoints, nd.pos)
        push!(headings, nd.psi)
        nd.path_from_parent !== nothing && push!(segments, nd.path_from_parent)
        cur = nd.parent
    end
    reverse!(waypoints)
    reverse!(headings)
    reverse!(segments)
    total_len = isempty(segments) ? 0.0 : sum(s.total_length_3d for s in segments)
    return RRTStarResult(true, waypoints, headings, segments, total_len, length(nodes))
end
