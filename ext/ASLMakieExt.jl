module ASLMakieExt

using ASL
using Makie
using LinearAlgebra
using StaticArrays

function ASL.plot_trajectory_3d(sol; title::AbstractString="3D Flight Trajectory (NED -> ENU)")
    ts = sol.t
    isempty(sol.u) && throw(ArgumentError("Trajectory sol.u must be non-empty"))
    length(sol.u) == length(ts) || throw(DimensionMismatch("sol.t and sol.u must have equal length"))
    all(u -> length(u) >= 3, sol.u) || throw(DimensionMismatch("Each state vector in sol.u must have length >= 3"))
    N = [u[1] for u in sol.u]
    E = [u[2] for u in sol.u]
    alt = [-u[3] for u in sol.u]

    fig = Figure(size=(820, 560))
    ax = Axis3(fig[1, 1];
        xlabel="East [m]", ylabel="North [m]", zlabel="Altitude [m]",
        title=title)
    lines!(ax, E, N, alt; linewidth=2.5, color=ts, colormap=:viridis)
    scatter!(ax, [E[1]], [N[1]], [alt[1]]; color=:green, markersize=12, label="Start")
    scatter!(ax, [E[end]], [N[end]], [alt[end]]; color=:red, markersize=12, label="End")
    axislegend(ax; position=:rt)
    return fig
end

function ASL.plot_flight_dashboard(sol; title::AbstractString="6-DOF Flight Telemetry Dashboard")
    ts = sol.t
    n = length(ts)
    n >= 1 || throw(ArgumentError("Trajectory must contain at least 1 sample"))
    length(sol.u) == n || throw(DimensionMismatch("sol.t and sol.u must have equal length"))
    all(u -> length(u) >= 13, sol.u) || throw(DimensionMismatch("Each state vector in sol.u must have length >= 13"))
    Va = Vector{Float64}(undef, n)
    alt = Vector{Float64}(undef, n)
    phi_deg = Vector{Float64}(undef, n)
    theta_deg = Vector{Float64}(undef, n)
    psi_deg = Vector{Float64}(undef, n)
    p_deg = Vector{Float64}(undef, n)
    q_deg = Vector{Float64}(undef, n)
    r_deg = Vector{Float64}(undef, n)
    alpha_deg = Vector{Float64}(undef, n)
    beta_deg = Vector{Float64}(undef, n)

    for (i, u) in enumerate(sol.u)
        s = unpack_state(SVector{13}(ntuple(k -> @inbounds(u[k]), Val(13))))
        ang = air_angles(s.vel_b)
        e = state_euler(s)
        Va[i] = ang.airspeed
        alt[i] = -s.pos_n[3]
        alpha_deg[i] = rad2deg(ang.alpha)
        beta_deg[i] = rad2deg(ang.beta)
        phi_deg[i] = rad2deg(e.phi)
        theta_deg[i] = rad2deg(e.theta)
        psi_deg[i] = rad2deg(e.psi)
        p_deg[i] = rad2deg(s.omega_b[1])
        q_deg[i] = rad2deg(s.omega_b[2])
        r_deg[i] = rad2deg(s.omega_b[3])
    end

    fig = Figure(size=(1000, 680))
    Label(fig[0, 1:2], title; fontsize=18, font=:bold)

    ax1 = Axis(fig[1, 1]; xlabel="Time [s]", ylabel="Airspeed [m/s]", title="Airspeed & Altitude")
    lines!(ax1, ts, Va; color=:royalblue, linewidth=2, label="Va [m/s]")
    ax1b = Axis(fig[1, 1]; ylabel="Altitude [m]", yaxisposition=:right)
    hidespines!(ax1b); hidexdecorations!(ax1b)
    lines!(ax1b, ts, alt; color=:darkorange, linewidth=2, linestyle=:dash, label="Alt [m]")

    ax2 = Axis(fig[1, 2]; xlabel="Time [s]", ylabel="Angle [deg]", title="Euler Attitude")
    lines!(ax2, ts, phi_deg; label="φ (roll)", linewidth=2)
    lines!(ax2, ts, theta_deg; label="θ (pitch)", linewidth=2)
    lines!(ax2, ts, psi_deg; label="ψ (yaw)", linewidth=2)
    axislegend(ax2; position=:rt)

    ax3 = Axis(fig[2, 1]; xlabel="Time [s]", ylabel="Rate [deg/s]", title="Body Angular Rates")
    lines!(ax3, ts, p_deg; label="p", linewidth=2)
    lines!(ax3, ts, q_deg; label="q", linewidth=2)
    lines!(ax3, ts, r_deg; label="r", linewidth=2)
    axislegend(ax3; position=:rt)

    ax4 = Axis(fig[2, 2]; xlabel="Time [s]", ylabel="Angle [deg]", title="Airflow Angles (α, β)")
    lines!(ax4, ts, alpha_deg; label="α", linewidth=2)
    lines!(ax4, ts, beta_deg; label="β", linewidth=2)
    axislegend(ax4; position=:rt)

    return fig
end

function ASL.plot_cep_scatter(
    dx::AbstractVector{<:Real},
    dy::AbstractVector{<:Real};
    cep::Union{Nothing,CEPResult}=nothing,
    target::Tuple{Real,Real}=(0.0, 0.0),
    title::AbstractString="Monte Carlo Dispersion & CEP",
)
    c = cep === nothing ? cep_statistics(dx, dy; target=target) : cep
    fig = Figure(size=(660, 620))
    ax = Axis(fig[1, 1]; xlabel="Δx [m]", ylabel="Δy [m]", title=title, aspect=DataAspect())
    ex = Float64.(dx) .- Float64(target[1])
    ey = Float64.(dy) .- Float64(target[2])
    scatter!(ax, ex, ey; markersize=6, color=(:steelblue, 0.65), label="Samples (n=$(c.n_samples))")

    θ = range(0, 2π; length=200)
    lines!(ax, c.cep50 .* cos.(θ), c.cep50 .* sin.(θ);
        color=:crimson, linewidth=2.2, label="CEP50 = $(round(c.cep50; digits=2)) m")
    lines!(ax, c.r95 .* cos.(θ), c.r95 .* sin.(θ);
        color=:darkorange, linewidth=2.0, linestyle=:dash, label="R95 = $(round(c.r95; digits=2)) m")
    axislegend(ax; position=:rt)
    return fig
end

function ASL.plot_envelope_modes(grid::EnvelopeGrid; title::AbstractString="Flight Envelope Trim α & Modal Damping")
    nV, nh = size(grid.points)
    Z_alpha = fill(NaN, nV, nh)
    Z_zeta_sp = fill(NaN, nV, nh)
    Z_max_re = fill(NaN, nV, nh)

    for i in 1:nV, j in 1:nh
        if grid.converged[i, j]
            pt = grid.points[i, j]
            Z_alpha[i, j] = rad2deg(pt.trim.alpha)
            if pt.modes !== nothing
                if pt.modes.short_period !== nothing
                    Z_zeta_sp[i, j] = pt.modes.short_period.zeta
                end
                if !isempty(pt.modes.all_modes)
                    Z_max_re[i, j] = maximum(m -> real(m.eigenvalue), pt.modes.all_modes)
                end
            end
        end
    end

    fig = Figure(size=(1240, 480))
    Label(fig[0, 1:6], title; fontsize=17, font=:bold)

    ax1 = Axis(fig[1, 1]; xlabel="True Airspeed [m/s]", ylabel="Altitude [m]", title="Trim α [deg]")
    hm1 = heatmap!(ax1, grid.airspeeds, grid.altitudes, Z_alpha; colormap=:plasma)
    Colorbar(fig[1, 2], hm1; label="α [deg]")

    ax2 = Axis(fig[1, 3]; xlabel="True Airspeed [m/s]", ylabel="Altitude [m]", title="Short-Period Damping ζ")
    hm2 = heatmap!(ax2, grid.airspeeds, grid.altitudes, Z_zeta_sp; colormap=:viridis)
    Colorbar(fig[1, 4], hm2; label="ζ_sp [-]")

    ax3 = Axis(fig[1, 5]; xlabel="True Airspeed [m/s]", ylabel="Altitude [m]", title="Max Modal Re(λ) [1/s]")
    hm3 = heatmap!(ax3, grid.airspeeds, grid.altitudes, Z_max_re; colormap=:RdBu)
    Colorbar(fig[1, 6], hm3; label="max Re(λ) [1/s]")

    return fig
end

# ------------------------------------------------------------------------------
# Interactive Observable-Driven 3D Replay & Mission Visualization (Backend-Agnostic)
# ------------------------------------------------------------------------------

@inline _ned_to_enu_pt(p) = Point3f(Float32(p[2]), Float32(p[1]), Float32(-p[3]))

function _craft_wireframe_enu(s::RigidBodyState, scale::Real)
    C_nb = dcm_n_from_b(state_euler(s))
    to_enu(v_b) = begin
        p_n = s.pos_n + C_nb * (scale * ASL.Vec3(v_b[1], v_b[2], v_b[3]))
        Point3f(Float32(p_n[2]), Float32(p_n[1]), Float32(-p_n[3]))
    end
    nose = to_enu((1.2, 0.0, 0.0))
    tail = to_enu((-1.0, 0.0, 0.0))
    lw   = to_enu((-0.1, -0.9, 0.0))
    rw   = to_enu((-0.1,  0.9, 0.0))
    lht  = to_enu((-0.9, -0.4, 0.0))
    rht  = to_enu((-0.9,  0.4, 0.0))
    vfin = to_enu((-0.95, 0.0, -0.35))
    nanp = Point3f(NaN32, NaN32, NaN32)
    return Point3f[
        nose, tail, nanp,
        lw, rw, nanp,
        lht, rht, nanp,
        tail, vfin,
    ]
end

function ASL.plot_interactive_replay(
    sol;
    obstacles::AbstractVector{<:SphericalObstacle}=SphericalObstacle{Float64}[],
    frame_obs::Observable{Int}=Observable(1),
    craft_scale::Union{Nothing,Real}=nothing,
    trail_length::Int=100,
    title::AbstractString="Interactive 3D Flight Replay",
)
    ts = sol.t
    n = length(ts)
    n >= 2 || throw(ArgumentError("Trajectory must contain at least 2 samples"))
    length(sol.u) == n || throw(DimensionMismatch("sol.t and sol.u must have equal length"))
    all(u -> length(u) >= 13, sol.u) || throw(DimensionMismatch("Each state vector in sol.u must have length >= 13"))
    trail_length >= 1 || throw(ArgumentError("trail_length must be >= 1, got $trail_length"))
    frame_obs[] = clamp(frame_obs[], 1, n)

    states = [unpack_state(SVector{13}(ntuple(k -> @inbounds(u[k]), Val(13)))) for u in sol.u]
    pts_enu = [_ned_to_enu_pt(s.pos_n) for s in states]
    alt = [-s.pos_n[3] for s in states]
    Va = [air_angles(s.vel_b).airspeed for s in states]
    euls = [state_euler(s) for s in states]
    phi_deg = [rad2deg(e.phi) for e in euls]
    theta_deg = [rad2deg(e.theta) for e in euls]
    psi_deg = [rad2deg(e.psi) for e in euls]

    span = max(
        maximum(p -> p[1], pts_enu) - minimum(p -> p[1], pts_enu),
        maximum(p -> p[2], pts_enu) - minimum(p -> p[2], pts_enu),
        maximum(p -> p[3], pts_enu) - minimum(p -> p[3], pts_enu),
        20.0f0,
    )
    sc = craft_scale === nothing ? 0.06 * Float64(span) : Float64(craft_scale)

    fig = Figure(size=(1120, 740))
    Label(fig[0, 1:2], title; fontsize=18, font=:bold)

    ax3 = Axis3(fig[1, 1];
        xlabel="East [m]", ylabel="North [m]", zlabel="Altitude [m]",
        title="3D Trajectory & Body Attitude")
    lines!(ax3, pts_enu; color=(:gray65, 0.45), linewidth=1.5, label="Full Path")

    for (idx, obs) in enumerate(obstacles)
        c_enu = _ned_to_enu_pt(obs.center)
        mesh!(ax3, Sphere(c_enu, Float32(obs.radius));
            color=(:crimson, 0.30), transparency=true,
            label=(idx == 1 ? "Obstacles" : nothing))
    end

    trail_pts = @lift begin
        k = clamp($frame_obs, 1, n)
        k0 = max(1, k - trail_length + 1)
        pts_enu[k0:k]
    end
    craft_pts = @lift _craft_wireframe_enu(states[clamp($frame_obs, 1, n)], sc)
    bx_pts = @lift begin
        s = states[clamp($frame_obs, 1, n)]
        C = dcm_n_from_b(state_euler(s))
        p0 = _ned_to_enu_pt(s.pos_n)
        p1 = _ned_to_enu_pt(s.pos_n + C * ASL.Vec3(0.8 * sc, 0.0, 0.0))
        Point3f[p0, p1]
    end

    lines!(ax3, trail_pts; color=:royalblue, linewidth=3.0, label="Active Trail")
    lines!(ax3, craft_pts; color=:black, linewidth=2.6, label="Aircraft")
    lines!(ax3, bx_pts; color=:red, linewidth=2.2, label="Body X")
    axislegend(ax3; position=:rt)

    # Right panel: live HUD readout + time-cursor telemetry
    hud_grid = fig[1, 2] = GridLayout()
    hud_str = @lift begin
        k = clamp($frame_obs, 1, n)
        "t = $(round(ts[k]; digits=2)) s\n" *
        "Alt = $(round(alt[k]; digits=1)) m | Va = $(round(Va[k]; digits=1)) m/s\n" *
        "φ = $(round(phi_deg[k]; digits=1))° | θ = $(round(theta_deg[k]; digits=1))° | ψ = $(round(psi_deg[k]; digits=1))°"
    end
    Label(hud_grid[1, 1], hud_str; fontsize=13, halign=:left, tellwidth=false)

    t_cur = @lift ts[clamp($frame_obs, 1, n)]
    ax_alt = Axis(hud_grid[2, 1]; xlabel="Time [s]", ylabel="Alt [m]", title="Altitude")
    lines!(ax_alt, ts, alt; color=:darkorange, linewidth=2)
    vlines!(ax_alt, t_cur; color=:crimson, linewidth=1.8, linestyle=:dash)

    ax_eul = Axis(hud_grid[3, 1]; xlabel="Time [s]", ylabel="Deg", title="Euler Angles")
    lines!(ax_eul, ts, phi_deg; label="φ", linewidth=1.8)
    lines!(ax_eul, ts, theta_deg; label="θ", linewidth=1.8)
    lines!(ax_eul, ts, psi_deg; label="ψ", linewidth=1.8)
    vlines!(ax_eul, t_cur; color=:crimson, linewidth=1.8, linestyle=:dash)
    axislegend(ax_eul; position=:rt)

    # Bottom interactive controls
    ctrl_grid = fig[2, 1:2] = GridLayout()
    sl = Slider(ctrl_grid[1, 1]; range=1:n, startvalue=frame_obs[])
    btn_play = Button(ctrl_grid[1, 2]; label="Play / Pause")
    btn_reset = Button(ctrl_grid[1, 3]; label="Reset")
    colsize!(ctrl_grid, 1, Relative(0.76))

    on(sl.value) do v
        if frame_obs[] != v
            frame_obs[] = v
        end
    end
    on(frame_obs) do v
        if sl.value[] != v
            set_close_to!(sl, v)
        end
    end

    playing = Ref(false)
    play_gen = Ref(0)
    on(btn_play.clicks) do _
        if playing[]
            playing[] = false
            play_gen[] += 1
        else
            if frame_obs[] >= n
                frame_obs[] = 1
            end
            play_gen[] += 1
            my_gen = play_gen[]
            playing[] = true
            @async begin
                try
                    while playing[] && play_gen[] == my_gen && frame_obs[] < n
                        frame_obs[] = frame_obs[] + 1
                        sleep(0.03)
                    end
                finally
                    if play_gen[] == my_gen
                        playing[] = false
                    end
                end
            end
        end
    end
    on(btn_reset.clicks) do _
        playing[] = false
        play_gen[] += 1
        frame_obs[] = 1
    end

    return fig
end

function ASL.plot_obstacle_mission_3d(
    path_or_rrt;
    obstacles::AbstractVector{<:SphericalObstacle}=SphericalObstacle{Float64}[],
    nmpc_traj::Union{Nothing,AbstractVector}=nothing,
    n_samples::Int=160,
    title::AbstractString="3D Dubins / RRT* Obstacle-Avoidance Mission",
)
    fig = Figure(size=(860, 600))
    ax = Axis3(fig[1, 1];
        xlabel="East [m]", ylabel="North [m]", zlabel="Altitude [m]",
        title=title)

    if path_or_rrt isa DubinsAirplanePath
        ds = range(0.0, path_or_rrt.total_length_3d; length=n_samples)
        pts = [_ned_to_enu_pt(sample_dubins_airplane(path_or_rrt, s).pos_n) for s in ds]
        lines!(ax, pts; color=:royalblue, linewidth=2.6, label="Dubins Airplane")
        scatter!(ax, [pts[1]]; color=:green, markersize=12, label="Start")
        scatter!(ax, [pts[end]]; color=:darkorange, markersize=12, label="Goal")
    elseif path_or_rrt isa RRTStarResult
        pts = [_ned_to_enu_pt(w) for w in path_or_rrt.waypoints]
        lines!(ax, pts; color=:royalblue, linewidth=2.6, label="RRT* Path")
        scatter!(ax, pts; color=:navy, markersize=7)
        scatter!(ax, [pts[1]]; color=:green, markersize=12, label="Start")
        scatter!(ax, [pts[end]]; color=:darkorange, markersize=12, label="Goal")
    else
        pts = [_ned_to_enu_pt(p) for p in path_or_rrt]
        lines!(ax, pts; color=:royalblue, linewidth=2.6, label="Planned Path")
    end

    if nmpc_traj !== nothing
        tpts = [_ned_to_enu_pt(p) for p in nmpc_traj]
        lines!(ax, tpts; color=:seagreen, linewidth=2.2, linestyle=:dash, label="NMPC Tracked")
    end

    for (idx, obs) in enumerate(obstacles)
        c_enu = _ned_to_enu_pt(obs.center)
        mesh!(ax, Sphere(c_enu, Float32(obs.radius));
            color=(:crimson, 0.35), transparency=true,
            label=(idx == 1 ? "Obstacles" : nothing))
    end

    axislegend(ax; position=:rt)
    return fig
end

function ASL.record_flight_replay(
    sol,
    out_path::AbstractString;
    obstacles::AbstractVector{<:SphericalObstacle}=SphericalObstacle{Float64}[],
    framerate::Int=20,
    stride::Int=1,
    title::AbstractString="3D Flight Replay",
)
    stride >= 1 || throw(ArgumentError("stride must be >= 1, got $stride"))
    frame_obs = Observable(1)
    fig = ASL.plot_interactive_replay(sol; obstacles=obstacles, frame_obs=frame_obs, title=title)
    frames = 1:stride:length(sol.t)
    Makie.record(fig, out_path, frames; framerate=framerate) do k
        frame_obs[] = k
    end
    return out_path
end

end # module ASLMakieExt
