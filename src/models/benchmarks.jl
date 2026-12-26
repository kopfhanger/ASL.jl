# Open-Source Benchmark Aircraft Models (M9)
# Completely decoupled from any proprietary data; derived from public aerospace textbooks
# (Stevens & Lewis, "Aircraft Control and Simulation"; NASA TP-1538; Roskam).

"""
    f16_benchmark_model() -> AircraftModel

Open-source subsonic F-16A Fighting Falcon benchmark `AircraftModel` based on public
NASA TP-1538 / Stevens & Lewis mass, geometry, and linearized aerodynamic/propulsion data:
- Mass: `9295.44 kg`, `Ixx = 12874.8`, `Iyy = 75673.6`, `Izz = 85552.1`, `Ixz = 1331.4 kg·m²`
- Wing: `S = 27.87 m²`, `b = 9.144 m`, `c_bar = 3.45 m`
- Propulsion: `SimpleJetEngine(T_max_sl = 106_000 N)`
"""
function f16_benchmark_model()
    mass = MassProperties(
        9295.44,
        12_874.8,
        75_673.6,
        85_552.1;
        Ixz=1331.4,
    )
    geom = AeroGeometry(S=27.87, b=9.144, c_bar=3.45)
    aero = LinearAeroModel(
        geom;
        CL0=0.09, CLa=3.65, CLq=3.2, CLde=0.42, CLdf=0.35,
        CD0=0.021, k_ind=0.14, CDsb=0.06,
        CYb=-0.35, CYp=-0.05, CYr=0.22, CYda=0.0, CYdr=0.14,
        Clb=-0.085, Clp=-0.41, Clr=0.065, Clda=0.145, Cldr=0.021,
        Cm0=0.015, Cma=-0.16, Cmq=-3.5, Cmde=-0.62,
        Cnb=0.14, Cnp=-0.022, Cnr=-0.26, Cnda=-0.018, Cndr=-0.082,
    )
    eng = SimpleJetEngine(T_max_sl=106_000.0, n_rho=0.75, k_mach=0.12, tsfc=2.2e-5)
    return AircraftModel(mass, aero, eng)
end

"""
    cessna172_benchmark_model(; with_gear=false) -> AircraftModel

Open-source general-aviation Cessna 172 Skyhawk benchmark `AircraftModel` based on
public Roskam / Nelson textbook parameters:
- Mass: `1043.3 kg`, `Ixx = 1285.3`, `Iyy = 1824.9`, `Izz = 2666.9 kg·m²`
- Wing: `S = 16.17 m²`, `b = 10.91 m`, `c_bar = 1.49 m`
"""
function cessna172_benchmark_model(; with_gear::Bool=false)
    mass = MassProperties(1043.3, 1285.3, 1824.9, 2666.9; Ixz=0.0)
    geom = AeroGeometry(S=16.17, b=10.91, c_bar=1.49)
    aero = LinearAeroModel(
        geom;
        CL0=0.31, CLa=5.14, CLq=3.9, CLde=0.43, CLdf=0.45,
        CD0=0.031, k_ind=0.054, CDsb=0.0,
        CYb=-0.31, CYp=-0.037, CYr=0.21, CYda=0.0, CYdr=0.187,
        Clb=-0.089, Clp=-0.47, Clr=0.096, Clda=0.178, Cldr=0.0147,
        Cm0=0.04, Cma=-0.89, Cmq=-12.4, Cmde=-1.28,
        Cnb=0.065, Cnp=-0.03, Cnr=-0.099, Cnda=-0.053, Cndr=-0.0657,
    )
    eng = SimpleJetEngine(T_max_sl=2600.0, n_rho=0.8, k_mach=-0.25, tsfc=1.8e-5)
    gear = with_gear ? tricycle_gear() : nothing
    return AircraftModel(mass, aero, eng, gear)
end

"""
    f16_nonlinear_table_model() -> AircraftModel

Nonlinear tabulated F-16A benchmark `AircraftModel` built on `TableAeroModel` with
1D/2D `LookupTable`s across angle of attack ``\\alpha \\in [-10^\\circ, 45^\\circ]`` and
sideslip ``\\beta \\in [-20^\\circ, 20^\\circ]`` (demonstrating stall roll-off and
nonlinear drag polar, 100% `ForwardDiff`-compatible).
"""
function f16_nonlinear_table_model()
    mass = MassProperties(9295.44, 12_874.8, 75_673.6, 85_552.1; Ixz=1331.4)
    geom = AeroGeometry(S=27.87, b=9.144, c_bar=3.45)

    alphas = deg2rad.([-10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 35.0, 45.0])
    betas  = deg2rad.([-20.0, -10.0, 0.0, 10.0, 20.0])

    # Nonlinear lift curve with post-stall roll-off above 25 deg
    CL_vals = [-0.55, -0.23, 0.09, 0.41, 0.73, 1.02, 1.24, 1.32, 1.15, 0.92]
    # Nonlinear drag polar
    CD_vals = [0.063, 0.028, 0.021, 0.044, 0.095, 0.168, 0.260, 0.370, 0.620, 0.890]
    # Nonlinear pitching moment with gentle nose-down pitch break
    Cm_vals = [0.043, 0.029, 0.015, 0.001, -0.013, -0.028, -0.048, -0.075, -0.140, -0.210]

    CY_vals = [-0.35 * b for b in betas]
    Cl_mat = [-0.085 * b * (1.0 + 0.4 * abs(sin(a))) for a in alphas, b in betas]
    Cn_mat = [ 0.140 * b * cos(a) for a in alphas, b in betas]

    CL_tbl = LookupTable(alphas, CL_vals; axis_names=("alpha",), axis_units=("rad",), value_name="CL")
    CD_tbl = LookupTable(alphas, CD_vals; axis_names=("alpha",), axis_units=("rad",), value_name="CD")
    Cm_tbl = LookupTable(alphas, Cm_vals; axis_names=("alpha",), axis_units=("rad",), value_name="Cm")
    CY_tbl = LookupTable(betas, CY_vals; axis_names=("beta",), axis_units=("rad",), value_name="CY")
    Cl_tbl = LookupTable((alphas, betas), Cl_mat; axis_names=("alpha", "beta"), axis_units=("rad", "rad"), value_name="Cl")
    Cn_tbl = LookupTable((alphas, betas), Cn_mat; axis_names=("alpha", "beta"), axis_units=("rad", "rad"), value_name="Cn")

    aero = TableAeroModel(
        geom;
        CL_table=CL_tbl, CD_table=CD_tbl, CY_table=CY_tbl,
        Cl_table=Cl_tbl, Cm_table=Cm_tbl, Cn_table=Cn_tbl,
        CLq=3.2, CYp=-0.05, CYr=0.22, Clp=-0.41, Clr=0.065, Cmq=-3.5, Cnp=-0.022, Cnr=-0.26,
        CLde=0.42, CLdf=0.35, CDde=0.02, CDsb=0.06,
        CYdr=0.14, Clda=0.145, Cldr=0.021, Cmde=-0.62, Cnda=-0.018, Cndr=-0.082,
    )
    eng = SimpleJetEngine(T_max_sl=106_000.0, n_rho=0.75, k_mach=0.12, tsfc=2.2e-5)
    return AircraftModel(mass, aero, eng)
end

# Stub functions implemented by Package Extension `ext/ASLMakieExt.jl`

"""
    plot_trajectory_3d(sol; kwargs...)

Plot a 3D flight trajectory from an ODE solution `sol` (with fields `.t`/`.u`) in ENU coordinates.
Implemented by `ASLMakieExt` (requires `Makie`).
"""
function plot_trajectory_3d end

"""
    plot_flight_dashboard(sol; kwargs...)

Render a multi-panel 6-DOF flight telemetry dashboard (airspeed, altitude, attitude, rates).
Implemented by `ASLMakieExt` (requires `Makie`).
"""
function plot_flight_dashboard end

"""
    plot_cep_scatter(dx, dy; cep=nothing, target=(0.0, 0.0), title="...")

Plot 2D impact/terminal-position Monte Carlo scatter `(dx, dy)` with Circular Error Probable
(CEP) contours. Implemented by `ASLMakieExt` (requires `Makie`).
"""
function plot_cep_scatter end

"""
    plot_envelope_modes(grid::EnvelopeGrid; kwargs...)

Plot 3 flight-envelope heatmaps over `grid::EnvelopeGrid` (modal damping/frequency characteristics).
Implemented by `ASLMakieExt` (requires `Makie`).
"""
function plot_envelope_modes end

"""
    plot_interactive_replay(sol; kwargs...)

Launch an interactive 3D flight-replay viewer with timeline scrubbing and play/pause controls.
Implemented by `ASLMakieExt` (requires `Makie`).
"""
function plot_interactive_replay end

"""
    plot_obstacle_mission_3d(path_or_rrt; obstacles=SphericalObstacle{Float64}[],
                             nmpc_traj=nothing, n_samples=160, title="...")

Visualize a 3D mission trajectory (`DubinsAirplanePath` or `RRTStarResult`) together with
`SphericalObstacle` obstacles and an optional NMPC rollout.
Implemented by `ASLMakieExt` (requires `Makie`).
"""
function plot_obstacle_mission_3d end

"""
    record_flight_replay(sol, path::AbstractString; kwargs...)

Render and encode a 3D flight-replay animation to a video file at `path`.
Implemented by `ASLMakieExt` (requires `Makie`).
"""
function record_flight_replay end
