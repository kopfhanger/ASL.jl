module ASL

using LinearAlgebra
using Random
using Statistics
using StaticArrays
using Rotations
using Interpolations
using ControlSystemsBase
using OrdinaryDiffEqTsit5
using ForwardDiff
using Sockets

include("core/constants.jl")
include("core/types.jl")
include("core/coordinates.jl")
include("core/geodesy.jl")
include("data/tables.jl")
include("control/linear_systems.jl")
include("control/pid.jl")
include("models/atmosphere.jl")
include("models/mass.jl")
include("models/actuator.jl")
include("models/propulsion.jl")
include("models/aerodynamics.jl")
include("models/table_aerodynamics.jl")
include("models/kinematics.jl")
include("models/landing_gear.jl")
include("models/aircraft.jl")
include("data/jsbsim_import.jl")
include("data/flight_log.jl")
include("models/ballistics_multirotor.jl")
include("models/sensors.jl")
include("navigation/ekf_ins.jl")
include("analysis/trim.jl")
include("analysis/linearization.jl")
include("analysis/envelope.jl")
include("analysis/golden.jl")
include("analysis/sysid.jl")
include("simulation/simulator.jl")
include("simulation/multi_entity.jl")
include("control/modern_control.jl")
include("control/guidance_planning.jl")
include("control/control_allocation.jl")
include("models/wind_turbulence.jl")
include("analysis/monte_carlo.jl")
include("analysis/trajectory.jl")
include("control/nmpc.jl")
include("control/dubins_rrt.jl")
include("deployment/system_graph.jl")
include("deployment/codegen_fmi.jl")
include("deployment/mavlink_udp.jl")
include("models/benchmarks.jl")
include("models/environment_physics.jl")
include("control/adaptive_control.jl")
include("navigation/ukf_smoother_vision.jl")

# Core constants
export G0, R_AIR, GAMMA_AIR
export WGS84_A, WGS84_F, WGS84_B, WGS84_E2, WGS84_OMEGA, WGS84_GM

# Core types
export Vec3, Mat3
export EulerAngles, GeodeticPosition, AirData

# Coordinate & attitude transformations
export dcm_b_from_n, dcm_n_from_b, euler_from_dcm_b_from_n
export quat_n_from_b, quat_b_from_n, euler_from_quat_n_from_b
export euler_rates, quat_derivative
export dcm_s_from_b, dcm_b_from_s, dcm_w_from_b, dcm_b_from_w
export air_angles, velocity_from_air_angles
export body_to_ned, ned_to_body, wind_to_body, body_to_wind

# WGS-84 Geodesy
export radii_of_curvature, lla_to_ecef, ecef_to_lla
export dcm_n_from_e, dcm_e_from_n, lla_to_ned, ned_to_lla
export great_circle_distance, initial_bearing, destination_point
export gravity_wgs84

# Lookup tables
export LookupTable, parse_table, load_table, Flat, Line, Throw

# Classical control & frequency analysis
export tf, ss, feedback, series, parallel, c2d, dcgain, poles, tzeros, step, lsim, bode, margin
export first_order_lag, second_order_system, lead_lag, washout_filter
export step_metrics, frequency_margins, bode_data
export pid_tf, PIDController, PIDState, step_pid

# Flight physics models (M3 & M4)
export AtmosphereState, isa_atmosphere, air_data
export MassProperties, VariableMassModel, mass_properties
export FirstOrderActuator, SecondOrderActuator, actuator_derivative
export AbstractPropulsionModel, SimpleJetEngine, TableJetEngine, RocketMotor, propulsion_wrench
export AbstractAeroModel, ControlDeflections, AeroGeometry, LinearAeroModel, aero_wrench
export RigidBodyState, pack_state, unpack_state, state_euler
export rigid_body_rhs, spherical_earth_rhs
export AircraftModel, aircraft_rhs, aircraft_rhs!
export GearStrut, LandingGearSet, tricycle_gear, GearControls
export strut_wrench, landing_gear_wrench, gear_min_clearance

# Hybrid & multi-entity simulation (M5)
export HybridSimParams, simulate_aircraft
export relative_geometry, proportional_navigation_accel
export SimEntity, entity_state, simulate_world

# Automatic differentiation, trim, linearization & envelope analysis (M6)
export TrimCondition, TrimResult, trim_aircraft
export LINEAR_STATE_NAMES, LINEAR_INPUT_NAMES
export LON_STATE_INDICES, LON_INPUT_INDICES, LAT_STATE_INDICES, LAT_INPUT_INDICES
export state_to_euler12, euler12_to_state, aircraft_rhs_euler12
export LinearizedModel, linearize_aircraft
export FlightMode, ModalAnalysis, analyze_modes
export EnvelopePoint, EnvelopeGrid, linearize_envelope
export build_gain_schedule, schedule_trim_tables, evaluate_gain_schedule

# Modern control, advanced guidance, UQ & trajectory optimization (M7)
export lqr_gain, LQGController, lqg_controller, lqg_observer_rhs, step_lqg
export NDIController, ndi_rate_control
export SlidingModeController, sliding_mode_control
export hat_so3, vee_so3, GeometricAttitudeController, geometric_attitude_control
export augmented_pn_accel, zero_effort_miss_guidance
export CEPResult, cep_statistics, MonteCarloResult, run_monte_carlo
export SobolResult, sobol_sensitivity
export SphericalObstacle, TrajectoryOptProblem, TrajectoryOptResult, solve_trajectory_opt

# Declarative system graph, C99 codegen, FMI 2.0 FMU export & HIL (M8)
export AbstractSystemBlock, AirframeBlock, ActuatorBlock, SensorLagBlock, GainLawBlock
export SignalConnection, SystemGraph, CompiledSystem, compile_system, simulate_system, system_state_slice
export export_c_model, export_c_ekf, compile_shared_lib, export_fmu, HILBenchmarkResult, run_hil_benchmark

# Open-source benchmark aircraft & visualization extension stubs (M9 / MT3)
export f16_benchmark_model, cessna172_benchmark_model, f16_nonlinear_table_model
export plot_trajectory_3d, plot_flight_dashboard, plot_cep_scatter, plot_envelope_modes
export plot_interactive_replay, plot_obstacle_mission_3d, record_flight_replay

# Track 1 & Track 4: Nonlinear tabulated aero, ballistics/TVC/multirotor & Golden Test pipeline
export TableAeroModel
export ProjectileModel, projectile_wrench, projectile_rhs, tvc_wrench
export MultirotorModel, quadrotor_x, multirotor_wrench
export GoldenTolerance, GoldenColumnReport, GoldenReport
export save_golden_csv, compare_golden_arrays, compare_golden_csv

# Track 2 & Track 3: Sensors, Strapdown INS/ES-EKF & System Identification
export IMUModel, IMUState, IMUMeasurement, sample_imu
export BaroAltimeter, sample_baro, MagnetometerModel, sample_magnetometer
export GNSSReceiver, GNSSMeasurement, sample_gnss, AirDataSensor, sample_air_data
export INSState, ins_propagate, ErrorStateEKF
export ekf_predict!, ekf_update_gnss!, ekf_update_baro!, ekf_update_magnetometer!, ins_to_rigid_body
export AeroSysIDResult, estimate_aero_derivatives
export OutputErrorIDResult, estimate_model_parameters
export FrequencyResponseIDResult, estimate_frequency_response

# Track 5: 3D Dubins Planning, L1 Path-Following & Multi-UAV Formation Control
export DubinsPath, plan_dubins_path, sample_dubins_path
export l1_guidance_accel, FormationSlot, formation_guidance_accel, artificial_potential_avoidance

# Short-Term 1: Atmospheric Turbulence, Wind Shear, Microburst & Control Allocation
export DrydenTurbulence, DrydenState, step_dryden
export WindShearModel, wind_shear_ned, MicroburstModel, microburst_wind_ned
export ControlAllocationResult, allocate_weighted_pinv, allocate_bounded_ls

# Short-Term 3: JSBSim XML & Flight-Test CSV Log Importers
export JSBSimImportResult, parse_jsbsim_xml, load_jsbsim_xml
export FlightLog, parse_flight_log, load_flight_log, flight_log_to_imu_gnss, flight_log_to_sysid

# Medium-Term 1: Online Constrained NMPC & 3D Dubins Airplane + RRT* Obstacle Avoidance
export NMPCController, NMPCResult, step_nmpc!
export DubinsAirplanePath, plan_dubins_airplane, sample_dubins_airplane
export RRTStarResult, plan_dubins_rrt_star

# Medium-Term 2: MAVLink v2 & FlightGear FGNetFDM UDP Bridge
export AbstractMAVLinkMessage, MAVLinkPacket
export MAVLinkHeartbeat, MAVLinkAttitude, MAVLinkLocalPositionNED
export MAVLinkGlobalPositionInt, MAVLinkVfrHud, MAVLinkHilActuatorControls
export MAVLinkHilSensor, MAVLinkHilGPS, MAVLinkHilStateQuaternion
export mavlink_crc16, mavlink_crc_extra, encode_mavlink, decode_mavlink, decode_mavlink_message
export mavlink_attitude, mavlink_local_position_ned, mavlink_global_position_int, mavlink_vfr_hud
export mavlink_hil_sensor, mavlink_hil_gps, mavlink_hil_state_quaternion
export MAVLinkUDPBridge, open_mavlink_udp, close_mavlink_udp!, send_mavlink!, recv_mavlink!, step_sitl_bridge!
export FGNetFDM, pack_fg_net_fdm, encode_fg_net_fdm, decode_fg_net_fdm, send_fg_net_fdm!

# Long-Term Batch A: High-Fidelity Environment & Flight Physics
export GeomagneticFieldResult, igrf_magnetic_field
export WGS84_J2, WGS84_J3, gravity_j2_j3_ecef, gravity_j2_j3_ned
export AeroElasticMode, ASEModel, ase_state_space, FlutterResult, flutter_eigenvalue_sweep
export FuelSloshModel, FuelSloshState, fuel_slosh_rhs
export RunwaySurfaceModel, runway_elevation_profile, tire_mu_slip
export ArrestorHookModel, arrestor_force, CatapultModel, catapult_force

# Long-Term Batch B: Adaptive Control (L1 / MRAC), UKF, RTS Smoother & Vision/TERCOM/Tight-GNSS
export L1AdaptiveController, step_l1_adaptive!, MRACController, step_mrac!
export UnscentedKalmanFilter, ukf_predict!, ukf_update!, rts_smooth
export OpticalFlowMeasurement, ekf_update_optical_flow!, ekf_update_tercom!
export TightGNSSObservation, ekf_update_tight_gnss!

# Optional Extension Entrypoints (ASLSparseExt, ASLKernelAbstractionsExt, ASLModelingToolkitExt)

"""
    sparse_jacobian(f, x::AbstractVector; prep=nothing) -> SparseMatrixCSC
    sparse_jacobian(f!, y::AbstractVector, x::AbstractVector; prep=nothing) -> SparseMatrixCSC

Compute the colored sparse Jacobian of `f(x)` or in-place `f!(y, x)` using automatic sparsity
detection and matrix coloring. Pass `prep = prepare_sparse_jacobian(...)` to reuse tracing and
coloring across calls. Implemented by the `ASLSparseExt` package extension (requires
`DifferentiationInterface`, `SparseConnectivityTracer`, and `SparseMatrixColorings`).
"""
function sparse_jacobian end

"""
    sparse_jacobian_pattern(f, x::AbstractVector) -> SparseMatrixCSC{Bool,Int}
    sparse_jacobian_pattern(f!, y::AbstractVector, x::AbstractVector) -> SparseMatrixCSC{Bool,Int}

Detect the Jacobian sparsity pattern of `f(x)` or in-place `f!(y, x)`.
Implemented by the `ASLSparseExt` package extension.
"""
function sparse_jacobian_pattern end

"""
    prepare_sparse_jacobian(f, x::AbstractVector)
    prepare_sparse_jacobian(f!, y::AbstractVector, x::AbstractVector)

Precompute and cache sparsity detection and coloring preparation for repeated calls to
[`sparse_jacobian`](@ref) (`prep=...`). Implemented by the `ASLSparseExt` package extension.
"""
function prepare_sparse_jacobian end

"""
    run_monte_carlo_ka(model::AircraftModel, s0::RigidBodyState,
                       tspan::Tuple{Real,Real}, perturbations::AbstractVector;
                       backend=CPU(), ctrl=ControlDeflections(), throttle=0.5,
                       dt=0.02, T=Float64)

Run batched GPU/CPU 6-DOF RK4 Monte Carlo rollouts via `KernelAbstractions.jl`.
Implemented by the `ASLKernelAbstractionsExt` package extension.
"""
function run_monte_carlo_ka end

"""
    build_mtk_aircraft_system(lin::LinearizedModel; name=:aircraft_lin)
    build_mtk_aircraft_system(model::AircraftModel; name=:aircraft_lin,
                              condition=TrimCondition(airspeed=100.0, altitude=0.0))

Build and compile (`mtkcompile`) a symbolic linearized `ModelingToolkit.System` from a
`LinearizedModel` or by trimming and linearizing `model` at `condition`.
Implemented by the `ASLModelingToolkitExt` package extension (requires `ModelingToolkit` v10+).
"""
function build_mtk_aircraft_system end
export GearSide, GEAR_CENTER, GEAR_LEFT, GEAR_RIGHT
export sparse_jacobian, sparse_jacobian_pattern, prepare_sparse_jacobian, run_monte_carlo_ka, build_mtk_aircraft_system

end # module ASL
