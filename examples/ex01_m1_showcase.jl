# M1 Showcase: Attitude/Coordinates, Multi-Dimensional Lookup Tables, and WGS-84 Geodesy
# Run: julia --project=. examples/ex01_m1_showcase.jl

using LinearAlgebra
using ASL

println("=== 1. Attitude & Aerodynamic Coordinates ===")
e = EulerAngles(deg2rad(15.0), deg2rad(5.0), deg2rad(90.0))
C_bn = dcm_b_from_n(e)
v_air_b = velocity_from_air_angles(220.0, deg2rad(4.0), deg2rad(-1.5))
ang = air_angles(v_air_b)
println("Body velocity [m/s]: ", round.(v_air_b; digits=3))
println("Recovered air angles: V=$(round(ang.airspeed; digits=2)) m/s, α=$(round(rad2deg(ang.alpha); digits=2))°, β=$(round(rad2deg(ang.beta); digits=2))°")
println("NED velocity [m/s]:  ", round.(body_to_ned(e, v_air_b); digits=3))

println("\n=== 2. Multi-Dimensional Lookup Table ===")
alphas = [-0.1, 0.0, 0.1, 0.2]
elevs  = [-0.2, 0.0, 0.2]
cz_grid = [-(0.2 + 4.5 * a + 0.6 * de) for a in alphas, de in elevs]
tbl_cz = LookupTable((alphas, elevs), cz_grid; axis_names=("Alpha", "Elevator"), axis_units=("rad", "rad"), value_name="Cz")
println("Cz(α=0.05 rad, δe=0.10 rad) = ", round(tbl_cz(0.05, 0.10); digits=4))

println("\n=== 3. WGS-84 Geodesy ===")
beijing  = GeodeticPosition(deg2rad(39.9042), deg2rad(116.4074), 50.0)
shanghai = GeodeticPosition(deg2rad(31.2304), deg2rad(121.4737), 10.0)
dist_km = great_circle_distance(beijing, shanghai) / 1000.0
brg_deg = rad2deg(initial_bearing(beijing, shanghai))
ned_rel = lla_to_ned(shanghai, beijing)
println("Beijing -> Shanghai: distance = $(round(dist_km; digits=2)) km, initial bearing = $(round(brg_deg; digits=2))°")
println("Relative NED from Beijing [km]: ", round.(ned_rel ./ 1000.0; digits=2))
println("Local WGS-84 gravity at Beijing: $(round(gravity_wgs84(beijing.lat, beijing.alt); digits=5)) m/s²")
