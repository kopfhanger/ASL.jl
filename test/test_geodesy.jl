@testset "WGS-84 Geodesy" begin
    # Equator and poles
    p_eq = GeodeticPosition(0.0, 0.0, 0.0)
    r_eq = lla_to_ecef(p_eq)
    @test isapprox(r_eq, Vec3(WGS84_A, 0.0, 0.0); atol=1e-9)

    p_np = GeodeticPosition(π / 2, 0.0, 100.0)
    r_np = lla_to_ecef(p_np)
    @test isapprox(r_np, Vec3(0.0, 0.0, WGS84_B + 100.0); atol=1e-9)
    p_np_back = ecef_to_lla(r_np)
    @test isapprox(p_np_back.lat, π / 2; atol=1e-12)
    @test isapprox(p_np_back.alt, 100.0; atol=1e-9)

    # General mid-latitude round-trip (Beijing approx: 39.9°N, 116.4°E, 10 km)
    p_bj = GeodeticPosition(deg2rad(39.9), deg2rad(116.4), 10_000.0)
    r_bj = lla_to_ecef(p_bj)
    p_bj_back = ecef_to_lla(r_bj)
    @test isapprox(p_bj_back.lat, p_bj.lat; atol=1e-13)
    @test isapprox(p_bj_back.lon, p_bj.lon; atol=1e-13)
    @test isapprox(p_bj_back.alt, p_bj.alt; atol=1e-9)

    # Curvature radii sanity
    rc_eq = radii_of_curvature(0.0)
    @test isapprox(rc_eq.R_N, WGS84_A; atol=1e-9)
    @test rc_eq.R_M < rc_eq.R_N
    rc_np = radii_of_curvature(π / 2)
    @test isapprox(rc_np.R_M, rc_np.R_N; atol=1e-6)

    # LLA <-> NED round-trip
    offset_ned = Vec3(1500.0, -2300.0, -450.0) # 1.5 km North, 2.3 km West, 450 m Up
    p_moved = ned_to_lla(offset_ned, p_bj)
    ned_back = lla_to_ned(p_moved, p_bj)
    @test isapprox(ned_back, offset_ned; atol=1e-8)

    # Great circle distance, bearing, destination_point consistency
    p_sh = GeodeticPosition(deg2rad(31.23), deg2rad(121.47), 0.0)
    d_bj_sh = great_circle_distance(p_bj, p_sh)
    @test 1_050_000.0 < d_bj_sh < 1_090_000.0 # ~1068 km
    brg = initial_bearing(p_bj, p_sh)
    @test deg2rad(145.0) < brg < deg2rad(165.0) # SSE

    p_dest = destination_point(GeodeticPosition(p_bj.lat, p_bj.lon, 0.0), brg, d_bj_sh)
    @test isapprox(p_dest.lat, p_sh.lat; atol=1e-10)
    @test isapprox(p_dest.lon, p_sh.lon; atol=1e-10)

    # Gravity sanity
    g_eq = gravity_wgs84(0.0, 0.0)
    g_pole = gravity_wgs84(π / 2, 0.0)
    g_hi = gravity_wgs84(deg2rad(45.0), 10_000.0)
    @test isapprox(g_eq, 9.7803253359; atol=1e-9)
    @test g_pole > g_eq
    @test g_hi < gravity_wgs84(deg2rad(45.0), 0.0)

    # Zero allocation checks
    assert_zero_alloc(radii_of_curvature, p_bj.lat)
    assert_zero_alloc(lla_to_ecef, p_bj)
    assert_zero_alloc(ecef_to_lla, r_bj)
    assert_zero_alloc(dcm_n_from_e, p_bj.lat, p_bj.lon)
    assert_zero_alloc(lla_to_ned, p_moved, p_bj)
    assert_zero_alloc(ned_to_lla, offset_ned, p_bj)
    assert_zero_alloc(great_circle_distance, p_bj, p_sh)
    assert_zero_alloc(initial_bearing, p_bj, p_sh)
    assert_zero_alloc(destination_point, p_bj, brg, 10_000.0)
    assert_zero_alloc(gravity_wgs84, p_bj.lat, p_bj.alt)
end
