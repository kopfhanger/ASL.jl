using Test
using LinearAlgebra
using StaticArrays
using Rotations
using ASL

"""Verify that calling `f(args...)` is type-stable and performs zero heap allocations."""
function assert_zero_alloc(f, args...)
    f(args...) # warmup
    @inferred f(args...)
    allocs = @allocated f(args...)
    @test allocs == 0
    return nothing
end

@testset "ASL.jl" begin
    @testset "M0 Foundation" begin
        @test isapprox(G0, 9.80665; atol=1e-12)
        @test isapprox(WGS84_A, 6_378_137.0; atol=1e-12)
        @test isapprox(WGS84_B, 6_356_752.314245179; atol=1e-9)
        @test isapprox(WGS84_E2, 0.0066943799901413165; atol=1e-15)

        e = EulerAngles(0, 0.1, 0.2f0)
        @test e isa EulerAngles{Float64}
        @test e.phi == 0.0 && e.theta == 0.1

        g = GeodeticPosition(0.5, 2.0, 1000)
        @test g isa GeodeticPosition{Float64}

        a = AirData(200, 0.05, 0.0, 0.6, 24000)
        @test a isa AirData{Float64}

        assert_zero_alloc((x, y, z) -> EulerAngles(x, y, z), 0.1, 0.2, 0.3)
        assert_zero_alloc((la, lo, h) -> GeodeticPosition(la, lo, h), 0.5, 2.0, 1000.0)
        assert_zero_alloc((x, y, z) -> Vec3(x, y, z), 1.0, 2.0, 3.0)
    end

    include("test_coordinates.jl")
    include("test_geodesy.jl")
    include("test_tables.jl")
    include("test_control.jl")
    include("test_models.jl")
    include("test_landing_gear.jl")
    include("test_simulation.jl")
    include("test_analysis.jl")
    include("test_modern_control_uq.jl")
    include("test_deployment.jl")
    include("test_benchmarks_viz.jl")
    include("test_extensions_golden.jl")
    include("test_nav_sysid.jl")
    include("test_guidance_planning.jl")
    include("test_wind_allocation.jl")
    include("test_codegen_ext.jl")
    include("test_importers_bench.jl")
    include("test_nmpc_rrt.jl")
    include("test_mavlink_udp.jl")
    include("test_env_gnc_extensions.jl")
    include("test_fmi_me_and_benchmarks.jl")
    include("test_extensions_advanced.jl")
    include("test_batch3_regressions.jl")
    include("test_batch4_coverage.jl")
end
