@testset "Multi-Dimensional Lookup Tables" begin
    # 1D programmatic table
    tbl1 = LookupTable([0.0, 1.0, 2.0], [10.0, 20.0, 40.0]; axis_names=("Mach",), axis_units=("-",))
    @test ndims(tbl1) == 1
    @test isapprox(tbl1(0.5), 15.0; atol=1e-14)
    @test isapprox(tbl1(1.5), 30.0; atol=1e-14)
    # Default Flat() clamping outside range
    @test isapprox(tbl1(-1.0), 10.0; atol=1e-14)
    @test isapprox(tbl1(5.0), 40.0; atol=1e-14)

    # Linear extrapolation option
    tbl1_lin = LookupTable([0.0, 1.0, 2.0], [10.0, 20.0, 40.0]; extrapolation=Line())
    @test isapprox(tbl1_lin(3.0), 60.0; atol=1e-14)

    # 2D parse_table from string IO
    raw_2d = """
    # Comment line
    Alpha(rad)\tElevator(rad)\tCoeff(-)
    0.0\t-1.0\t1.0
    0.0\t1.0\t3.0
    2.0\t-1.0\t5.0
    2.0\t1.0\t7.0
    """
    tbl2 = parse_table(IOBuffer(raw_2d))
    @test ndims(tbl2) == 2
    @test tbl2.axis_names == ("Alpha", "Elevator")
    @test tbl2.axis_units == ("rad", "rad")
    @test tbl2.value_name == "Coeff"
    @test tbl2.value_unit == "-"
    @test isapprox(tbl2(0.0, -1.0), 1.0; atol=1e-14)
    @test isapprox(tbl2(1.0, 0.0), 4.0; atol=1e-14)
    @test isapprox(tbl2(2.0, 1.0), 7.0; atol=1e-14)

    # 3D programmatic table: f(x, y, z) = x + 2y + 3z
    xs, ys, zs = [0.0, 1.0], [0.0, 2.0], [0.0, 4.0]
    vals3 = [x + 2y + 3z for x in xs, y in ys, z in zs]
    tbl3 = LookupTable((xs, ys, zs), vals3)
    @test ndims(tbl3) == 3
    @test isapprox(tbl3(0.5, 1.0, 2.0), 0.5 + 2.0 + 6.0; atol=1e-14)

    # Zero allocation checks on evaluation
    assert_zero_alloc(tbl1, 0.75)
    assert_zero_alloc(tbl2, 0.5, 0.25)
    assert_zero_alloc(tbl3, 0.25, 1.5, 3.0)

    # Synthetic disk I/O round-trip check using load_table
    mktempdir() do tmp
        tbl_path = joinpath(tmp, "synth_2d.txt")
        write(tbl_path, """
        # Synthetic 2D aerodynamic table
        Alpha(rad)\tElevator(rad)\tCx(-)
        -0.1\t-0.2\t0.015
        -0.1\t0.2\t0.025
        0.1\t-0.2\t0.035
        0.1\t0.2\t0.045
        """)
        t_syn = load_table(tbl_path)
        @test ndims(t_syn) == 2
        @test t_syn.axis_names == ("Alpha", "Elevator")
        @test t_syn.axis_units == ("rad", "rad")
        @test isapprox(t_syn(0.0, 0.0), 0.030; atol=1e-12)
        assert_zero_alloc(t_syn, 0.05, 0.1)
    end
end
