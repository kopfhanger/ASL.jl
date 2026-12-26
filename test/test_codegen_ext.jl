using Test
using Libdl
using LinearAlgebra
using StaticArrays
using ASL

@testset "Short-Term 2: TableAeroModel & ErrorStateEKF C99 Codegen" begin
    @testset "TableAeroModel C99 & FMI 2.0 Parity (F-16 + 1D/2D/3D Tables)" begin
        f16 = f16_nonlinear_table_model()
        mktempdir() do tmp
        has_archiver = Sys.which("zip") !== nothing ||
                       (Sys.iswindows() && (Sys.which("pwsh") !== nothing || Sys.which("powershell") !== nothing)) ||
                       Sys.which("7z") !== nothing || Sys.which("7za") !== nothing
        fmu_res = if has_archiver
            export_fmu(f16, joinpath(tmp, "f16_table.fmu"); model_name="f16_table", keep_staging=true)
        else
            @test_skip false
            c_res = export_c_model(f16, joinpath(tmp, "sources"); model_name="f16_table")
            comp = any(c -> Sys.which(c) !== nothing, ("gcc", "clang", "cc"))
            so_p = comp ? compile_shared_lib(c_res.source_path, joinpath(tmp, "f16_table." * Libdl.dlext)) : nothing
            (fmu_path=joinpath(tmp, "f16_table.fmu"), staging_dir=tmp, has_binary=so_p !== nothing, so_path=so_p)
        end
        try
        @test isfile(joinpath(fmu_res.staging_dir, "sources", "f16_table.c"))
        @test isfile(joinpath(fmu_res.staging_dir, "sources", "f16_table.h"))

        if fmu_res.has_binary
            handle = Libdl.dlopen(fmu_res.so_path)
            try
                rhs_ptr = Libdl.dlsym(handle, :asl_aircraft_rhs)
                x_test = collect(Float64, pack_state(RigidBodyState(
                    pos_n=ASL.Vec3(0.0, 0.0, -3000.0),
                    vel_b=ASL.Vec3(180.0, 4.0, 12.0),
                    euler=EulerAngles(0.1, 0.06, 0.4),
                    omega_b=ASL.Vec3(0.05, -0.03, 0.02),
                )))
                u_test = Float64[0.02, -0.05, 0.01, 0.65]
                dx_c = zeros(13)
                ccall(rhs_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Ptr{Cdouble}),
                      x_test, u_test, 0.0, dx_c)
                dx_jl = collect(aircraft_rhs(
                    SVector{13}(x_test), f16,
                    ControlDeflections(aileron=u_test[1], elevator=u_test[2], rudder=u_test[3]),
                    u_test[4], 0.0,
                ))
                @test isapprox(dx_c, dx_jl; rtol=1e-11, atol=1e-11)
            finally
                Libdl.dlclose(handle)
            end

            hil = run_hil_benchmark(
                fmu_res.so_path,
                collect(Float64, pack_state(RigidBodyState(
                    pos_n=ASL.Vec3(0.0, 0.0, -3000.0),
                    vel_b=ASL.Vec3(180.0, 0.0, 8.0),
                    euler=EulerAngles(0.0, 0.04, 0.0),
                    omega_b=ASL.Vec3(0.0, 0.0, 0.0),
                ))),
                [0.0, -0.02, 0.0, 0.5];
                dt=0.005, steps=200,
            )
            @test hil.steps == 200
            @test isfinite(hil.mean_step_us) && hil.mean_step_us > 0.0
            @test all(isfinite, hil.final_state)
        end
        finally
            has_archiver && fmu_res.staging_dir !== nothing && rm(fmu_res.staging_dir; recursive=true, force=true)
        end

        # Mixed 1D, 2D (alpha, beta), 2D (alpha, Mach), and 3D (alpha, beta, Mach) with Line() extrap
        ax_a = [-0.2, 0.0, 0.2, 0.4]
        ax_b = [-0.1, 0.0, 0.1]
        ax_m = [0.2, 0.6, 1.0]
        tbl_1d = LookupTable(ax_a, [0.02, 0.03, 0.08, 0.16]; extrapolation=Line(), axis_names=("alpha",))
        tbl_throw = LookupTable(ax_a, [0.02, 0.03, 0.08, 0.16]; extrapolation=Throw(), axis_names=("alpha",))
        @test_throws ArgumentError ASL._emit_c_lookup_table("BAD_THROW", tbl_throw)
        tbl_1d_beta = LookupTable(ax_b, [-0.15, 0.0, 0.15]; extrapolation=Line(), axis_names=("beta",))
        tbl_2d_bm = LookupTable((ax_b, ax_m), [-0.5 * b + 0.05 * m for b in ax_b, m in ax_m];
                                axis_names=("beta", "mach"))
        tbl_2d_am = LookupTable((ax_a, ax_m), [0.2 + 4.5 * a + 0.1 * m for a in ax_a, m in ax_m];
                                extrapolation=Line(), axis_names=("alpha", "mach"))
        tbl_3d_mab = LookupTable((ax_m, ax_a, ax_b),
                                 [0.05 * a - 0.3 * b + 0.02 * m for m in ax_m, a in ax_a, b in ax_b];
                                 axis_names=("mach", "alpha", "beta"))

        geom = AeroGeometry(S=16.2, b=11.0, c_bar=1.5)
        aero_mix = TableAeroModel(
            geom;
            CL_table=tbl_2d_am, CD_table=tbl_1d, CY_table=tbl_1d_beta,
            Cl_table=tbl_2d_bm, Cm_table=tbl_2d_am, Cn_table=tbl_3d_mab,
            CLq=3.5, Cmq=-10.0, Clda=0.2, Cmde=-1.0, Cndr=-0.06,
        )
        ac_mix = AircraftModel(MassProperties(1200.0, 1285.0, 1825.0, 2667.0), aero_mix, SimpleJetEngine(T_max_sl=4500.0))
        c_res = export_c_model(ac_mix, joinpath(tmp, "mix_c"); model_name="mix_ac")
        if any(c -> Sys.which(c) !== nothing, ("gcc", "clang", "cc"))
            so_mix = compile_shared_lib(c_res.source_path, joinpath(tmp, "mix_c", "mix_ac." * Libdl.dlext))
            handle = Libdl.dlopen(so_mix)
            try
                rhs_ptr = Libdl.dlsym(handle, :asl_aircraft_rhs)
                # Test both in-grid and out-of-grid (extrapolation) states
                for (alpha_v, v_lat) in ((0.12, 3.0), (0.5, -15.0), (-0.3, 0.0))
                    V = 120.0
                    x_test = collect(Float64, pack_state(RigidBodyState(
                        pos_n=ASL.Vec3(0.0, 0.0, -1500.0),
                        vel_b=ASL.Vec3(V * cos(alpha_v), v_lat, V * sin(alpha_v)),
                        euler=EulerAngles(0.05, 0.08, -0.2),
                        omega_b=ASL.Vec3(0.04, -0.02, 0.01),
                    )))
                    u_test = Float64[0.03, -0.04, 0.015, 0.55]
                    dx_c = zeros(13)
                    ccall(rhs_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Ptr{Cdouble}),
                          x_test, u_test, 0.0, dx_c)
                    dx_jl = collect(aircraft_rhs(
                        SVector{13}(x_test), ac_mix,
                        ControlDeflections(aileron=u_test[1], elevator=u_test[2], rudder=u_test[3]),
                        u_test[4], 0.0,
                    ))
                    @test isapprox(dx_c, dx_jl; rtol=1e-11, atol=1e-11)
                end
            finally
                Libdl.dlclose(handle)
            end
        end
        end
    end

    @testset "ErrorStateEKF C99 Codegen & Numerical Parity" begin
        init_state = INSState(
            pos_n=ASL.Vec3(12.0, -4.0, -250.0),
            vel_n=ASL.Vec3(45.0, 3.0, -1.5),
            euler=EulerAngles(0.04, 0.03, 0.7),
            accel_bias=ASL.Vec3(0.02, -0.01, 0.03),
            gyro_bias=ASL.Vec3(-0.001, 0.002, -0.0015),
        )
        ekf_jl = ErrorStateEKF(init_state; sigma_pos=4.0, sigma_vel=0.8, q_accel=0.06, q_gyro=0.003)

        mktempdir() do tmp
        res = export_c_model(ekf_jl, tmp; model_name="nav_ekf")
        @test isfile(res.header_path)
        @test isfile(res.source_path)

        if any(c -> Sys.which(c) !== nothing, ("gcc", "clang", "cc"))
            so_ekf = compile_shared_lib(res.source_path, joinpath(tmp, "nav_ekf." * Libdl.dlext))
            handle = Libdl.dlopen(so_ekf)
            try
                init_ptr = Libdl.dlsym(handle, :asl_ekf_init)
                pred_ptr = Libdl.dlsym(handle, :asl_ekf_predict)
                gnss_ptr = Libdl.dlsym(handle, :asl_ekf_update_gnss)
                baro_ptr = Libdl.dlsym(handle, :asl_ekf_update_baro)
                mag_ptr  = Libdl.dlsym(handle, :asl_ekf_update_mag)

                # Contiguous buffer matching AslEkfState struct layout (245 doubles)
                buf = zeros(Cdouble, 245)
                ccall(init_ptr, Cvoid, (Ptr{Cdouble},), buf)

                f_meas = Float64[0.3, -0.2, -9.75]
                w_meas = Float64[0.01, -0.015, 0.02]
                dt = 0.01

                for step in 1:10
                    ekf_predict!(ekf_jl, f_meas, w_meas, dt)
                    ccall(pred_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Cdouble),
                          buf, f_meas, w_meas, dt, ASL.G0)
                end

                # GNSS update
                pos_m = Float64[12.5, -3.8, -250.2]
                vel_m = Float64[45.1, 2.9, -1.4]
                R_pos_jl = Matrix(Diagonal([2.25, 2.25, 6.25]))
                R_vel_jl = Matrix(Diagonal([0.04, 0.04, 0.09]))
                R_pos_c = Float64[R_pos_jl[i, j] for i in 1:3 for j in 1:3]
                R_vel_c = Float64[R_vel_jl[i, j] for i in 1:3 for j in 1:3]
                ekf_update_gnss!(ekf_jl, pos_m, vel_m; R_pos=R_pos_jl, R_vel=R_vel_jl)
                ccall(gnss_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      buf, pos_m, vel_m, R_pos_c, R_vel_c)

                # Baro update
                alt_m = 250.6
                R_baro = 0.25
                ekf_update_baro!(ekf_jl, alt_m; R_baro=R_baro)
                ccall(baro_ptr, Cvoid, (Ptr{Cdouble}, Cdouble, Cdouble), buf, alt_m, R_baro)

                # Magnetometer update
                mag_ref = Float64[0.21, 0.03, 0.42]
                mag_b = Float64[0.19, 0.05, 0.41]
                R_mag_jl = 1e-4 * Matrix{Float64}(I, 3, 3)
                R_mag_c = Float64[R_mag_jl[i, j] for i in 1:3 for j in 1:3]
                ekf_update_magnetometer!(ekf_jl, mag_b, mag_ref; R_mag=R_mag_jl)
                ccall(mag_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      buf, mag_b, mag_ref, R_mag_c)

                @test isapprox(buf[1:3], collect(ekf_jl.state.pos_n); atol=1e-11, rtol=1e-11)
                @test isapprox(buf[4:6], collect(ekf_jl.state.vel_n); atol=1e-11, rtol=1e-11)
                @test isapprox(buf[7:10], collect(ekf_jl.state.quat); atol=1e-11, rtol=1e-11)
                @test isapprox(buf[11:13], collect(ekf_jl.state.accel_bias); atol=1e-11, rtol=1e-11)
                @test isapprox(buf[14:16], collect(ekf_jl.state.gyro_bias); atol=1e-11, rtol=1e-11)

                P_c = [buf[16 + (i - 1) * 15 + j] for i in 1:15, j in 1:15]
                @test isapprox(P_c, ekf_jl.P; atol=1e-10, rtol=1e-10)

                # B5-P0-09: NULL pointer guards on EKF update functions must return safely without crashing
                c_src_txt = read(res.source_path, String)
                @test occursin("if (!ekf || !pos_meas || !vel_meas || !R_pos || !R_vel) return;", c_src_txt)
                @test occursin("if (!ekf) return;", c_src_txt)
                @test occursin("if (!ekf || !mag_meas_b || !mag_ref_n || !R_mag) return;", c_src_txt)
                ccall(gnss_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      C_NULL, C_NULL, C_NULL, C_NULL, C_NULL)
                ccall(gnss_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      buf, C_NULL, vel_m, R_pos_c, R_vel_c)
                ccall(baro_ptr, Cvoid, (Ptr{Cdouble}, Cdouble, Cdouble), C_NULL, alt_m, R_baro)
                ccall(mag_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      C_NULL, C_NULL, C_NULL, C_NULL)
                ccall(mag_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      buf, mag_b, C_NULL, R_mag_c)
                @test true
            finally
                Libdl.dlclose(handle)
            end
        end
        end
    end
end
