# Example 14: C99 Codegen & FMU Export for TableAeroModel (F-16) and ErrorStateEKF
using ASL
using Libdl
using LinearAlgebra

function main()
    out_dir = mktempdir()

    # 1. Export nonlinear F-16 TableAeroModel to C99 + FMI 2.0 FMU
    f16 = f16_nonlinear_table_model()
    fmu = export_fmu(f16, joinpath(out_dir, "f16_table.fmu"); model_name="f16_table")
    println("F-16 TableAeroModel FMU generated: ", fmu.fmu_path)

    # 2. Export 15-state ErrorStateEKF to standalone zero-allocation C99
    init_state = INSState(
        pos_n=Vec3(0.0, 0.0, -500.0),
        vel_n=Vec3(120.0, 0.0, 0.0),
        euler=EulerAngles(0.0, 0.03, 0.0),
    )
    ekf = ErrorStateEKF(init_state)
    c_ekf = export_c_ekf(ekf, joinpath(out_dir, "ekf_c"); model_name="asl_ekf")
    println("ErrorStateEKF C99 generated: ", c_ekf.source_path)

    if any(c -> Sys.which(c) !== nothing, ("gcc", "clang", "cc"))
        so_ekf = compile_shared_lib(c_ekf.source_path, joinpath(out_dir, "ekf_c", "asl_ekf." * Libdl.dlext))
        h = Libdl.dlopen(so_ekf)
        try
            buf = zeros(Cdouble, 245)
            ccall(Libdl.dlsym(h, :asl_ekf_init), Cvoid, (Ptr{Cdouble},), buf)
            f_meas = Float64[0.0, 0.0, -ASL.G0]
            w_meas = Float64[0.0, 0.0, 0.0]
            ccall(Libdl.dlsym(h, :asl_ekf_predict), Cvoid,
                  (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Cdouble),
                  buf, f_meas, w_meas, 0.01, ASL.G0)
            println("C99 EKF pos_n after 1 predict step: ", buf[1:3])
        finally
            Libdl.dlclose(h)
        end
    end
end

main()
