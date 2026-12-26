# Example 11: Strapdown INS / 15-State ES-EKF Navigation & Aerodynamic SysID

using LinearAlgebra
using Random
using StaticArrays
using ASL

println("=== 1. 15-State ES-EKF with GNSS Outage ===")
rng = MersenneTwister(2026)
dt = 0.02
ba_true = Vec3(0.12, -0.08, 0.05)
bg_true = Vec3(0.006, -0.004, 0.003)
imu = IMUModel(; accel_bias_init=ba_true, gyro_bias_init=bg_true, accel_noise_std=0.02, gyro_noise_std=0.001, accel_rw_std=0.0, gyro_rw_std=0.0)
ist = IMUState(imu)
gnss = GNSSReceiver(; pos_noise_std=Vec3(0.5, 0.5, 0.8), vel_noise_std=Vec3(0.05, 0.05, 0.08), outage_start=6.0, outage_end=9.0)
baro = BaroAltimeter(; noise_std=0.3)
mag = MagnetometerModel(; noise_std=0.005)

ekf = ErrorStateEKF(INSState(; pos_n=Vec3(2.0, -2.0, -299.0), vel_n=Vec3(35.0, 0.0, 0.0)))

let
    quat_true = SVector(1.0, 0.0, 0.0, 0.0)
    pos_true = Vec3(0.0, 0.0, -300.0)
    vel_true = Vec3(35.0, 0.0, 0.0)
    ist_loc = ist

    for k in 1:600
        t = k * dt
        omega_true = Vec3(0.03 * cos(0.5 * t), 0.02 * sin(0.4 * t), 0.10)
        C_nb = dcm_n_from_b(euler_from_quat_n_from_b(ASL.QuatRotation(quat_true[1], quat_true[2], quat_true[3], quat_true[4])))
        a_n = Vec3(-1.5 * sin(0.2 * t), 1.5 * cos(0.2 * t), 0.0)
        f_b = transpose(C_nb) * (a_n - Vec3(0.0, 0.0, G0))

        quat_true = ASL._quat_mul_vec(quat_true, ASL._rotvec_to_quat(omega_true * dt))
        vel_true = vel_true + a_n * dt
        pos_true = pos_true + vel_true * dt

        meas_imu, ist_loc = sample_imu(imu, f_b, omega_true, ist_loc, dt; rng=rng)
        ekf_predict!(ekf, meas_imu.accel_b, meas_imu.gyro_b, dt)

        if k % 5 == 0
            g_m = sample_gnss(gnss, pos_true, vel_true, t; rng=rng)
            if g_m.valid
                ekf_update_gnss!(ekf, g_m.pos_n, g_m.vel_n)
            end
            ekf_update_baro!(ekf, sample_baro(baro, pos_true; rng=rng))
            ekf_update_magnetometer!(ekf, sample_magnetometer(mag, quat_true; rng=rng), mag.field_n)
        end
    end
    println("Final pos err = ", round(norm(ekf.state.pos_n - pos_true); digits=3), " m | gyro bias err = ", round(norm(ekf.state.gyro_bias - bg_true); digits=5), " rad/s")
end

println("\n=== 2. Equation-Error Aerodynamic SysID (Cessna 172) ===")
c172 = cessna172_benchmark_model()
atm = isa_atmosphere(1500.0)
air_seq = AirData{Float64}[]; omega_seq = Vec3{Float64}[]; ctrl_seq = ControlDeflections{Float64}[]
F_seq = Vec3{Float64}[]; M_seq = Vec3{Float64}[]
for i in 1:100
    t = 0.05 * i
    ad = air_data(velocity_from_air_angles(55.0 + 2.0 * sin(t), deg2rad(3.0 + 3.0 * sin(1.3t)), deg2rad(3.0 * cos(1.1t))), atm)
    om = Vec3(0.2 * sin(1.7t), 0.2 * cos(1.4t), 0.15 * sin(0.9t))
    ct = ControlDeflections(0.06 * sin(1.9t), -0.05 + 0.06 * cos(1.2t), 0.05 * sin(0.8t), 0.0, 0.0)
    w = aero_wrench(c172.aero, ad, om, ct; cg=c172.mass.cg)
    push!(air_seq, ad); push!(omega_seq, om); push!(ctrl_seq, ct)
    push!(F_seq, w.force_b); push!(M_seq, w.moment_b)
end
res = estimate_aero_derivatives(c172.aero.geom, air_seq, omega_seq, ctrl_seq, F_seq, M_seq; cg=c172.mass.cg)
println("Identified CLa = ", round(res.aero.CLa; digits=3), " (true = ", c172.aero.CLa, "), R²(CL) = ", round(res.r2.CL; digits=5))
