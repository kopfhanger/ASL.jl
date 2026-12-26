# Example 16: Closed-Loop MAVLink v2 SITL & FlightGear FGNetFDM UDP Bridge
# Demonstrates loopback PX4/ArduPilot-style HIL_SENSOR/HIL_GPS/HIL_STATE_QUATERNION
# streaming, HIL_ACTUATOR_CONTROLS reception, and FlightGear FGNetFDM UDP output.

using ASL
using Sockets
using Random

function main()
    f16 = f16_benchmark_model()
    tr = trim_aircraft(f16; airspeed=160.0, altitude=3000.0)
    ref_lla = GeodeticPosition(deg2rad(37.6213), deg2rad(-122.3790), 0.0)

    autopilot = open_mavlink_udp(; local_host="127.0.0.1", local_port=0, remote_host="127.0.0.1", remote_port=1, sysid=1, compid=1)
    sim = open_mavlink_udp(; local_host="127.0.0.1", local_port=0, remote_host="127.0.0.1", remote_port=autopilot.local_port, sysid=1, compid=2)
    autopilot.remote_port = sim.local_port

    state = tr.state
    imu_m = IMUModel(; accel_noise_std=0.01, gyro_noise_std=0.001)
    imu_st = IMUState(imu_m)
    rng = MersenneTwister(42)

    dt = 0.02
    try
        for k in 1:25
            t = (k - 1) * dt
            # Simulated autopilot sends trim actuator command
            act = MAVLinkHilActuatorControls(;
                time_usec=round(UInt64, t * 1e6),
                controls=[
                    Float32(tr.controls.aileron / 0.35),
                    Float32(tr.controls.elevator / 0.45),
                    Float32(tr.controls.rudder / 0.45),
                    Float32(tr.throttle),
                ],
                mode=0x80,
            )
            send_mavlink!(autopilot, act)

            res = step_sitl_bridge!(
                sim, state, f16, ref_lla, dt, t;
                imu_model=imu_m, imu_state=imu_st,
                timeout_s=0.1, rng=rng,
            )
            state = res.state
            imu_st = res.imu_state

            # Drain incoming HIL telemetry on autopilot side
            while recv_mavlink!(autopilot; timeout_s=0.0) !== nothing
            end

            # Stream 408-byte FlightGear FGNetFDM packet (e.g. to localhost:5500)
            fdm = pack_fg_net_fdm(state, ref_lla, res.controls; throttle=res.throttle, cur_time=k)
            @assert length(encode_fg_net_fdm(fdm)) == 408
        end

        println("SITL loopback completed: pos_n = $(round.(state.pos_n; digits=2)) m, h = $(round(-state.pos_n[3]; digits=2)) m")
    finally
        close_mavlink_udp!(sim)
        close_mavlink_udp!(autopilot)
    end
end

main()
