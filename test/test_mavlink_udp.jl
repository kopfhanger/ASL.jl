using Test
using ASL
using Random
using Sockets

@testset "MAVLink v2 & FlightGear UDP Bridge" begin
    @testset "CRC-16/MCRF4XX & CRC_EXTRA" begin
        @test mavlink_crc_extra(0) == 0x32
        @test mavlink_crc_extra(30) == 0x27
        @test mavlink_crc_extra(32) == 0xb9
        @test mavlink_crc_extra(33) == 0x68
        @test mavlink_crc_extra(74) == 0x14
        @test mavlink_crc_extra(93) == 0x2f
        @test mavlink_crc_extra(107) == 0x6c
        @test mavlink_crc_extra(113) == 0x7c
        @test mavlink_crc_extra(115) == 0x04
        @test mavlink_crc_extra(99999) === nothing

        # Corrupted CRC must fail decode
        hb = MAVLinkHeartbeat(; custom_mode=42, type=1, autopilot=12, base_mode=0x81, system_status=4)
        bytes = encode_mavlink(hb; seq=7, sysid=1, compid=1)
        @test bytes[1] == 0xFD
        corrupted = copy(bytes)
        corrupted[end] ⊻= 0x01
        @test decode_mavlink(corrupted) === nothing
        @test decode_mavlink(bytes[1:5]) === nothing

        # B5-P1-21: Unknown incompat_flags rejected
        bad_flags = copy(bytes)
        bad_flags[3] = 0x02
        @test decode_mavlink(bad_flags) === nothing
    end

    @testset "All MAVLink v2 Messages Round-Trip & Zero-Trimming" begin
        msgs = [
            MAVLinkHeartbeat(; custom_mode=0x00010000, type=1, autopilot=12, base_mode=129, system_status=4),
            MAVLinkAttitude(1234, 0.1f0, -0.05f0, 1.57f0, 0.01f0, -0.02f0, 0.03f0),
            MAVLinkLocalPositionNED(2345, 100.5f0, -40.2f0, -500.0f0, 50.0f0, 2.0f0, -1.5f0),
            MAVLinkGlobalPositionInt(3456, 376213129, -1223789554, 300000, 300000, 4500, -120, 50, 18000),
            MAVLinkVfrHud(55.0f0, 54.0f0, 300.0f0, 1.5f0, 90, 65),
            MAVLinkHilActuatorControls(; time_usec=999000, flags=1, controls=[0.1f0, -0.2f0, 0.05f0, 0.65f0], mode=0x80),
            MAVLinkHilSensor(1000000, 0.1f0, -0.2f0, -9.81f0, 0.01f0, 0.02f0, -0.03f0, 0.22f0, 0.0f0, 0.44f0, 1013.25f0, 12.5f0, 100.0f0, 15.0f0, 0x1fff, 0),
            MAVLinkHilGPS(2000000, 376213129, -1223789554, 150000, 100, 150, 5000, 4900, 1000, -50, 1150, 3, 12, 0, 1200),
            MAVLinkHilStateQuaternion(3000000, (1.0f0, 0.0f0, 0.0f0, 0.0f0), 0.0f0, 0.0f0, 0.0f0, 376213129, -1223789554, 300000, 5000, 0, 0, 5000, 5000, 0, 0, -1000),
        ]

        for (idx, m) in enumerate(msgs)
            raw = encode_mavlink(m; seq=idx, sysid=2, compid=3)
            pkt = decode_mavlink(raw)
            @test pkt !== nothing
            @test pkt.seq == UInt8(idx)
            @test pkt.sysid == 0x02
            @test pkt.compid == 0x03
            decoded = decode_mavlink_message(pkt)
            @test typeof(decoded) === typeof(m)
            @test decoded == m
        end

        # Verify trailing zero trimming reduces wire length for sparse controls
        sparse_act = MAVLinkHilActuatorControls(; time_usec=100, controls=[0.25f0])
        raw_sparse = encode_mavlink(sparse_act)
        @test length(raw_sparse) < 10 + 81 + 2
        pkt_sparse = decode_mavlink(raw_sparse)
        @test pkt_sparse !== nothing
        dec_sparse = decode_mavlink_message(pkt_sparse)
        @test dec_sparse.controls[1] ≈ 0.25f0
        @test all(iszero, dec_sparse.controls[2:16])
    end

    @testset "ASL Physics -> MAVLink Message Converters" begin
        ref_lla = GeodeticPosition(deg2rad(37.6213), deg2rad(-122.3790), 10.0)
        state = RigidBodyState(
            pos_n=ASL.Vec3(120.0, -50.0, -500.0),
            vel_b=ASL.Vec3(60.0, 1.0, -2.0),
            euler=EulerAngles(0.05, 0.03, 1.2),
            omega_b=ASL.Vec3(0.01, -0.02, 0.04),
        )
        atm = isa_atmosphere(500.0)
        ad = air_data(state.vel_b, atm)
        imu = IMUMeasurement{Float64}(ASL.Vec3(0.1, -0.2, -9.8), ASL.Vec3(state.omega_b))
        gnss = GNSSMeasurement{Float64}(state.pos_n, ASL.Vec3(55.0, 20.0, -1.0), true)

        m_att = mavlink_attitude(state, 500)
        @test m_att.roll ≈ Float32(0.05) atol=1f-4
        @test m_att.pitch ≈ Float32(0.03) atol=1f-4
        @test m_att.yaw ≈ Float32(1.2) atol=1f-4

        m_loc = mavlink_local_position_ned(state, 500)
        @test m_loc.x ≈ 120.0f0
        @test m_loc.z ≈ -500.0f0

        m_glob = mavlink_global_position_int(state, ref_lla, 500)
        @test abs(m_glob.lat - round(Int32, 37.6213 * 1e7)) < 20000
        @test m_glob.relative_alt == 500000

        m_hud = mavlink_vfr_hud(state, ad; throttle_pct=72.0)
        @test m_hud.throttle == 72
        @test m_hud.airspeed > 50.0f0

        m_sen = mavlink_hil_sensor(imu, ASL.Vec3(0.22, 0.0, 0.44), 500.0, ad, 500_000)
        @test m_sen.abs_pressure ≈ Float32(atm.pressure / 100.0)
        @test m_sen.zacc ≈ -9.8f0

        m_gps = mavlink_hil_gps(gnss, ref_lla, 500_000)
        @test m_gps.fix_type == 3
        @test m_gps.satellites_visible == 10

        m_hil_q = mavlink_hil_state_quaternion(state, ref_lla, ASL.Vec3(0.0, 0.0, -G0), ad, 500_000)
        @test m_hil_q.zacc ≈ -1000 atol=2

        # B5-P1-21: Safe time_boot_ms wraparound and finite checks; sysid validation before bind
        m_wrap = mavlink_attitude(state, Int64(2)^32 + 42)
        @test m_wrap.time_boot_ms == UInt32(42)
        @test_throws InexactError open_mavlink_udp(; local_host="127.0.0.1", local_port=0, sysid=300)
    end

    @testset "UDP Loopback SITL Closed-Loop Stepping" begin
        # Bind two loopback bridges on OS-assigned ephemeral ports (local_port=0)
        autopilot = open_mavlink_udp(; local_host="127.0.0.1", local_port=0, remote_host="127.0.0.1", remote_port=1, sysid=1, compid=1)
        sim = open_mavlink_udp(; local_host="127.0.0.1", local_port=0, remote_host="127.0.0.1", remote_port=autopilot.local_port, sysid=1, compid=2)
        autopilot.remote_port = sim.local_port

        try
            f16 = f16_benchmark_model()
            tr = trim_aircraft(f16; airspeed=160.0, altitude=3000.0)
            ref_lla = GeodeticPosition(deg2rad(37.6213), deg2rad(-122.3790), 0.0)
            imu_m = IMUModel(; accel_noise_std=0.005, gyro_noise_std=0.0005)
            gnss_m = GNSSReceiver(; pos_noise_std=ASL.Vec3(0.2, 0.2, 0.3), vel_noise_std=ASL.Vec3(0.02, 0.02, 0.03))
            baro_m = BaroAltimeter(; noise_std=0.2)
            mag_m = MagnetometerModel(; noise_std=0.001)
            rng = MersenneTwister(123)

            # Autopilot sends HIL_ACTUATOR_CONTROLS to sim
            cmd_msg = MAVLinkHilActuatorControls(;
                time_usec=10_000,
                controls=[0.0f0, Float32(tr.controls.elevator / 0.45), 0.0f0, Float32(tr.throttle)],
                mode=0x80,
            )
            send_mavlink!(autopilot, cmd_msg)

            res = step_sitl_bridge!(
                sim, tr.state, f16, ref_lla, 0.01, 0.0;
                imu_model=imu_m, gnss_model=gnss_m, baro_model=baro_m, mag_model=mag_m,
                timeout_s=2.0, rng=rng,
            )

            @test res.actuator_msg isa MAVLinkHilActuatorControls
            @test res.controls.elevator ≈ tr.controls.elevator atol=1e-5
            @test res.throttle ≈ tr.throttle atol=1e-5
            @test res.state.pos_n[1] > tr.state.pos_n[1]

            # Autopilot receives the 3 HIL messages emitted by sim
            received_types = DataType[]
            for _ in 1:3
                rx = recv_mavlink!(autopilot; timeout_s=2.0)
                @test rx !== nothing
                rx !== nothing && push!(received_types, typeof(rx.message))
            end
            @test MAVLinkHilSensor in received_types
            @test MAVLinkHilGPS in received_types
            @test MAVLinkHilStateQuaternion in received_types
        finally
            close_mavlink_udp!(sim)
            close_mavlink_udp!(autopilot)
        end
    end

    @testset "FlightGear FGNetFDM 408-Byte Big-Endian UDP" begin
        ref_lla = GeodeticPosition(deg2rad(37.6213), deg2rad(-122.3790), 0.0)
        state = RigidBodyState(
            pos_n=ASL.Vec3(50.0, 20.0, -1000.0),
            vel_b=ASL.Vec3(80.0, 0.0, 0.0),
            euler=EulerAngles(0.1, 0.05, 1.5),
            omega_b=ASL.Vec3(0.0, 0.0, 0.0),
        )
        ctrl = ControlDeflections(; aileron=0.02, elevator=-0.04, rudder=0.01)
        fdm = pack_fg_net_fdm(state, ref_lla, ctrl; throttle=0.75, cur_time=42)
        bytes = encode_fg_net_fdm(fdm)
        @test length(bytes) == 408

        fdm2 = decode_fg_net_fdm(bytes)
        @test fdm2.version == UInt32(24)
        @test fdm2.altitude ≈ fdm.altitude
        @test fdm2.phi ≈ Float32(0.1) atol=1f-5
        @test fdm2.theta ≈ Float32(0.05) atol=1f-5
        @test fdm2.psi ≈ Float32(1.5) atol=1f-5
        @test fdm2.elevator ≈ Float32(-0.04 / 0.45)
        @test fdm2.left_aileron ≈ Float32(0.02 / 0.35)
        @test fdm2.right_aileron ≈ Float32(-0.02 / 0.35)
        @test fdm2.rudder ≈ Float32(0.01 / 0.45)

        # Real UDP loopback send/recv of FGNetFDM on OS-assigned ephemeral port with timeout guard
        rx_sock = UDPSocket()
        tx_sock = UDPSocket()
        bind(rx_sock, ip"127.0.0.1", 0)
        rx_port = ASL._udp_local_port(rx_sock)
        try
            rx_task = @async recvfrom(rx_sock)
            nbytes = send_fg_net_fdm!(tx_sock, "127.0.0.1", Int(rx_port), fdm)
            @test nbytes == 408
            status = timedwait(() -> istaskdone(rx_task), 2.0; pollint=0.005)
            @test status == :ok
            _, rx_buf = fetch(rx_task)
            fdm_rx = decode_fg_net_fdm(rx_buf)
            @test fdm_rx.version == UInt32(24)
            @test fdm_rx.cur_time == UInt32(42)
        finally
            close(rx_sock)
            close(tx_sock)
        end
        # Batch 5D: Large UInt64 time_boot_ms wraps cleanly without InexactError
        msg_wrap = mavlink_attitude(state, typemax(UInt64))
        @test msg_wrap.time_boot_ms == typemax(UInt32)
        # Batch 5E: pack_fg_net_fdm wraps large UInt64 cur_time cleanly
        fdm_wrap = pack_fg_net_fdm(state, ref_lla, ctrl; cur_time=typemax(UInt64))
        @test fdm_wrap.cur_time == typemax(UInt32)
    end
end
