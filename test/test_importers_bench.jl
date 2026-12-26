using Test
using LinearAlgebra
using StaticArrays
using ASL

@testset "Short-Term 3: JSBSim XML, Flight-Log CSV & Benchmark Baseline" begin
    @testset "JSBSim <fdm_config> XML Importer (Units, 1D/2D/3D Tables, Derivatives)" begin
        jsbsim_xml = """
        <?xml version="1.0"?>
        <!-- Sample JSBSim Config -->
        <fdm_config name="TestJet" version="2.0">
          <metrics>
            <wingarea unit="FT2">300.0</wingarea>
            <wingspan unit="FT">30.0</wingspan>
            <chord unit="FT">10.0</chord>
            <location name="AERORP" unit="IN">
              <x>10.0</x><y>0.0</y><z>0.0</z>
            </location>
          </metrics>
          <mass_balance>
            <ixx unit="SLUG*FT2">9496.0</ixx>
            <iyy unit="SLUG*FT2">55814.0</iyy>
            <izz unit="SLUG*FT2">63100.0</izz>
            <ixz unit="SLUG*FT2">982.0</ixz>
            <emptywt unit="LBS">20500.0</emptywt>
            <location name="CG" unit="IN">
              <x>12.0</x><y>0.0</y><z>0.0</z>
            </location>
          </mass_balance>
          <propulsion>
            <engine file="F100">
              <location unit="M"><x>2.0</x><y>0.0</y><z>0.0</z></location>
              <thruster file="nozzle">
                <milthrust unit="LBF">15000.0</milthrust>
              </thruster>
            </engine>
          </propulsion>
          <aerodynamics>
            <axis name="LIFT">
              <function name="aero/coefficient/CLalpha">
                <product>
                  <property>aero/qbar-psf</property>
                  <property>metrics/Sw-sqft</property>
                  <table>
                    <independentVar lookup="row">aero/alpha-deg</independentVar>
                    <independentVar lookup="column">velocities/mach</independentVar>
                    <tableData>
                              0.2    0.8
                      -10.0  -0.60  -0.70
                        0.0   0.10   0.12
                       10.0   0.85   0.98
                    </tableData>
                  </table>
                </product>
              </function>
              <function name="aero/coefficient/CLde">
                <product>
                  <property>aero/qbar-psf</property>
                  <property>metrics/Sw-sqft</property>
                  <property>fcs/elevator-pos-rad</property>
                  <value>0.42</value>
                </product>
              </function>
            </axis>
            <axis name="DRAG">
              <function name="aero/coefficient/CD0">
                <product>
                  <property>aero/qbar-psf</property>
                  <property>metrics/Sw-sqft</property>
                  <table>
                    <independentVar lookup="row">aero/alpha-rad</independentVar>
                    <tableData>
                      -0.2  0.04
                       0.0  0.02
                       0.2  0.05
                    </tableData>
                  </table>
                </product>
              </function>
            </axis>
            <axis name="PITCH">
              <function name="aero/coefficient/Cm_tbl">
                <product>
                  <table>
                    <independentVar lookup="row">aero/alpha-rad</independentVar>
                    <independentVar lookup="column">aero/beta-rad</independentVar>
                    <independentVar lookup="table">velocities/mach</independentVar>
                    <tableData breakPoint="0.2">
                            -0.1   0.1
                      -0.2   0.10  0.08
                       0.2  -0.12 -0.14
                    </tableData>
                    <tableData breakPoint="0.8">
                            -0.1   0.1
                      -0.2   0.11  0.09
                       0.2  -0.15 -0.17
                    </tableData>
                  </table>
                </product>
              </function>
              <function name="aero/coefficient/Cmq">
                <product>
                  <property>aero/ci2vel</property>
                  <property>velocities/q-aero-rad_sec</property>
                  <value>-11.5</value>
                </product>
              </function>
              <function name="aero/coefficient/Cmde">
                <product>
                  <property>fcs/elevator-pos-rad</property>
                  <value>-1.05</value>
                </product>
              </function>
            </axis>
          </aerodynamics>
        </fdm_config>
        """

        res = parse_jsbsim_xml(jsbsim_xml)
        @test res.name == "TestJet"
        ac = res.aircraft
        @test isapprox(ac.aero.geom.S, 300.0 * 0.09290304; rtol=1e-10)
        @test isapprox(ac.aero.geom.b, 30.0 * 0.3048; rtol=1e-10)
        @test isapprox(ac.aero.geom.c_bar, 10.0 * 0.3048; rtol=1e-10)
        @test isapprox(ac.mass.mass, 20500.0 * 0.45359237; rtol=1e-10)
        @test isapprox(ac.propulsion.T_max_sl, 15000.0 * 4.4482216152605; rtol=1e-10)

        @test isapprox(ac.aero.CLde, 0.42; atol=1e-12)
        @test isapprox(ac.aero.Cmq, -11.5; atol=1e-12)
        @test isapprox(ac.aero.Cmde, -1.05; atol=1e-12)

        # Evaluate 2D CL(alpha_deg->rad, Mach), 1D CD, 3D Cm
        @test isapprox(ac.aero.CL_table(0.0, 0.5), 0.11; atol=1e-12)
        @test isapprox(ac.aero.CD_table(0.0), 0.02; atol=1e-12)
        @test isapprox(ac.aero.Cm_table(0.2, 0.0, 0.5), -0.145; atol=1e-12)

        # Full 6-DOF RHS evaluates cleanly with zero error
        x = pack_state(RigidBodyState(pos_n=ASL.Vec3(0.0, 0.0, -2000.0), vel_b=ASL.Vec3(150.0, 0.0, 5.0)))
        dx = aircraft_rhs(x, ac, ControlDeflections(elevator=-0.02), 0.5, 0.0)
        @test all(isfinite, dx)

        # B5-P1-22: DOCTYPE, quoted '>', <sum> with multiple <product>s, <tank> location skipped, body-axis warning
        xml_edge = """
        <?xml version="1.0"?>
        <!DOCTYPE fdm_config SYSTEM "jsbsim.dtd">
        <fdm_config name="EdgeJet" version="2.0" note="a>b">
          <metrics>
            <wingarea unit="M2">20.0</wingarea>
            <wingspan unit="M">10.0</wingspan>
            <chord unit="M">2.0</chord>
          </metrics>
          <mass_balance>
            <ixx unit="KG*M2">1000.0</ixx><iyy unit="KG*M2">2000.0</iyy><izz unit="KG*M2">2500.0</izz>
            <emptywt unit="KG">1000.0</emptywt>
          </mass_balance>
          <propulsion>
            <tank type="FUEL"><location unit="M"><x>99.0</x><y>0.0</y><z>0.0</z></location></tank>
            <engine file="E1">
              <location unit="M"><x>-2.0</x><y>0.0</y><z>0.0</z></location>
              <thruster file="T1"><milthrust unit="N">5000.0</milthrust></thruster>
            </engine>
          </propulsion>
          <aerodynamics>
            <axis name="X"><function name="aero/X"><product><value>0.1</value></product></function></axis>
            <axis name="LIFT">
              <function name="aero/CL_h">
                <table>
                  <independentVar>aero/h_b-mac-ft</independentVar>
                  <tableData>
                    0.0 0.1
                    1.0 0.0
                  </tableData>
                </table>
              </function>
            </axis>
            <axis name="PITCH">
              <function name="aero/Cm_sum">
                <sum>
                  <product><property>fcs/elevator-pos-rad</property><value>-0.8</value></product>
                  <product><property>velocities/q-aero-rad_sec</property><value>-10.0</value></product>
                </sum>
              </function>
            </axis>
          </aerodynamics>
        </fdm_config>
        """
        res_e = parse_jsbsim_xml(xml_edge)
        # JSBSim structural +X is aft, so engine at x=-2.0 m maps to +2.0 m FRD (tank at x=99.0 m is skipped)
        @test res_e.aircraft.propulsion.position[1] ≈ 2.0
        @test isapprox(res_e.aircraft.aero.Cmde, -0.8; atol=1e-12)
        @test isapprox(res_e.aircraft.aero.Cmq, -10.0; atol=1e-12)
        @test any(w -> occursin("body-axis", w), res_e.warnings)
        # Batch 5D: aero/h_b-mac-ft must not bypass axis regex check
        @test any(w -> occursin("h_b-mac-ft", w) || occursin("unsupported axis names", w), res_e.warnings)
    end

    @testset "Flight-Test / PX4 CSV Log Importer -> EKF & SysID Closed-Loop" begin
        # 1. PX4-style CSV log (microsecond timestamp) -> ErrorStateEKF replay
        io_px4 = IOBuffer("""
        timestamp,accel_x,accel_y,accel_z,gyro_x,gyro_y,gyro_z,pos_n,pos_e,pos_d,vn,ve,vd,baro_alt
        1000000,0.05,-0.02,-9.80665,0.001,-0.002,0.0,0.0,0.0,-100.0,20.0,0.0,0.0,100.0
        1010000,0.05,-0.02,-9.80665,0.001,-0.002,0.0,0.2,0.0,-100.0,20.0,0.0,0.0,100.0
        1020000,0.05,-0.02,-9.80665,0.001,-0.002,0.0,0.4,0.0,-100.0,20.0,0.0,0.0,100.0
        """)
        log_px4 = parse_flight_log(io_px4)
        @test log_px4.source_format == :px4
        @test isapprox(log_px4.times, [0.0, 0.01, 0.02]; atol=1e-12)

        nav_data = flight_log_to_imu_gnss(log_px4)
        ekf = ErrorStateEKF(INSState(pos_n=ASL.Vec3(0.0, 0.0, -100.0), vel_n=ASL.Vec3(20.0, 0.0, 0.0)))
        for k in 2:length(nav_data.times)
            dt = nav_data.times[k] - nav_data.times[k - 1]
            ekf_predict!(ekf, nav_data.f_meas[k], nav_data.omega_meas[k], dt)
        end
        ekf_update_gnss!(ekf, nav_data.pos_n[end], nav_data.vel_n[end])
        ekf_update_baro!(ekf, nav_data.alt[end])
        @test isapprox(ekf.state.pos_n[1], 0.4; atol=0.1)

        # 2. Generic flight-test CSV -> estimate_aero_derivatives SysID
        geom = AeroGeometry(S=16.2, b=11.0, c_bar=1.5)
        true_aero = LinearAeroModel(geom; CL0=0.25, CLa=4.6, CLq=3.2, CLde=0.38,
                                    CD0=0.03, k_ind=0.05, Cm0=0.02, Cma=-0.55, Cmq=-11.0, Cmde=-1.05,
                                    CYb=-0.35, Clb=-0.08, Clda=0.22, Cnb=0.07, Cndr=-0.06)
        buf = IOBuffer()
        println(buf, "time_s,airspeed,alpha,beta,qbar,p,q,r,aileron,elevator,rudder,fx,fy,fz,mx,my,mz")
        for i in 1:40
            t = 0.05 * (i - 1)
            α = 0.04 + 0.08 * sin(1.3 * t)
            β = 0.03 * cos(1.7 * t)
            p = 0.2 * sin(2.1 * t)
            q = 0.15 * cos(1.9 * t)
            r = -0.1 * sin(1.5 * t)
            da = 0.05 * sin(2.5 * t)
            de = -0.04 + 0.06 * cos(2.2 * t)
            dr = 0.03 * cos(1.8 * t)
            ad = AirData(60.0, α, β, 60.0 / 340.294, 0.5 * 1.225 * 60.0^2)
            w = aero_wrench(true_aero, ad, ASL.Vec3(p, q, r), ControlDeflections(aileron=da, elevator=de, rudder=dr))
            println(buf, "$t,60.0,$α,$β,$(ad.qbar),$p,$q,$r,$da,$de,$dr,$(w.force_b[1]),$(w.force_b[2]),$(w.force_b[3]),$(w.moment_b[1]),$(w.moment_b[2]),$(w.moment_b[3])")
        end
        seekstart(buf)
        log_sys = parse_flight_log(buf)
        sd = flight_log_to_sysid(log_sys, geom)
        fit = estimate_aero_derivatives(geom, sd.air_seq, sd.omega_seq, sd.ctrl_seq, sd.F_aero_b, sd.M_aero_b; ridge=1e-12)
        @test isapprox(fit.aero.CLa, 4.6; atol=1e-4)
        @test isapprox(fit.aero.Cmde, -1.05; atol=1e-4)
        @test fit.r2.CL > 0.9999

        # B5-P0-06: flight_log_to_sysid with non-nothing propulsion models
        mass_p = MassProperties(1200.0, 1200.0, 1800.0, 2600.0; cg=ASL.Vec3(0.1, 0.0, 0.0))
        buf_p = IOBuffer()
        println(buf_p, "time_s,airspeed,alpha,beta,alt,ax,ay,az,gx,gy,gz,throttle")
        for i in 1:6
            t_i = 0.1 * (i - 1)
            println(buf_p, "$t_i,60.0,0.05,0.0,1000.0,2.5,0.0,-0.5,0.0,0.01,0.0,0.7")
        end
        tbl_eng = LookupTable(([0.0, 1.0], [0.0, 5000.0]), [1.0 0.7; 1.1 0.8]; axis_names=("mach", "alt"))
        for eng_p in (
            SimpleJetEngine(T_max_sl=4500.0, position=ASL.Vec3(-1.0, 0.0, 0.2)),
            TableJetEngine(4500.0, tbl_eng; position=ASL.Vec3(-1.0, 0.0, 0.2)),
            RocketMotor(thrust=5000.0, isp=250.0, burn_time=0.35, position=ASL.Vec3(-1.0, 0.0, 0.2)),
        )
            seekstart(buf_p)
            log_p = parse_flight_log(buf_p)
            sd_p = flight_log_to_sysid(log_p, geom; mass=mass_p, propulsion=eng_p)
            @test sd_p.F_aero_b !== nothing && sd_p.M_aero_b !== nothing
            atm_1 = isa_atmosphere(1000.0)
            Fp1, Mp1 = propulsion_wrench(eng_p, 0.7, sd_p.air_seq[1], atm_1, 1000.0; cg=mass_p.cg, t=0.0)
            @test isapprox(sd_p.F_aero_b[1], ASL.Vec3(2.5, 0.0, -0.5) * mass_p.mass - Fp1; atol=1e-9)
            # B5-P1-22: qbar uses altitude-dependent density atm_seq[i].density (not sea-level 1.225)
            @test isapprox(sd_p.air_seq[1].qbar, 0.5 * atm_1.density * 60.0^2; atol=1e-9)
        end

        # Batch 5D: Duplicate alias column emits a warning
        io_dup = IOBuffer("time_s,alpha,aoa\n0.0,0.05,0.06\n0.1,0.05,0.06\n")
        @test_logs (:warn, r"already-populated canonical channel") parse_flight_log(io_dup)
    end

    @testset "Performance Regression Benchmark Harness" begin
        bench_mod = Module(:_ASLBenchTest)
        Base.include(bench_mod, joinpath(@__DIR__, "..", "benchmark", "run_benchmarks.jl"))
        res = Base.invokelatest(bench_mod.run_benchmarks; samples=20, iters_per_sample=50, save_baseline=false, quiet=true)
        @test res.all_zero_alloc_passed
    end
end
