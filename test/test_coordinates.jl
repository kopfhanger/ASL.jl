@testset "Coordinates & Attitude" begin
    e = EulerAngles(0.3, -0.2, 1.1)
    C_bn = dcm_b_from_n(e)
    C_nb = dcm_n_from_b(e)

    # Orthogonality & determinant
    @test isapprox(C_bn * C_nb, Mat3(I); atol=1e-14)
    @test isapprox(det(C_bn), 1.0; atol=1e-14)

    # Euler <-> DCM round-trip
    e_back = euler_from_dcm_b_from_n(C_bn)
    @test isapprox(e_back.phi, e.phi; atol=1e-14)
    @test isapprox(e_back.theta, e.theta; atol=1e-14)
    @test isapprox(e_back.psi, e.psi; atol=1e-14)

    # Gimbal lock safety (theta = +pi/2)
    e_lock = EulerAngles(0.0, π / 2, 0.7)
    C_lock = dcm_b_from_n(e_lock)
    e_lock_back = euler_from_dcm_b_from_n(C_lock)
    @test isapprox(dcm_b_from_n(e_lock_back), C_lock; atol=1e-12)

    # Euler <-> Quaternion consistency
    q_nb = quat_n_from_b(e)
    q_bn = quat_b_from_n(e)
    v_b = Vec3(12.0, -3.5, 4.2)
    @test isapprox(q_nb * v_b, C_nb * v_b; atol=1e-14)
    @test isapprox(q_bn * (C_nb * v_b), v_b; atol=1e-14)

    e_q = euler_from_quat_n_from_b(q_nb)
    @test isapprox(e_q.phi, e.phi; atol=1e-14)
    @test isapprox(e_q.theta, e.theta; atol=1e-14)
    @test isapprox(e_q.psi, e.psi; atol=1e-14)

    # Attitude kinematics: euler_rates & quat_derivative consistency
    ω_b = Vec3(0.1, -0.2, 0.3)
    ė = euler_rates(e, ω_b)
    q_vec = SVector{4}(q_nb.q.s, q_nb.q.v1, q_nb.q.v2, q_nb.q.v3)
    q̇ = quat_derivative(q_vec, ω_b)
    # Finite-difference check on small dt
    dt = 1e-7
    e_next = EulerAngles(e.phi + ė[1] * dt, e.theta + ė[2] * dt, e.psi + ė[3] * dt)
    q_next_from_e = quat_n_from_b(e_next)
    q_next_from_q = normalize(q_vec + q̇ * dt)
    q_next_e_vec = SVector{4}(q_next_from_e.q.s, q_next_from_e.q.v1, q_next_from_e.q.v2, q_next_from_e.q.v3)
    @test isapprox(abs(dot(q_next_from_q, q_next_e_vec)), 1.0; atol=1e-12)

    # Aerodynamic frames: wind & stability
    V, α, β = 180.0, 0.12, -0.05
    v_air_b = velocity_from_air_angles(V, α, β)
    ang = air_angles(v_air_b)
    @test isapprox(ang.airspeed, V; atol=1e-12)
    @test isapprox(ang.alpha, α; atol=1e-12)
    @test isapprox(ang.beta, β; atol=1e-12)

    # Body-to-wind aligns airspeed vector along +x_w
    v_w = body_to_wind(α, β, v_air_b)
    @test isapprox(v_w, Vec3(V, 0.0, 0.0); atol=1e-12)
    @test isapprox(wind_to_body(α, β, v_w), v_air_b; atol=1e-12)

    # Stability frame orthogonality
    C_sb = dcm_s_from_b(α)
    @test isapprox(C_sb * dcm_b_from_s(α), Mat3(I); atol=1e-14)

    # Zero-speed edge case
    zero_ang = air_angles(Vec3(0.0, 0.0, 0.0))
    @test zero_ang.airspeed == 0.0 && zero_ang.alpha == 0.0 && zero_ang.beta == 0.0

    # Zero allocation checks
    assert_zero_alloc(dcm_b_from_n, e)
    assert_zero_alloc(euler_from_dcm_b_from_n, C_bn)
    assert_zero_alloc(quat_n_from_b, e)
    assert_zero_alloc(euler_rates, e, ω_b)
    assert_zero_alloc(quat_derivative, q_vec, ω_b)
    assert_zero_alloc(dcm_w_from_b, α, β)
    assert_zero_alloc(air_angles, v_air_b)
    assert_zero_alloc(velocity_from_air_angles, V, α, β)

    # B5-P1-05: quat_derivative Float32 type stability & zero allocation
    q32 = SVector{4,Float32}(1f0, 0f0, 0f0, 0f0)
    w32 = SVector{3,Float32}(0.1f0, -0.2f0, 0.3f0)
    dq32 = @inferred quat_derivative(q32, w32)
    @test dq32 isa SVector{4,Float32}
    dq32k = @inferred quat_derivative(q32, w32; k_norm=1.0f0)
    @test dq32k isa SVector{4,Float32}
    assert_zero_alloc(quat_derivative, q32, w32)
end
