# ASL.jl Performance Regression Baseline

- Julia: `1.13.5`
- OS / Arch: `Linux` / `x86_64`
- CPU: `Intel(R) Core(TM) Ultra 7 265K` (`20` logical cores, `Threads.nthreads() = 1`)
- Methodology: batched inner loop (`samples=500`, `iters_per_sample=200`) with accumulator sink

| Benchmark | Median (ns) | P99 (ns) | Alloc (B) | Redline |
| --- | ---: | ---: | ---: | --- |
| isa_atmosphere | 19.1 | 20.0 | 0 | PASS (0 B) |
| dcm_b_from_n | 12.5 | 13.5 | 0 | PASS (0 B) |
| quat_n_from_b | 11.7 | 11.8 | 0 | PASS (0 B) |
| lla_to_ecef | 9.8 | 13.0 | 0 | PASS (0 B) |
| aircraft_rhs (LinearAeroModel) | 131.1 | 164.9 | 0 | PASS (0 B) |
| aircraft_rhs (TableAeroModel) | 191.0 | 212.7 | 0 | PASS (0 B) |
| aircraft_rhs! (LinearAeroModel) | 133.4 | 174.1 | 0 | PASS (0 B) |
| ins_propagate | 57.4 | 57.6 | 0 | PASS (0 B) |
| step_dryden | 76.4 | 80.3 | 0 | PASS (0 B) |
| microburst_wind_ned | 21.1 | 21.1 | 0 | PASS (0 B) |
| landing_gear_wrench | 138.4 | 174.6 | 0 | PASS (0 B) |
| gravity_j2_j3_ecef | 4.6 | 6.1 | 0 | PASS (0 B) |
| igrf_magnetic_field | 490.9 | 501.0 | 0 | PASS (0 B) |
| fuel_slosh_rhs | 22.8 | 23.0 | 0 | PASS (0 B) |
| projectile_rhs | 93.4 | 100.0 | 0 | PASS (0 B) |
| l1_guidance_accel | 43.6 | 47.8 | 0 | PASS (0 B) |
| allocate_weighted_pinv | 518.6 | 1089.1 | 2224 | INFO |
