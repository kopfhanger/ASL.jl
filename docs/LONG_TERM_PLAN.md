# ASL.jl 长期演进与技术规划（Beyond M9）

本文档记录 `ASL.jl` 在完成核心动力学与仿真阶段（M0–M5）、科学计算增强阶段（M6–M9）以及首轮扩展（方向 1–5）后的长期工程演进路线。

---

## 一、 高保真飞行物理与环境场深化
- [x] **连续大气湍流（Dryden）**：实现符合 MIL-F-8785C / MIL-HDBK-1797 标准的 Dryden 成形滤波器（随高度与空速自适应尺度长度及湍流强度，输出线速度与等效角速度扰动）
- [ ] **连续大气湍流（Von Kármán）**：后续补充高阶有理逼近 Von Kármán 湍流成形滤波器
- [x] **危险天气风场**：三维微下击暴流（Microburst）涡环模型、边界层风廓线与风切变（Wind Shear）剖面
- [x] **世界地磁模型（IGRF）**：按经纬高与历元计算地磁参考矢量（磁偏角/磁倾角），替换常值地磁模型（`igrf_magnetic_field`）
- [x] **高阶重力与亚轨道动力学**：在 `spherical_earth_rhs` 中补充 $J_2/J_3$ 带谐重力摄动，打通临近空间/再入全包线仿真（`gravity_j2_j3_ecef` / `gravity_j2_j3_ned`）
- [x] **多模态气动伺服弹性（ASE）**：耦合机翼弯曲/扭转广义模态，支持颤振边界（Flutter）AD 特征值扫描（`ASEModel` / `flutter_eigenvalue_sweep`）
- [x] **燃料晃动与变质心耦合**：推进剂消耗与液体晃动等效摆模型耦合（`FuelSloshModel` / `fuel_slosh_rhs`）
- [x] **地面道面深化**：跑道不平度功率谱激励、湿滑/结冰跑道 $\mu$-slip 曲线及拦阻索/弹射滑跑事件（`RunwaySurfaceModel` / `tire_mu_slip` / `ArrestorHookModel` / `CatapultModel`）

## 二、 制导、导航与控制（GNC）算法纵深
- [x] **在线非线性 MPC（NMPC）**：基于 `ForwardDiff` 线性化与 QP/NLP 求解器的带硬约束滚动时域飞行控制器
- [x] **控制分配与容错控制（CA / FTC）**：加权伪逆、有界二次规划控制分配器（支持舵面卡死 Jam 与效能损失 LOE 实时重分配）与 $L_1$/MRAC 自适应控制（`L1AdaptiveController` / `MRACController`）
- [x] **UKF 与 RTS 固定区间平滑器**：补充无迹卡尔曼滤波（UKF）与 RTS 固定区间平滑器用于试飞真值重构（`UnscentedKalmanFilter` / `rts_smooth`）
- [ ] **因子图平滑器（Factor Graph）**：后续补充非线性因子图批量/增量平滑后端
- [x] **视觉/地形辅助导航接口**：预留光流、地形匹配（TERCOM）与紧耦合 GNSS 伪距/多普勒更新接口（`ekf_update_optical_flow!` / `ekf_update_tercom!` / `ekf_update_tight_gnss!`）
- [x] **三维避障与重规划（Dubins + RRT*）**：3D Dubins Airplane（含螺旋爬升/下降）结合 RRT* 处理三维禁飞区约束
- [ ] **三维栅格 A* 规划器**：后续补充三维栅格 A* 启发式路径搜索

## 三、 生态数据互通与真实试飞闭环
- [x] **JSBSim XML 导入器**：解析开源 JSBSim 气动/推进/质量 XML 配置并映射为 `TableAeroModel` 与 `AircraftModel`
- [x] **飞控 CSV 日志导入**：支持试飞 CSV 日志解析并对接 `estimate_aero_derivatives` 与 `ErrorStateEKF`，形成实飞数据辨识与导航复现闭环
- [ ] **PX4 ULog / ArduPilot BIN 原生二进制解析**：后续补充原生二进制日志解包器
- [x] **MAVLink v2 / FlightGear UDP 桥接层**：支持作为 PX4 / ArduPilot SITL 高保真物理引擎以及推流至 FlightGear（`FGNetFDM`）
- [ ] **Foxglove / Unreal 实时流协议**：后续补充 WebSocket/Foxglove MCAP 及 Unreal 视景推流适配

## 四、 高性能计算、符号建模与嵌入式部署深化
- [x] **C99 代码生成全覆盖**：支持将 1D–3D `LookupTable` 序列化为 C99 静态常量数组 + 二分查找插值，以及导出 `ErrorStateEKF` 独立嵌入式 C 代码
- [x] **FMI 2.0 跨平台与 Model Exchange / Co-Simulation**：支持多平台二进制（`.so` / `.dylib` / `.dll`）打包与 ME/CS 模式（`fmi_type=:me/:cs/:both`，`fmi2SetContinuousStates` / `fmi2GetDerivatives`）
- [ ] **FMI 3.0 标准支持**：后续补充 FMI 3.0 XML 与 C ABI 导出
- [x] **符号稀疏加速与 GPU 并行**：通过包扩展（`ASLSparseExt`、`ASLModelingToolkitExt`、`ASLKernelAbstractionsExt`）接入 `DifferentiationInterface` + `SparseConnectivityTracer` + `SparseMatrixColorings`、`ModelingToolkit.jl` 与 `KernelAbstractions.jl`，支持稀疏雅可比追踪、符号系统编译及 CPU/GPU 并行蒙特卡洛（`prepare_sparse_jacobian`、`sparse_jacobian`、`build_mtk_aircraft_system`、`run_monte_carlo_ka`）

## 五、 工程化验证体系、基准台账与交互体验
- [x] **外部权威基准与 Golden 台账**：对标 Stevens & Lewis F-16 配平/模态、US76 ISA / WGS-84 与 Golden 对比台账（`test/test_fmi_me_and_benchmarks.jl`）
- [x] **零依赖微基准监控（`benchmark/`）**：基于无外部依赖的批量内循环纳秒级计时框架（`benchmark/run_benchmarks.jl`）监控核心动力学与导航函数的耗时与 `0 B` 零分配红线（不强制引入 `BenchmarkTools.jl`）
- [x] **交互式调试面板与文档站**：基于 `Observable` 的统一 `ASLMakieExt`（依赖 `Makie`，同时支持 `CairoMakie` / `GLMakie`）3D 交互式飞行回放（`plot_interactive_replay` / `record_flight_replay` / `plot_obstacle_mission_3d`），以及 `docs/Project.toml`、`docs/make.jl` 与 `.github/workflows/CI.yml` 文档/CI 流水线

---

## 分阶段执行优先级

### 近期计划（离线环境可直接推进）
1. **Dryden 湍流/微下击暴流风场模型 + 舵面控制分配与故障容错**
2. `export_c_model` 支持 `TableAeroModel` 查表 C99 序列化与 `ErrorStateEKF` C 代码生成
3. JSBSim XML / 飞控 CSV 日志导入接口 + `benchmark/` 性能回归基线

### 中期计划
1. NMPC 在线约束控制器与 3D Dubins + RRT* 障碍物避碰
2. MAVLink UDP 桥接（PX4 SITL / FlightGear 联调）
3. `GLMakie` 实时交互式 3D 视景 Extension

### 远期计划（联网/CI 环境完备后）
1. `ModelingToolkit.jl` 符号扩展与 GPU 大规模并行蒙特卡洛
2. `Documenter.jl` 在线文档站与 GitHub Actions 自动化发布
