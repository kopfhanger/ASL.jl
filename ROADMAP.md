# ASL.jl 长期工程推进大纲

本项目构建纯 Julia 航空航天科学计算与飞行器仿真库 **`ASL.jl`**。整体分为两个阶段：

1. **第一阶段（M0–M5）：核心动力学与多体仿真底座** — 完整覆盖基础数学、大地测量、多维查表、经典控制、6-DOF 飞行物理、起落架与多体协同仿真，底层对接 Julia 成熟科学计算生态，确保数值一致性与零分配性能。
2. **第二阶段（M6–M9）：可微分析、现代控制与工程部署** — 依托 Julia 的自动微分、符号建模、高通量并行和现代控制生态，升级为科研级飞行器建模、控制综合与优化平台。

---

## 工程目录规划

```text
ASL.jl/
├── LICENSE
├── Project.toml
├── ROADMAP.md
├── README.md
├── .github/workflows/CI.yml    # 多平台测试、Package Extensions 与 Documenter CI
├── benchmark/                  # 核心零分配与纳秒级性能回归基准
├── docs/
│   ├── Project.toml            # Documenter 文档环境
│   ├── make.jl                 # Documenter 构建脚本
│   ├── CONVENTIONS.md          # 单位制、坐标系、四元数与接口规范
│   ├── API.md                  # 完整导出符号与架构参考
│   └── LONG_TERM_PLAN.md       # 长期演进规划
├── ext/                        # Package Extensions (Makie / Sparse / KA / MTK)
├── src/
│   ├── ASL.jl                  # 主入口与公共导出
│   ├── core/                   # 坐标系、大地测量(WGS-84)、基础类型与常量
│   ├── data/                   # 多维查表、JSBSim XML 与试飞 CSV 日志导入
│   ├── models/                 # 大气、质量、气动、推进、舵机、起落架、风场、传感器、6-DOF、环境物理
│   ├── control/                # 传递函数/PID/现代控制/自适应/NMPC/控制分配/制导与 Dubins-RRT*
│   ├── navigation/             # 捷联惯导、ES-EKF、UKF、RTS 平滑器、视觉/TERCOM/紧耦合 GNSS
│   ├── analysis/               # 自动配平、AD 线性化、包线扫描、系统辨识、蒙特卡洛、轨迹优化、Golden
│   ├── simulation/             # SciML 求解封装、离散飞控回调、多体协同引擎
│   └── deployment/             # 声明式系统图、C99/FMI 2.0 代码生成、MAVLink/FlightGear UDP 桥接
├── examples/                   # 全阶段示例脚本（ex01–ex17）
└── test/                       # 单元测试、物理守恒、AD/零分配红线与回归套件
```

---

## 第一阶段：核心动力学与多体仿真底座（M0–M5）

### M0：工程底座与回归测试基准
- [x] 初始化 `ASL.jl` 包骨架（`Project.toml`、`src/`、`test/`、`docs/`）
- [x] 配置 `.gitignore`，隔离构建缓存、覆盖率与文档产物
- [x] 制定《物理量、单位制与坐标系约定》（`docs/CONVENTIONS.md`）
- [x] 建立单元测试框架与零分配/类型稳定性检查辅助工具
- [x] 建立 Golden Test 数值回归对比管线（`GoldenReport` / `compare_golden_csv`）

### M1：基础数学、大地测量与查表数据层
- [x] 基于 `StaticArrays.jl`、`LinearAlgebra`、`Rotations.jl` 提供 `Vec3`、`Mat3`、欧拉角/四元数/DCM 变换封装
- [x] 实现 WGS-84 大地测量模块（`Geodesy`）：LLA ↔ ECEF ↔ NED、曲率半径、大圆航线与地理方位
- [x] 实现飞行坐标系变换（`Coordinate`）：地轴系 NED、机体轴系 FRD、风轴系、稳定轴系及 $\alpha, \beta$ 互转
- [x] 实现多维查表解析器（`data/`）：解析 1D–4D 气动/发动机表格并编译为类型稳定的插值结构体
- [x] 完成 M1 核心单元测试、零分配验证与基础示例（`examples/ex01_m1_showcase.jl`）

### M2：经典控制与频域分析层
- [x] 对接 `ControlSystemsBase.jl` 封装传递函数构造、串并联/反馈连接与离散化
- [x] 实现带抗饱和（条件积分/反计算）与微分滤波/角速率反馈的零分配离散 PID 控制器及连续 `pid_tf`
- [x] 实现时域阶跃性能指标（`step_metrics`）与频域 Bode/稳定裕度分析（`bode_data`、`frequency_margins`）
- [x] 完成 M2 单元测试与俯仰姿态控制回路示例（`examples/ex02_m2_control.jl`）

### M3：核心飞行物理组件与 6-DOF 动力学
- [x] 标准大气模型（`Atmosphere`：US Standard Atmosphere 1976 7 层模型 + Sutherland 黏度 + `air_data`）
- [x] 质量特性模型（`MassProperties` 预缓存逆惯量矩阵、`VariableMassModel` 变质量/质心/惯量）
- [x] 舵机模型（`FirstOrderActuator`、`SecondOrderActuator`：位置与速率限幅）
- [x] 推进模型（`SimpleJetEngine`、`TableJetEngine`、`RocketMotor` 与质心力矩合成）
- [x] 气动模型（`LinearAeroModel`：升阻侧力与三轴力矩导数、地效修正、气动参考点到质心力矩转换）
- [x] 6-DOF 刚体动力学（`rigid_body_rhs` 平地球 + `spherical_earth_rhs` 自转椭球地球、`aircraft_rhs`/`aircraft_rhs!` 对接 `OrdinaryDiffEqTsit5`）
- [x] 完成 M3 单元测试（含无外力刚体能量/角动量守恒校验与零分配检查）及无人机 6-DOF 闭环仿真示例（`examples/ex03_m3_uav_flight.jl`）

### M4：起落架与地面运动动力学
- [x] 实现起落架几何、支柱压缩/缓冲弹簧-阻尼力、轮胎侧偏、前轮转向与差动刹车模型（`LandingGearSet`、`tricycle_gear`、`strut_wrench`）
- [x] 提供 `gear_min_clearance` 配合 `ContinuousCallback` 精确检测接地/离地事件，消除穿透振荡
- [x] 完成 M4 单元测试及地面起飞/转向滑跑示例（`examples/ex04_m4_takeoff_taxi.jl`）

### M5：多体协同仿真框架与全功能验收
- [x] 设计基于多重派发与 `DiscreteCallback` 的混合仿真调度引擎（连续动力学 + 离散飞控/传感器/事件）
- [x] 实现多对象协同仿真框架（多实体状态同步、相对几何、导引律与交战/任务事件）
- [x] 完成多体协同拦截示例（`examples/ex05_m5_coop_intercept.jl`）与 M0–M5 阶段回归验收

---

## 第二阶段：可微分析、现代控制与工程部署（M6–M9）

### M6：全链路可微与自动化飞行力学分析
- [x] 全模型 `Real` 泛型化，全面兼容 `ForwardDiff.jl`
- [x] 一键非线性配平（平飞、爬升、盘旋、过载机动，基于精确 `ForwardDiff` 雅可比与阻尼 Levenberg-Marquardt）
- [x] 配平点自动微分精确线性化（直接生成 $(A, B, C, D)$ 与纵向/横航向模态特征值）
- [x] 飞行包线网格批量线性化与增益调度表自动生成（`linearize_envelope`、`build_gain_schedule`、`schedule_trim_tables`）

### M7：现代控制、先进制导与不确定性量化
- [x] 扩展现代控制与制导库：LQR/LQG、非线性动态逆（NDI）、边界层滑模控制（SMC）、$SO(3)$ 几何姿态控制、增强比例导引（APN）与最优零脱靶量导引（ZEM）
- [x] 基于 `EnsembleProblem` 的多线程蒙特卡洛拉偏仿真（`run_monte_carlo`）、CEP 统计（`cep_statistics`）与 Saltelli-Jansen Sobol 全局敏感性分析（`sobol_sensitivity`）
- [x] 直接梯形配点轨迹优化接口（`TrajectoryOptProblem`、`solve_trajectory_opt`：能量/燃料最优、自由终端时间最优与球形避障约束）

### M8：声明式多物理场建模与工程部署
- [x] 提供声明式多物理场组件图与编译器（`SystemGraph`、`AirframeBlock`、`ActuatorBlock`、`SensorLagBlock`、`GainLawBlock`、`compile_system`、`simulate_system`），支持拓扑排序、代数环检测与 SciML 求解
- [x] 提供独立 C99 代码生成、原生动态库编译、FMI 2.0 Co-Simulation `.fmu` 打包导出与确定性实时 HIL 步进基准（`export_c_model`、`compile_shared_lib`、`export_fmu`、`run_hil_benchmark`）

### M9：开源合规生态、可视化与文档体系
- [x] 构建完全开源的公开基准机型数据集（`f16_benchmark_model`、`cessna172_benchmark_model`）
- [x] 通过 Package Extension（`ext/ASLMakieExt.jl`）提供 `Makie`（兼容 `CairoMakie` / `GLMakie`）3D 航迹、6-DOF 仪表盘、CEP 散布圆、飞行包线热力图与交互式回放
- [x] 完善理论与 API 手册（`docs/CONVENTIONS.md`、`docs/API.md`）与全阶段示例集（`ex01`–`ex17`）

---

## 工程红线
1. **性能与类型稳定**：核心连续动力学 `rhs!` 强制要求 `@inferred` 与 `@allocated == 0`。
2. **物理守恒测试**：无外力刚体、无阻力抛体等基准工况强制验证动量、角动量与机械能守恒。
3. **轻量依赖解耦**：可视化、MTK、重型优化均以 Julia Package Extensions（`ext/`）按需加载。
4. **仓库卫生**：严禁将本地 `Manifest.toml`、覆盖率文件、文档构建目录与二进制中间产物纳入 Git 跟踪。
