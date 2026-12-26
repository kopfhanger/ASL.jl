# ASL.jl

航空航天科学计算与飞行器建模仿真 Julia 库（Aerospace Scientific Library in Julia）。

`ASL.jl` 是一个纯 Julia 构建的高性能航空航天科学计算与飞行器仿真库，提供 SI 国际单位制下的高精度 6-DOF 飞行动力学、WGS-84 大地测量、自动微分（`ForwardDiff.jl`）配平与线性化、经典/现代/自适应/NMPC 飞控与制导、INS/ES-EKF/UKF/RTS 导航滤波、声明式多物理场系统图、C99 / FMI 2.0 代码生成及 MAVLink v2 / FlightGear UDP 桥接能力。核心动力学热路径 `aircraft_rhs` / `aircraft_rhs!` 满足类型稳定与 **0 B 堆分配**红线。

## 环境要求与安装

- **Julia**：`>= 1.13`
- **本地开发安装**：

```julia
using Pkg
Pkg.develop(path=".")
Pkg.instantiate()
```

## 快速上手

```julia
using ASL

f16 = f16_benchmark_model()
tr = trim_aircraft(f16, TrimCondition(airspeed=160.0, altitude=3000.0))
lin = linearize_aircraft(f16, tr)
modes = analyze_modes(lin)
```

## 可选包扩展（Package Extensions）

核心包仅依赖轻量科学计算库，重型生态能力通过 Julia Package Extensions（`ext/`）按需加载：

| 扩展模块 | 触发依赖 | 功能 |
| --- | --- | --- |
| `ASLMakieExt` | `Makie`（如 `CairoMakie` / `GLMakie`） | 3D 航迹、6-DOF 仪表盘、CEP 散布、包线模态、交互式回放与视频录制 |
| `ASLSparseExt` | `DifferentiationInterface`, `SparseConnectivityTracer`, `SparseMatrixColorings` | 稀疏雅可比模式检测与着色加速（`prepare_sparse_jacobian` / `sparse_jacobian`） |
| `ASLKernelAbstractionsExt` | `KernelAbstractions` | CPU/GPU 并行 6-DOF 蒙特卡洛拉偏（`run_monte_carlo_ka`） |
| `ASLModelingToolkitExt` | `ModelingToolkit`（v10+） | 符号化线性飞机系统生成（`build_mtk_aircraft_system`） |

## 测试、基准与文档

```bash
# 运行核心测试套件
julia --project=. -e 'using Pkg; Pkg.test()'

# 运行核心零分配与纳秒级性能基准
julia --project=. benchmark/run_benchmarks.jl

# 本地构建 Documenter HTML 文档
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

## 文档与示例

- 坐标系、单位制与四元数约定：[docs/CONVENTIONS.md](docs/CONVENTIONS.md)
- API 与架构索引：[docs/API.md](docs/API.md)
- 工程路线图：[ROADMAP.md](ROADMAP.md) 与 [docs/LONG_TERM_PLAN.md](docs/LONG_TERM_PLAN.md)
- 完整示例集：`examples/ex01_m1_showcase.jl` 至 `examples/ex17_interactive_3d_replay.jl`（其中 `ex09_m9_f16_benchmark_viz.jl` 与 `ex17_interactive_3d_replay.jl` 需在已安装 `CairoMakie` 或 `GLMakie` 的环境中运行）

## 致谢

本项目在基础功能模块划分与经典航空建模场景设计上参考了 Gitee 上的 [ASL](https://gitee.com/ravencss/asl) 项目，全部核心算法、物理模型与公开基准算例均采用纯 Julia 独立重新实现，并在此基础上拓展了自动微分（`ForwardDiff.jl`）配平与线性化、现代/自适应/NMPC 飞控、INS/ES-EKF/UKF/RTS 导航滤波、C99/FMI 2.0 代码生成、MAVLink/FlightGear 桥接及多扩展生态。

## 许可证

本项目基于 [MIT License](LICENSE) 开源。
