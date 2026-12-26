# 物理量、单位制与坐标系约定（Conventions）

为保证 `ASL.jl` 各模块（大气、大地测量、气动、推进、起落架、6-DOF 动力学与控制系统）之间无缝组合且避免符号歧义，全库统一遵循以下约定。

## 1. 单位制
- 全库内部计算**一律采用国际单位制（SI）**：
  - 长度：`m`
  - 质量：`kg`
  - 时间：`s`
  - 角度：`rad`（仅在面向用户的展示或明确带 `_deg` 后缀的辅助函数中使用角度制）
  - 角速度：`rad/s`
  - 力：`N`
  - 力矩：`N·m`
  - 温度：`K`
  - 压强：`Pa`
  - 密度：`kg/m³`

## 2. 坐标系定义（均为右手系）
- **地心固联坐标系（ECEF, $e$）**：原点在地球质心，$x_e$ 指向本初子午线与赤道交点，$z_e$ 指向北极，$y_e$ 构成右手系。
- **当地北东地坐标系（NED, $n$）**：原点在参考点或飞行器质心，$x_n$ 指北（North），$y_n$ 指东（East），$z_n$ 指向地心（Down）。
- **机体坐标系（FRD, $b$）**：原点在飞行器质心，$x_b$ 指向机头（Forward），$y_b$ 指向右翼（Right），$z_b$ 指向机腹（Down）。
- **风轴坐标系（Wind, $w$）**：原点在飞行器质心，$x_w$ 沿空速矢量方向，$z_w$ 在机体对称面内指向下方，$y_w$ 构成右手系。
  - 迎角 $\alpha = \operatorname{atan}(w_a, u_a)$
  - 侧滑角 $\beta = \operatorname{asin}(v_a / V_a)$（$V_a = \sqrt{u_a^2 + v_a^2 + w_a^2}$）
- **稳定轴坐标系（Stability, $s$）**：由机体坐标系绕 $y_b$ 轴反向旋转迎角 $\alpha$ 得到。

## 3. 姿态表示与旋转方向
- **欧拉角顺序**：采用航空标准 **Z-Y-X（3-2-1）内旋顺序**：偏航角 $\psi$（yaw）→ 俯仰角 $\theta$（pitch）→ 滚转角 $\phi$（roll），记为 `(phi, theta, psi)` 或 `EulerAngles(phi, theta, psi)`。
- **旋转矩阵命名约定**：`dcm_b_from_n`（或 $C_b^n$ / $R_{b \leftarrow n}$）表示将向量从 $n$ 系投影到 $b$ 系，即 $\mathbf{v}_b = C_{b \leftarrow n} \mathbf{v}_n$。
- **四元数约定**：采用单位四元数，**标量在前** $(q_w, q_x, q_y, q_z)$，与 `Rotations.jl` 的 `QuatRotation` 保持一致。

## 4. 泛型与性能约定
- 所有核心数据结构与物理模型函数均对标量类型 `T <: Real` 泛型化，以原生支持 `ForwardDiff.Dual` 等自动微分类型。
- 连续动力学右端函数统一采用 SciML 风格签名 `rhs!(du, u, p, t)` 或无分配纯函数 `rhs(u, p, t)`，核心步进路径必须满足 `@inferred` 且零堆分配。
