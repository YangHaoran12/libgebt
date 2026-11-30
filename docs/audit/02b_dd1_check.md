# D_D1 刚度切线缺项实验（FD 定论）

对象：`gebt::system::IntegrateTangent`（`include_tangent=false` 的原始刚度块）与 `gebt::system::IntegrateResidual` 的中心差分 Jacobian。程序 `/tmp/dd1_check/dd1_check.cpp`（只链接已构建的 `libgebt/build/libgebt.so`，未改源码、未重编库）：
`g++ -std=gnu++20 -O2 -I .../libgebt/include -isystem .../eigen3 dd1_check.cpp -L .../libgebt/build -lgebt -Wl,-rpath,...`

## 实验设置

- 单梁单元：3 节点 GLL(2)，节点参考线弯曲 `x0(s)=(s,0.15 sin(πs),0.05s²)`；节点 `q0` 由 `TangentTwistToQuaternion` 给不同扭转；`r_j` 取不同旋转向量（0.10–0.18 rad，非单位旋转）；`v/vd` 6 分量非零（`ω≈0.3`、`ω̇≈0.4`）；`mu={0.01..0.06}` 全 6 分量；重力 `(0,-9.81,0)`；截面含轴/剪/弯/扭刚度与 CG 偏心（`eta≠0`）。
- 扰动：对每个节点 `j` 的 6 个 dof（平移 + `r_j ← Exp(δ e_c)⊗r_j`，与两实现的 `r←Exp(ψ)⊗r` 更新一致）中心差分，`δ=1e-7`（并用 `1e-6` 做收敛性验证），残差 `6×n` 列。
- 被检量：`IntegrateTangent` 的 `stiffness` 块 `[(i*n+j)]`（`include_stiffness=true, include_tangent=false, beta′=gamma′=0`），逐块与 FD 比较。
- 自检：本程序复算的每 QP 量（C/M/D/strain/strain_dot/FC/FD/FD1/FD2/FI/FG）与 `system::EvaluateQp` **逐项差为 0**，保证上游 17 块复算用的是同一 QP 数据。

## δ 收敛性与 FD-vs-libgebt

| 场景 | max abs 差 | 相对差 (÷max\|K\|) | δ=1e-6 vs 1e-7 |
|---|---|---|---|
| S1 full（mu, ω, vd, r≠1） | 9.31e-04 | **2.25e-10** | 2.30e-10 |
| S2 mu=0 | 9.44e-04 | **2.28e-10** | 2.33e-10 |
| S3 ω=0 | 9.39e-04 | **2.26e-10** | 2.32e-10 |
| S4 r=identity | 4.66e-04 | **1.15e-10** | 1.04e-10 |
| S5 mu=0, ω=0 | 9.44e-04 | **2.28e-10** | 2.33e-10 |
| S6 ω̇_rot=0 | 9.40e-04 | **2.27e-10** | 2.32e-10 |

`|K|max ≈ 4.14e6`；逐块 max 绝对差：平移列 4.5e-04、转动列 9.3e-04（S1），即相对 1e-10 量级。**libgebt 刚度块就是其自身残差的精确 Jacobian**（含阻尼、含 `ω`、含 `r≠1` 时同样成立），差值与 δ 无关地稳定在 ~1e-10。

## 上游 17 块字面复算（同一 QP 数据）

按 `kn/system/beams/integrate_stiffness_matrix.hpp:99-100` 的四族式
`S=C·(Cuu+DD1)+D·(Ouu+KD1)+B·(Puu+PD2)+A·(K_I+Quu+KD2)`，块公式照
`calculate_{Ouu,Puu,Quu,D_D1,K_D1,K_D2,P_D2}.hpp` + `masses/calculate_inertia_stiffness_matrix.hpp`（Kokkos `C=beta*C+alpha*A*B` 语义）在 libgebt 侧复算：

| 场景 | max abs(FD − S_kn) | 相对差 |
|---|---|---|
| S1 full | 4.45e+03 | 1.07e-03 |
| S2 mu=0 | 2.26e+02 | 5.45e-05 |
| S3 ω=0 | 4.46e+02 | 1.08e-04 |
| S4 r=identity | 4.53e+03 | 1.12e-03 |

DD1 家族开关（`t1 = Cuu` vs `Cuu+DD1`）：S1 相对差 **1.07e-03 → 1.07e-03（无变化）**；去掉 KD1/KD2/PD2 后 1.07e-03→5.36e-04（KD 家族占约一半）；把 Ouu/Quu 的 `C11·SS−Nt` 反号则劣化到 1.28e-01。静态（mu=0）差 5.45e-05 与 DD1 无关。

## 结论

- **C → B（撤销疑似缺项）**：FD 与 libgebt `stiffness` 块自洽到 **2.3e-10**（6 个场景，δ 收敛 1e-10–2.3e-10），libgebt 切线不存在缺项；对 libgebt 补任何 `D_D1` 型刚度贡献都会破坏这个精确性。
- `D_D1`（`D12 tilde(ω)`/`D22 tilde(ω)`）不是该残差精确 Jacobian 的必要项：残差里 `FD1` 只依赖速度，`∂FD1/∂u=0`，c1 族（`w/J·φ′φ′`）不应出现阻尼项；复算数据也显示开关 DD1 对差值 **<1e-4** 无影响。
- 按源码字面复算的上游 17 块与本残差的精确 Jacobian 差 5.5e-05–1.1e-03（远高于 FD 噪声 1e-10），可能来自上游分块对转动增量参数化（QP `E(r)` vs 节点 `r`、`T` 约定）的近似，或本复算在 `Ouu/Quu/K_D1` 的约定差；该差值不由 DD1 主导（KD 家族 ~5e-4、其余 ~5e-5）。
- 影响：阻尼梁的 Newton 切线在 libgebt 侧是精确的；与上游 S 的差异只影响"与上游逐项对表"，不构成数值缺陷。建议把 `audit/02_kernels.md` 中该行由「C 疑似」改为「B（libgebt 融合解析导数，上游为分块近似；FD 自洽 2.3e-10）」。

## 最小修法建议

不需要修改 libgebt。若要追求与上游 S 的逐项可比，只应增加一个**测试侧**的 17 块 dump 对照（无需改内核），并先用上游 `T^T`（`calculate_tangent_operator.hpp:49-64`，`q_delta=0` 时 `T=I`）与 `E(r)` 约定校准复算；不建议把上游分块公式移植进 libgebt，否则会把切线从精确 Jacobian 退化为近似。
