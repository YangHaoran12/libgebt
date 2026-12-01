> **历史基线报告（已归档，2026-12-01）**：本文记录修补前（2026-11-29 前后）的数值核对。
> 文中"切线与离散残差不一致""材料阻尼/偏心质量切线有误"等结论**已被后续工作更新**：
> 缺陷已修复，当前刚度块是其自身残差的精确 Jacobian（FD 自洽 2.3e-10，见
> [../audit/02b_dd1_check.md](../audit/02b_dd1_check.md)）；逐项判定与处置见
> [../upstream_parity_audit.md](../upstream_parity_audit.md) §5 与
> [../audit/02_kernels.md](../audit/02_kernels.md)。
> 文末的"API 设计"已归档为 [api_design.md](api_design.md)，当前权威文档为
> [../abi_overview.md](../abi_overview.md)。保留原因：保存修补前基线数字与探针方法，供回溯。

# 梁单元切线与离散残差的数值核对

_历史基线报告。核对修补前的 libgebt Eigen 实现，并对照当时本地的 kynema-fmb `2138b2b4` 源码。那份工作副本已移除；本文引用的上游路径均相对于 kynema-fmb 源码树根目录，按实际使用的 commit `be5bd1b` 给出（即 spack 安装版本）。两个 commit 之间只有一个仅修改文档的提交，`src/` 无改动，故原文行号在 `be5bd1b` 上同样成立，无需换算。_

## 结论

当前梁单元的构型切线与实际离散残差的导数存在可复现的差异。非均匀节点转动的主要误差来自积分点转角的离散映射。材料阻尼还有两个独立的力矩切线错误。对照源码，以上三项都出现在 kynema-fmb 中。偏心质量的隔离试验另确认了一个 Eigen 移植符号错误和一个两份实现共有的重力项遗漏。

本报告的数值来自当前 Eigen 核心。上游归属依据残差、局部切线和装配源码。探针在临时目录运行，分别替换导数项，残差定义和仓库生产代码保持原样。

## 积分点转动线性化

令 $q_j$ 为节点相对旋转四元数，$N_j$ 为积分点形函数，$N'_j$ 为沿参考轴的导数。两份残差实现计算 $p=\sum_j N_jq_j$、$r=p/\|p\|$ 和 $a=\sum_j N'_jq_j$。随后用 $r$ 计算截面旋转，用 $\kappa=2E(r)a$ 计算曲率。$a$ 是原始四元数插值的空间导数。下面的微分针对这个已实现的离散残差，公式适用于 $\|p\|>0$。 [Eigen 积分点插值与应变](../../src/system/beam_kernels.cpp#L143-L214) · 上游插值：kynema-fmb `be5bd1b` `src/system/beams/interpolate_to_quadrature_point_for_stiffness.hpp` L19–L40 · 上游应变：kynema-fmb `be5bd1b` `src/system/beams/calculate_strain.hpp` L27–L46

节点空间转角扰动 $\delta\theta_j$ 对应 $\delta q_j=\tfrac12 E(q_j)^T\delta\theta_j$。把它代入离散残差得到

$$
\begin{aligned}
\delta r &= \frac{I-rr^T}{\|p\|}\,N_j\,\delta q_j,\\
\delta\theta_\mathrm{qp} &= 2E(r)\delta r,\\
\delta\kappa &= 2E(\delta r)a+2E(r)N'_j\delta q_j.
\end{aligned}
$$

现有弹性切线与连续旋转场公式 $\delta\theta_\mathrm{qp}=N_j\delta\theta_j$、$\delta\kappa=(N'_j I-N_j[\kappa]_\times)\delta\theta_j$ 一致。这里 $[x]_\times y=x\times y$。当节点旋转不同，$\delta\theta_\mathrm{qp}$ 的精确映射含有 $E(r)E(q_j)^T/\|p\|$，一般随列节点 $j$ 变化。即使范数偏离 1 很小，这个节点相关因子仍可产生明显误差。积分器的左 Jacobian 将旋转向量增量映射到节点空间转角。积分点的映射是此后的另一层链式求导。 [Eigen 弹性切线](../../src/system/beam_kernels.cpp#L306-L332) · 上游弹性块计算：kynema-fmb `be5bd1b` `src/system/beams/calculate_quadrature_point_stiffness_values.hpp` L99–L119 · 上游列节点切线后乘：kynema-fmb `be5bd1b` `src/system/beams/calculate_system_matrix.hpp` L49–L58

```mermaid
flowchart LR
    accTitle: 梁单元转动线性化路径
    accDescr: 节点空间转角通过节点四元数及归一化插值影响积分点转角和曲率，二者共同影响单元残差。
    node_increment["节点空间转角"] --> node_quaternion["节点四元数微分"]
    node_quaternion --> quadrature_angle["积分点转角微分"]
    node_quaternion --> quadrature_curvature["积分点曲率微分"]
    quadrature_angle --> residual["单元残差微分"]
    quadrature_curvature --> residual
```

四节点曲梁的中心差分对照使用非零位移和各向异性截面，关闭材料阻尼、速度、加速度和重力。以下数字是装配后转动列的相对 Frobenius 误差。转角幅值参数乘以各节点的固定转动向量，表中幅值对应本算例的输入尺度。

| 节点转动 | 幅值参数 | 现有切线 | 只改为精确的积分点转角映射 | 使用完整离散链 |
|---|---:|---:|---:|---:|
| 相同 | 0.1 rad | $6.04\times10^{-11}$ | $6.04\times10^{-11}$ | $6.04\times10^{-11}$ |
| 不同 | 0.1 rad | $1.76\times10^{-2}$ | $1.10\times10^{-4}$ | $7.12\times10^{-11}$ |
| 不同 | 0.5 rad | $8.33\times10^{-2}$ | $5.83\times10^{-4}$ | $7.54\times10^{-11}$ |

在 0.1 rad 的非均匀试验中，保留节点相关的四元数微分并将归一化的微分替换成恒等映射，误差为 $2.40\times10^{-4}$。这个消融结果把主误差定位到积分点转角映射，也测出了归一化微分及曲率微分各自的贡献。把残差中的 $a$ 换成归一化四元数的空间导数会改变离散模型，需要独立验证。

## 材料阻尼的两个力矩切线错误

令 $S=[x'_0+u']_\times$，$f_d=(D\dot\varepsilon_6)_{1:3}$ 为阻尼截面力。两份实现的阻尼体力矩均为 $m_d=S^Tf_d$。因此

$$
\delta m_d
= -[\delta u']_\times f_d+S^T\delta f_d
= [f_d]_\times\,\delta u'+S^T\delta f_d.
$$

| 切线块 | 对实际残差求导 | 当前实现 |
|---|---|---|
| `P_D2_21`，阻尼力矩对平移梯度 | $+[f_d]_\times$ | Eigen 和上游都写成 $-[f_d]_\times$。 [Eigen](../../src/system/beam_kernels.cpp#L399-L405) · 上游：kynema-fmb `be5bd1b` `src/system/beams/calculate_P_D2.hpp` L57–L62 |
| `K_D2_22`，阻尼力矩对截面转角 | $S^T K_{D1,12}$ | Eigen 和上游都直接存入 $K_{D1,12}$，随后按原值积分。上游理论文档已写出 $S^T$。 [Eigen](../../src/system/beam_kernels.cpp#L407-L410) · 上游实现：kynema-fmb `be5bd1b` `src/system/beams/calculate_K_D2.hpp` L93–L99 · 上游装配：kynema-fmb `be5bd1b` `src/system/beams/integrate_stiffness_matrix.hpp` L89–L100 · 上游理论：kynema-fmb `be5bd1b` `docs/sphinx/theory/gebt.rst` L444–L459 |

探针计算启用材料阻尼前后的导数差值，固定节点速度并只扰动构型。让所有节点使用相同的旋转可隔离上述两项。取各向同性的 $D$ 可以排除截面阻尼矩阵转动的影响。

| 阻尼截面矩阵 | 力矩行对平移列，原始 → 更正符号 | 力矩行对转动列，原始 → 补上力臂 |
|---|---:|---:|
| $D=15I_6$ | $2.00 \rightarrow 2.32\times10^{-10}$ | $0.258 \rightarrow 8.52\times10^{-11}$ |
| 各向异性 $D$ | $2.00 \rightarrow 3.74\times10^{-10}$ | $1.45 \rightarrow 5.71\times10^{-10}$ |

在相同试验中改用不同节点转角，补上力臂后转动列仍有约 1.85%–2.30% 的相对误差。使用上一节的完整离散链后，两种截面的该项误差均小于 $4.3\times10^{-10}$。表中误差分母是材料阻尼贡献形成的子块范数，百分比只描述这些子块。

## 偏心质量的两个转动切线项

令 $b=m\eta$ 为截面质量一阶矩，$a_u$ 为截面平动加速度，$g$ 为重力加速度。惯性与重力在残差中的力矩包含 $[b]_\times a_u-[b]_\times g$。对空间转角扰动有 $\delta b=-[b]_\times\delta\theta_\mathrm{qp}$，因此相应切线为 $[a_u]_\times[b]_\times-[g]_\times[b]_\times$。 [Eigen 残差](../../src/system/beam_kernels.cpp#L245-L272) · 上游惯性力矩：kynema-fmb `be5bd1b` `src/system/masses/calculate_inertial_force.hpp` L45–L52 · 上游重力力矩：kynema-fmb `be5bd1b` `src/system/masses/calculate_gravity_force.hpp` L15–L26

| 隔离项 | 源码归属 | 相对误差，原始 → 更正 |
|---|---|---:|
| $[a_u]_\times[b]_\times$ | Eigen 对第二个因子多做了一次转置，导致符号反转。上游 `GemmNN(M1, M2)` 的乘法方向正确。 [Eigen](../../src/system/beam_kernels.cpp#L348-L362) · 上游：kynema-fmb `be5bd1b` `src/system/masses/calculate_inertia_stiffness_matrix.hpp` L43–L55 | $2.00 \rightarrow 4.84\times10^{-8}$ |
| $-[g]_\times[b]_\times$ | 两份残差都含偏心重力力矩，两份转动切线都缺这个导数。上游独立计算重力，再用一组没有重力输入的参数构造惯性切线。 [Eigen](../../src/system/beam_kernels.cpp#L267-L272) · 上游积分点惯性项：kynema-fmb `be5bd1b` `src/system/beams/calculate_quadrature_point_inertial_values.hpp` L98–L125 | $1.00 \rightarrow 3.67\times10^{-9}$ |

两组试验分别只启用平动加速度或重力，使用相同节点转角并对基线差分。误差分母为对应力矩行、转动列的增量范数。

## 验证范围与 API 影响

探针用节点平移加法和四元数左乘做中心差分，固定节点速度与加速度。它验证的是 $\partial R_e/\partial(u,\theta)$ 构型子块。对含非均匀节点转动、各向异性材料阻尼、偏心惯性和重力的组合工况，直接对当前残差逐项求导后，差分步长 $10^{-4}$、$10^{-5}$、$10^{-6}$ 对应的相对误差为 $9.37\times10^{-10}$、$1.38\times10^{-11}$ 和 $1.08\times10^{-10}$。复现源文件位于会话临时目录 `/tmp/gebt-tangent-proof.GtgZNN/`，分别为 `tangent_proof.cpp` 和 `offset_moment_proof.cpp`。现有 [单元回归](../../tests/kernels.cpp#L126-L151) 的有限差分判据覆盖一个平移分量。

当时的 [API 设计](api_design.md#model-setup-and-structural-solve)（已归档）使用 libgebt 的 Eigen 求解器。积分点构型切线按实际离散残差求导，包含材料阻尼构型项、偏心惯性和重力项。独立和组合工况由 [Eigen 单元回归](../../tests/kernels.cpp) 对照中心差分。本文数据保留修补前基线和探针结果。上游源码仅作为公式对照。
