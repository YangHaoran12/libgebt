# 有意设计偏移（相对 kynema-fmb `be5bd1b`）

> 本文把两处**有意**偏离 kynema-fmb 的实现写成项目决策，而不是待修缺陷。两处都在**表示层**：精确解与物理量不变，
> 改变的只是数值条件、失败模式与迭代轨迹。分类背景见 [`upstream_parity_audit.md`](upstream_parity_audit.md) §5（B 类），
> 逐步对照见 [`audit/03_solver.md`](audit/03_solver.md)。`文件:行号` 中上游路径相对 kynema-fmb `be5bd1b` 的 `src/`。

## 0. 记号

约束系统的 Newton 线性化（index-3 DAE 的 KKT 形式）为 $[K\ B^{\mathsf T};\,B\ 0]\,[\Delta q;\,\Delta\lambda]=[r;\,s]$，其中 $K=\partial R/\partial q$、$B=\partial\Phi/\partial q$，$q$ 是节点广义坐标（平动 + 相对转动四元数），$\Phi$ 是约束残差，$\lambda$ 是 Lagrange 乘子，$r$ 是结构残差，$s$ 是约束残差。广义-α 参数与 kynema 的 `conditioner` 为 $\beta'=(1-\alpha_m)/(h^2\beta(1-\alpha_f))=\Theta(h^{-2})$、$c\equiv\beta h^2$（`step/step_parameters.hpp:54`），本文统一记作 $c$。

装配出的 KKT 是**有意非对称**的（约束行乘节点切线 $BT$、节点行用原始 $B^{\mathsf T}$、$\lambda$ 项用原始梯度；`src/solver/assembler.cpp:108-162,241-256` 对齐上游 `constraints/calculate_constraint_residual_gradient.hpp:320-338`）。下文涉及谱/惯性的论证按**对称理想化**陈述；代数等价性对实际非对称矩阵仍逐项成立。

## 1. 偏移一：不实现 Bottasso 乘子缩放

### 1.1 kynema 的做法

上游按"结构块乘 $c$、解出后再除回 $c$"处理：梁块 `solver/contribute_beams_to_sparse_matrix.hpp:61-62`、质量块 `solver/contribute_masses_to_sparse_matrix.hpp:51`、弹簧块 `solver/contribute_springs_to_sparse_matrix.hpp:60`；$b$ 的系统行乘 $c$（`step/solve_system.hpp:20-23` → `solver/condition_system.hpp:16`），随后整体取负（`step/solve_system.hpp:25`）；约束块 $B/B^{\mathsf T}$ 与约束残差 $s$ 不缩放（逐步表：`docs/audit/03_solver.md:46-57`）；解出的乘子尾段再除 $c$（`step/solve_system.hpp:33-38` → `solver/condition_system.hpp:30`）。

### 1.2 数学：这是乘子规范的等价变换

缩放后实际求解的是

$$
\begin{bmatrix} cK & B^{\mathsf T}\\ B & 0 \end{bmatrix}
\begin{bmatrix} \Delta q'\\ \Delta\lambda' \end{bmatrix}
=\begin{bmatrix} c\,r\\ s \end{bmatrix}.
$$

第二行原封不动：$B\Delta q'=s\Rightarrow\Delta q'=\Delta q$；第一行除 $c$ 得 $K\Delta q+B^{\mathsf T}(\Delta\lambda'/c)=r$，即 $\Delta\lambda'=c\,\Delta\lambda$。所以**精确算术下 $\Delta q$ 完全不变，$\Delta\lambda$ 只差 $c$ 倍**，上游随后除回正好还原——最终进入状态更新的 $\lambda$ 与未缩放时相同。

等价地，这只是**乘子规范** $\tilde\lambda=c\lambda$ 的选择：矩阵形式 $\tilde A=DAE$，$D=\operatorname{diag}(cI,I)$、$E=\operatorname{diag}(I,c^{-1}I)$，变量映射 $\tilde x=E^{-1}x$，右端 $Db$（$x=[\Delta q;\Delta\lambda]$）。对对称 KKT 它还是**同余** $\tilde A=T^{\mathsf T}AT$，$T=\operatorname{diag}(\sqrt c\,I,c^{-1/2}I)$，此时右端 $T^{\mathsf T}b=(1/\sqrt c)\,[cr;s]$ 与缩放后的右端只差全局因子 $\sqrt c$，不影响解。同余保惯性/秩，所以**可解性结构不变**；但同余与对角等价都**不保奇异值**，$\kappa$ 不是这类变换的不变量。

### 1.3 为什么数值行为会变：两支奇异值反向移动

取一维约化 $K=kI$、约束耦合强度 $b$（$m$ 个耦合对，其余结构模态 $B$ 看不见），对称 KKT 的本征值为

$$
\lambda_\pm=\frac{k\pm\sqrt{k^2+4b^2}}{2},\qquad
|\lambda_-|=\frac{2b^2}{\sqrt{k^2+4b^2}+k}\ \xrightarrow{\ k\gg b\ }\ \frac{b^2}{k},
$$

以及未被约束的结构模态 $k$。即**结构支** $\sim k$、**约束支（Schur 补）** $\sim b^2/k$；把 $k$ 换成 $ck$ 时两支分别乘 $c$ 与 $1/c$，**走向相反**。$\kappa=\sigma_{\max}/\sigma_{\min}$ 由哪一支主导 $\sigma_{\min}$ 决定，因此对 $c$（也就是对 $h$）**没有单调性定理**。

动态情形正是这个结构：$K=\beta'M+K_s$、$\beta'M=\Theta(h^{-2})$，于是 $cK=\frac{1-\alpha_m}{1-\alpha_f}M+\beta h^2K_s$：$c$ 恰好抵消质量项的 $1/h^2$，把刚度项压成 $\beta h^2K_s$。这是 Bottasso 缩放想要的，但它同时意味着弱约束结构模态的奇异值 $\sim cK_{\text{weak}}$ 可能掉到约束支以下，$\kappa$ 便随 $1/c$ 恶化。所以"缩放更好还是更差"必须逐模型实测，不能先验断言（$h\to0$ 的系统扫描仍列在 `docs/upstream_parity_audit.md` §10 待办）。

### 1.4 后端事实与实测

kynema 用 KLU：`solver/linear_solver/dss_handle_klu.hpp:16-19` 只覆盖 `Common.ordering`，`Common.scale` 留在 KLU 默认值（SuiteSparse 7.8.3 为 `scale=2`，最大范数行缩放）。即上游矩阵在分解前会被 KLU 再均衡一次，且 KLU 用阈值偏主元；缩放因子改变的是均衡之前的行/列权重与右端量级。libgebt 用 `Eigen::SparseLU`（`src/solver/assembler.cpp:320-336`），**无内部均衡、无迭代改进**，看到的就是装配出来的矩阵。

实测（记录在 `src/solver/assembler.cpp:297-313`）：取 `tests/revolute_joint.cpp:25-38` 的 47 自由度模型（36 系统 dof + 6 FixedBC + 5 revolute 行），照搬上游缩放后 `SparseLU::info()==NumericalIssue`；未缩放解出 $|Ax-b|=1.1\times10^{-12}$；同一 47×47 矩阵的稠密 SVD 条件数为 $2.2\times10^{22}$（缩放）对 $9.9\times10^{20}$（未缩放）。在这一个真实模型上，缩放把条件数推向坏的方向并把"能解"变成"解不了"。这与 1.2 的精确等价不矛盾：等价只保证解相同，不保证分解过程相同。

### 1.5 我们的决定与理由

不实现。`AssembleSystemMatrix` 不乘任何因子（`src/solver/assembler.cpp:284`）；`Solve` 只做取负、分解、求解（`:314-336`）；`StepParameters::conditioner` 仍按上游公式产生（`include/gebt/state/integrator.hpp:23,48`），以便签名与公式逐项一致，但不参与求解。理由：(a) 精确等价意味着对结果零收益；(b) 在 Eigen-only 后端的实测模型上由可解变不可解；(c) 失败按模型出现，一旦出现就是求解器层的假失败，诊断成本高；(d) 写成"乘子规范偏离"而不是"缺功能"，审计可复核。

**何时重议**：若要求公式级完全对齐，必须**同时**做两件事——实现缩放（结构块 + 系统行 $b$ + 乘子增量除回 $c$），并给后端加均衡（自行对 SparseLU 做行列缩放，或换 KLU/SuperLU 等带均衡的求解器）。只做前者在当前 Eigen 后端上不安全；验收至少覆盖 `tests/revolute_joint.cpp` 与 `ctest -R xval_`。

### 1.6 对使用者的影响

$\lambda$ **不需要换算**：kynema 解完除回 $c$，两侧最终使用的乘子是同一规范，差异只在舍入与迭代路径。可与 kynema 对比状态、物理反力、能量、`converged`、`load_factor`；不要比迭代数、残差历史、分解是否 `NumericalIssue`。若同一模型在 libgebt 报 `Solve` 失败而 kynema 能跑：先查条件数与本偏移，再怀疑物理。

## 2. 偏移二：约束旋转残差取 principal log，而非 $\sin\theta\cdot a$

### 2.1 kynema 的做法

刚性关节、固定、预给、rotation-control 四类约束的旋转行都取相对旋转矩阵的轴向向量：刚性关节 `constraints/calculate_rigid_joint_constraint.hpp:71-77`（$\Phi_{3:6}=\mathrm{axial}(R_tR_b^{-1})$）、固定 BC `constraints/calculate_fixed_bc_constraint.hpp:67-71`、预给 BC `constraints/calculate_prescribed_bc_constraint.hpp:68-72`、rotation control `constraints/calculate_rotation_control_constraint.hpp:97-103`（$\Phi_{3:6}=\mathrm{axial}(R_tR_c^{-1}R_b^{-1})$）。`axial(A)=\tfrac12[A_{32}-A_{23},A_{13}-A_{31},A_{21}-A_{12}]`（`math/matrix_operations.hpp:44-49`），梯度块用 `AX(A)=\tfrac12(\operatorname{tr}A\,I-A)`（`:17-31`），目标节点取转置、基节点取负（`calculate_rigid_joint_constraint.hpp:89-93,105-109`）；这一对相对其自身残差是转置的（准 Newton），见 `docs/upstream_parity_audit.md` §5 第 3 条。

libgebt 改用相对旋转的 principal log：`RotationVectorOf`（`src/solver/constraints.cpp:25-34`）、`RotationResidual`（`:36-39`）、`RotationGradient`（`:41-48`），用于 FixedBC/PrescribedBC（`:82`）、RotationControl（`:115`）、RigidJoint（`:131`），梯度块在 `:85,117-122,133-139`。位置行两侧公式相同，下面只讨论旋转行。

### 2.2 数学关系、零点集与奇异点

对 $R=\exp(\theta[a]_\times)$、$\theta\in(0,\pi)$：

$$
\mathrm{Log}(R)=\theta a,\qquad
\mathrm{axial}(R)=\tfrac12(R-R^{\mathsf T})^\vee=\sin\theta\,a
=\operatorname{sinc}\theta\;\mathrm{Log}(R),\qquad
\operatorname{sinc}\theta\equiv\frac{\sin\theta}{\theta}.
$$

两条残差是**同一相对旋转的两种归一化**：在 $\Phi=0$ 的邻域相差一个趋近 1 的正标量因子，预期零流形（相对旋转 = 目标相对旋转）相同；差别在**零点集**与**导数退化点**：

- $\mathrm{Log}$ 的零点：$\theta\in2\pi\mathbb Z$，即 $R=I$。$\mathrm{axial}$ 的零点：$\sin\theta=0$，即 $\theta\in\pi\mathbb Z$：$R=I$ **或任意 180° 旋转**（$R=2aa^{\mathsf T}-I$ 对称，反对称部分为零）。
- 半转处的 sin 形式 Jacobian：$AX(2aa^{\mathsf T}-I)=-aa^{\mathsf T}$，**秩 1，本征值 $\{-1,0,0\}$**；三个旋转误差方向中有两个不可见，而残差已经为 0 ⇒ Newton 无方向可修、也会报收敛：**静默接受 180° 错误构型**（伪解）。在 fixed/prescribed BC 下等于允许节点绕任意轴翻半转。
- log 的 Jacobian（右 Jacobian 之逆，`src/solver/constraints.cpp:41-48`）为 $J_r^{-1}(\phi)=I+\tfrac12[\phi]_\times+(1-\tfrac{\theta}{2}\cot\tfrac{\theta}{2})[\phi]_\times^2/\theta^2$，在半转处 $\operatorname{eig}J_r^{-1}(\pi a)=\{1,\pm\mathrm{i}\pi/2\}$ ⇒ **非奇异**。
- 但 $\exp$ 在 $\|\phi\|=2\pi$ 才失去局部可逆性（$J_r^{-1}$ 发散）。principal log 的值域是 $\|\phi\|\le\pi$：`RotationVectorOf` 先把四元数符号归到 $w\ge0$，再取 $\theta=2\arctan_2(\|v\|,|w|)\le\pi$（`src/solver/constraints.cpp:25-34`），所以 **$2\pi$ 奇点在实际迭代范围内不可达**。可达到的只有 $\theta=\pi$ 的**分支切割**：$\phi$ 从 $+\pi a$ 跳到 $-\pi a$，值不连续但 Jacobian 非奇异；残差在那里是 $\pm\pi a\neq0$，Newton 必须把它推走，不会把半转当解。**设计意图就是把奇点从"半转（可达）"挪到"整圈（不可达）"。**

### 2.3 Newton 行为与失败模式

$J_{\sin}=\operatorname{sinc}\theta\,J_{\log}+\Phi_{\log}\nabla\!\operatorname{sinc}(\theta)^{\mathsf T}$（最后一项是沿 $\Phi_{\log}$ 的秩 1 修正）。根邻域 $\operatorname{sinc}\to1$、$\nabla\!\operatorname{sinc}\to0$，若两侧都用自身残差的精确 Jacobian，二者二次收敛到同一根；迭代序列与有限容差停点不同（步长差 sinc 因子、秩 1 项，且上游旋转块是准 Newton）。失败模式才是设计差异的核心：接近半转时 sin 形式残差趋 0、Jacobian 降秩 ⇒ 报收敛；log 形式残差趋 $\pm\pi a$（非零、有界）、Jacobian 满秩 ⇒ 要么跨过去，要么以不收敛显式失败。

回归：`tests/constraint_jacobian.cpp:183-191` 在 $\theta=\pi-10^{-3}$ 与 $\pi$、两个符号下要求 `converged` 且到 demand 的四元数距离 $<10^{-9}$（"PrescribedBC near or at half turn"）。这条用例正是为锁住 log 在半转处的语义而写的：若换回 $\sin\theta\cdot a$，$\theta=\pi$ 时初始 $r=I$ 的残差恒为 0，首步就"收敛"到 $I$，而误差检查为 $\pi$，立即失败。

### 2.4 乘子与物理反力

约束函数整体乘常数 $\alpha$（$\tilde\Phi=\alpha\Phi$）时，为给出同一节点广义力 $B^{\mathsf T}\lambda$ 有 $\tilde\lambda=\lambda/\alpha$。这里 $\Phi_{\sin}=\operatorname{sinc}\theta\,\Phi_{\log}$，忽略 $\nabla\!\operatorname{sinc}$ 项即 $\lambda_{\sin}\approx\lambda_{\log}/\operatorname{sinc}\theta$。在严格解上 $\theta\to0$、$\operatorname{sinc}\to1$，两侧乘子相同（同一物理反力）；但在有限容差停点与逐迭代的 $\lambda$ 历史中，两侧差一个 $\operatorname{sinc}(\theta)$ 因子、还叠加迭代路径差异，所以**直接比较 $\lambda$ 没有意义**。要比就比物理反力（节点广义力 $B^{\mathsf T}\lambda$，或约束输出接口给出的关节反力），或先按 $\operatorname{sinc}(\theta)$ 换算、并且只当量级检查。

### 2.5 我们的决定与理由

保留 principal log，不改回。理由：(a) 预期零流形不变，精确解与物理反力不变；(b) 退化点从半转（物理可达，且 prescribed / rotation-control 用例会主动穿过）挪到整圈（principal 值域不可达）；(c) 把"静默假收敛"换成"必须迭代或显式不收敛"；(d) `RotationGradient` 是自身残差的精确 Jacobian，Newton 不是准 Newton，块梯度已用有限差分核对（`docs/upstream_parity_audit.md` §3：三块 FD $<1.1\times10^{-9}$）。代价是跨实现的逐步轨迹不同：`docs/upstream_parity_audit.md` §8.2 中 `rotating_beam_compound_rotation` 累积到 $6.5\times10^{-9}$（其余状态类用例 $10^{-12}\sim10^{-16}$），审计归因于 log vs $\sin\theta\cdot a$ 与上游约束块的准 Newton；判据按实测定容差后 golden 仍通过。若确需公式级对照，建议加编译期开关的**参考实现**专供生成对照残差，默认仍走 log。

### 2.6 对使用者的影响

状态（$q,v,vd$）、物理反力、能量、收敛状态可与 kynema 对比，**迭代数/残差历史不可比**；$\lambda$ 只在严格解上可直接比，其余情况按 $\operatorname{sinc}(\theta)$ 换算或改比物理反力。若 kynema 在半转附近给出 "satisfied" 而 libgebt 继续迭代，这是本偏移的预期行为，不是回归。

## 3. 与 kynema 对比的实践规则

1. **比**：状态量（$q,v,vd$ 或 `u`/`r`）、物理反力/约束输出、能量与功率、`converged`、`load_factor`；这些都是表示无关量（xval 判据 `|libgebt−kynema| <= atol + rtol*|kynema|` 即按此定容差）。
2. **不比**：迭代数、残差范数与残差历史、$\kappa$、主元/分解状态、$\lambda$ 轨迹——两处偏移都改变这些，且 kynema 的约束块本身是准 Newton。
3. **λ**：偏移一只改内部表示、解完还原，无换算；偏移二在非收敛点差 $\operatorname{sinc}(\theta)$ 因子。因此只比收敛后的物理反力，不把 $\lambda$ 逐点对齐。
4. **公式级完全对齐**：Bottasso 可做成可选项（须同时解决后端均衡，见 1.5）；旋转坐标卡不建议改回（会重新引入 $\pi$ 伪解）。

## 4. 证据索引

| 主题 | 上游 | libgebt |
|---|---|---|
| $c=\beta h^2$、结构块/右端乘 $c$、$\lambda$ 除回 | `step/step_parameters.hpp:54`、`solver/contribute_beams_to_sparse_matrix.hpp:61-62`、`step/solve_system.hpp:20-38`、`solver/condition_system.hpp:16,30` | `src/solver/assembler.cpp:284,297-313`、`include/gebt/state/integrator.hpp:23,48` |
| 缩放实测（47×47、`NumericalIssue`、$2.2\times10^{22}$ vs $9.9\times10^{20}$） | `solver/linear_solver/dss_handle_klu.hpp:16-19`（KLU 默认行缩放） | `src/solver/assembler.cpp:297-336`、`tests/revolute_joint.cpp:25-38` |
| $\mathrm{axial}$ vs $\mathrm{Log}$ 旋转残差 | `constraints/calculate_rigid_joint_constraint.hpp:71-77`、`calculate_fixed_bc_constraint.hpp:67-71`、`calculate_prescribed_bc_constraint.hpp:68-72`、`calculate_rotation_control_constraint.hpp:97-103`、`math/matrix_operations.hpp:17-31,44-49` | `src/solver/constraints.cpp:25-48,82,115,131` |
| 半转回归 | — | `tests/constraint_jacobian.cpp:183-191` |
