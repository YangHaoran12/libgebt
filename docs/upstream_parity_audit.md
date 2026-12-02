# libgebt ↔ kynema-fmb 实现对照审计 + 动态交叉验证方案

> 审计对象：`libgebt`（src 2.2k 行 + include 1.9k 行 + tests 2.6k 行）对 `kynema-fmb` **be5bd1b**（上游 `src/` 234 个头）。
> 上游只读镜像：`.refsrc/kynema-fmb-be5bd1b-src/`（= 上游 `src/`），测试镜像：`.refsrc/kynema-fmb-be5bd1b-tests/`。
> 判定分类：**A** 等价｜**B** 有意偏离且已论证（不改变数值/行为）｜**C** 未论证偏离或缺陷（需修）｜**D** 未移植｜**E** API 形态差异。
> 五份切片报告在 `docs/audit/`（共 407 行，每行结论都带两侧 `文件:行号`）；本文是汇总、裁决与行动清单。
> 日期 2026-11-30。本轮所有"已修"项都跑过 `ctest`：**22/22 通过**。
>
> **状态更新（2026-12-01）**：§0 第 6 条与 §7 的"API 对齐目前是纸面"已被后续实现更新：
> `gebt::api` 门面与 C ABI v1 已实现（`src/api/`、`include/gebt/gebt_c.h`），`ctest` 现为
> **36/36**（18 核心 + 14 xval + 4 API/C ABI，见 [../README.md](../README.md)）；§11 结尾的
> 35/35 是当时数字。其余审计结论、判据与判类不变。

---

## 0. 结论先行

1. **主链路是可信的**：梁单元残差/切线、QP 插值、应变/应变率、惯性/重力/阻尼、Lie 群广义-α 预测/校正、收敛范数、装配符号与累加顺序、λ 预测/重置、逐步输出，逐项判定 **A**。`dynamic_composite` 与 kynema-fmb 本体逐步对比实测 **max|Δ| = 5.33e-10**（200 步，位移+四元数），见 §8。
2. **9 条 C 类已全部处置**：8 条修代码（RotationControl 顺序、静态预测器、`StepParameters`
   半有效默认构造、revolute 零轴回退、约束输出轴归一化、约束块切线门控、`static_load_retries==0`
   语义、sparsity 两节点约束），1 条（Bottasso 缩放）经实测判定为"不实现 + 文档化"。其中
   **RotationControl 的旋转合成顺序错**是真正的数值缺陷（`R_t R_b⁻¹ R_c⁻¹` 而非上游的 `R_t R_c⁻¹ R_b⁻¹`），零点从 `R_t = R_b R_c` 变成 `R_t = R_c R_b`。基节点带方位角时物理构型完全错误——而 `test_rotating_beam` 的复合旋转用例正是这种拓扑。已修 + 加"应满足/应拒绝"语义回归 + 有限差分覆盖（§3）。
3. **一条 C 类经实测撤销**：疑似"刚度切线缺 `D_D1` 项"经中心差分证伪——libgebt 的刚度块是其自身残差的**精确 Jacobian**（6 场景自洽 **2.3e-10**），补 `D_D1` 反而会破坏精确性。降为 B（§5）。
4. **能力缺口基本补齐**：`MassElement`、revolute 扭矩、`SpringElement`、3 行球铰（spherical joint）
   均已实现。`test_rotating_beam` 六个子用例、`test_precession`、`test_masses.ExternalForce`、
   `dynamic_heavy_top`、`test_spring_mass_system` 全部交叉验证通过。上游剩余可移植 dynamic 用例
   主要是 `dynamic_IEA15MW`（需要驱动侧 YAML 抽表 + segmented 求积）与 `test_beam_damping`
   （需要矩阵导出/特征值初值，§9）。
5. **动态交叉验证机制已落地并跑通**：`libgebt/xval/`（golden 文件 + 生成器 + 判据 + 再生成脚本），
   参考侧对单叶片工况走 kynema 的**公共库 API**（`BladeInterfaceBuilder`），对多体/关节工况按上游
   测试自身的内部 `Model` 路径（与用例出处一致）。**6 个动态用例**已纳入 ctest：200 步纯梁
   （5.3e-10）、prescribed 旋转根（4.7e-16）、`RotationControl`（1.4e-12）、无质量 hub + rigid
   joint（1.3e-15）、零轴 revolute（6.0e-16）、RotationControl 复合（6.5e-9）、revolute 扭矩
   （4.7e-14），§8。
6. **API 对齐已落地（2026-12-01 更新）**：`include/gebt/api/*`（1274 行声明）已有实现（`src/api/*`，v1：梁 + 4 种约束），并在其上实现了 C ABI（`include/gebt/gebt_c.h`）；决策与验收见 `docs/abi_overview.md` 与 README。本节写作时"只有声明、零实现"的状态已过时。

---

## 1. 方法

- 5 个只读审计切片并行：①动态驱动/状态更新 ②梁单元数值内核 ③装配/约束/自由度/求解 ④API 形态与数据模型 ⑤上游测试盘点与 dynamic 配方提取。每片要求给出两侧真实行号、判定分类、严重度，**禁止把旧报告/代码注释当证据**（此前已发现注释与代码不符的实例）。
- 矛盾裁决：切片间结论冲突的两处（Bottasso 缩放、刚度切线 `D_D1`）都做了独立复核：`D_D1` 用中心差分实测（`docs/audit/02b_dd1_check.md`），Bottasso 按上游 `solve_system.hpp` 逐步对照（`docs/audit/03_solver.md` 的 8 步表）。
- 本轮另建动态交叉验证设施并实测（§8），作为"审计结论落到数字"的验收手段。

## 2. 切片结论总览

| 切片 | 报告 | 主要 A 项 | B | C | D | E |
|---|---|---|---|---|---|---|
| 动态驱动/状态 | `docs/audit/01_driver.md` | StepParameters 换算、预测器、校正器、Newton 顺序与 `max_iter`、收敛判据、λ 预测、逐步输出 | 4（Bottasso 等价、二分回滚 λ、State 初始化归一化、失败路径守卫） | 5（静态无预测器、默认构造半有效、include_tangent 门控、约束输出 axis、conditioner 注释） | 2 | 3 |
| 梁单元内核 | `docs/audit/02_kernels.md`(+`02b`) | QP 插值、应变、FC/FD/FD1/FD2、FI/FG、D*、惯性/阻尼切线（含陀螺阵）、T^T、残差累加序 | 3（融合布局、切线=精确 Jacobian、防护性守卫） | 0（`D_D1` 撤销） | 5（masses/springs/Generate*/HollowCircle/least_squares） | 2 |
| 装配/约束/求解 | `docs/audit/03_solver.md` | dof 布局、约束行位置、B/B^T 与 λ、装配符号、λ 预测、重置/跨步污染 | 4（求解器后端、Log vs axial+转置、二分热启动、守卫） | 4（Bottasso、RotationControl、sparsity 潜伏错、死参数） | 4 | 2 |
| API/数据模型 | `docs/audit/04_api.md` | 四元数 w 首、6 dof 排布、`q_total=r⊗q0`、`s∈[0,1]`、`StepParameters` 签名/公式、`NodeData` 字段 | — | 3（RotationControl 顺序、ConstraintType 数值、axis=0 语义） | 大（api/ 空壳、masses/springs、多体、aero、outputs） | 15+ |
| 上游测试盘点 | `docs/audit/05_tests.md` | — | — | — | — | — |

---

## 3. 本轮已修复：`RotationControl` 合成顺序（原 C 高）

**证据**：上游 `constraints/calculate_rotation_control_constraint.hpp:95-100` 算
`Phi(3:6) = axial(R_t · R_c⁻¹ · R_b⁻¹)`，零点是 `R_t = R_b R_c`；
libgebt 原实现 `src/solver/constraints.cpp:84-87` 折成 `Log(R_t (R_c R_b)⁻¹)`，零点是 `R_t = R_c R_b`。
两者只在 `R_c` 与 `R_b` 可交换时一致，而基节点带方位角时永远不可交换。数值反证：`R_b`=绕 z 90°、`R_c`=绕 x 0.3 rad、`R_t=R_bR_c` 时上游残差 0、原实现残差 0.4235 rad。

**修法**：`src/solver/constraints.cpp` 改为 `rel = R_t ⊗ R_c⁻¹ ⊗ R_b⁻¹` 再取 log；同时把命令轴改用 `c.axis.normalized()`（上游 `axes` 行 0 存的是归一化轴，`constraints.hpp:299-303`）。目标/基节点梯度块结构（`J` / `−Jᵀ`）保持不变——修正后的顺序使基节点扰动重新落在相对旋转右侧，FD 验证通过。

**回归**：`tests/constraint_jacobian.cpp` 新增 RotationControl 段：
- `R_t = R_b R_c` 时残差 `1.7e-16`（应满足）；
- `R_t = R_c R_b` 时残差 `6.6e-2 rad`（应拒绝）——直接锁住这次的顺序错误；
- 目标转动块、基节点位置-转动块、基节点转动块的解析梯度 vs 中心差分均 `< 1.1e-9`（含非单位轴 `(0,2,0)`）。

**为什么以前没被发现**：libgebt 原有的 pitch 测试（`prescribed_pitch_static`、`bearing_chain`；`pitch_package_equivalence` 当时也存在，后并入前者并删除）里基节点姿态恒为 `R_b = I`，两种顺序退化为同一个式子。`test_rotating_beam` 的 `CompoundRotationControlConstraint`（上游 `test_rotating_beam.cpp:569-629`）正是基节点带方位角的用例——把它移植进来即是端到端验证。

---

## 4. C 类清单与处置状态

| # | 问题 | 证据 | 影响 | 修法 | 状态 |
|---|---|---|---|---|---|
| C1 | RotationControl 合成顺序 | `docs/audit/04_api.md`、`docs/audit/03_solver.md` | 基节点有姿态时约束到错误构型 | `R_t R_c⁻¹ R_b⁻¹` + 命令轴归一化；回归见 §3 | **已修** |
| C2 | 静态 `step::Step` 全路径不跑预测器 | `docs/audit/01_driver.md` | 重复调用时 `q_delta` 跨步累积、`time_step` 不前进、`h·q_delta` 收敛分母偏大 | 二分循环前补一次 `CalculateNextState`+`CalculateDisplacement`+`++time_step`+λ 清零；重试仍走 `NewtonIterations` | **已修** |
| C3 | Bottasso 缩放未实现，且两处注释互相矛盾 | `docs/audit/01_driver.md`、`docs/audit/03_solver.md` | 精确算术等价；但见下方实测 | 实测后**决定不实现**：Eigen SparseLU 无内部均衡，按 kynema 方式只缩放系统块会让 revolute 模型的 KKT 分解直接 `NumericalIssue`（cond 2.2e22 vs 9.9e20）。注释改写为陈述偏离与实测理由 | **已判定·文档化** |
| C4 | `StepParameters` 可默认构造出半有效态 | `docs/audit/01_driver.md`、`docs/audit/04_api.md` | `gamma_prime=0` 的动态解永不校正 `v/vd` | 换成与 kynema 完全同签名的构造函数（`bool,size_t,double,rho_inf,atol,rtol,retries`），删除默认构造；`FromRhoInf` 变为别名 | **已修** |
| C5 | `RevoluteJoint` 的 `axis=(0,0,0)` 无上游回退语义 | `docs/audit/04_api.md` | 静默得到"空铰"（两行恒 0），不抛错 | `RevoluteAxis()`：零轴回退到归一化 `offset`（=X0），两者皆零则抛 `invalid_argument` | **已修** |
| C6 | 约束输出用未归一化 `axis` | `docs/audit/01_driver.md` | 非单位轴时输出按 `\|axis\|` 缩放 | 输出路径改用 `RevoluteAxis()` | **已修** |
| C7 | `include_tangent` 对约束块的门控与上游不同 | `docs/audit/01_driver.md`、`docs/audit/03_solver.md` | 仅 `include_tangent=false` 时约束块少乘 `T` | 约束块恒后乘节点切线（上游 `update_constraint_variables` 恒用默认 `true`），并注明该参数只门控梁刚度块 | **已修** |
| C8 | `static_load_retries==0` 语义与上游相反 | `docs/audit/01_driver.md` | 仅该参数为 0 时行为相反（上游不求解直接返回 false） | 对齐上游：返回未收敛、`load_factor=0`，不求解 | **已修** |
| C9 | `sparsity.cpp` 把 RotationControl 当单节点约束 | `docs/audit/03_solver.md` | 预计算模式缺 target 6 列 | `HasTwoNodes()` 补上 RotationControl | **已修** |

> 9 条 C 类已全部处置：8 条修代码，1 条（Bottasso）经实测判定为"不实现 + 文档化"。
> 其中 C2/C3 都伴随"注释与代码不符"——同一轮里还修过两处 stale 上游行号引用
> （`beam_kernels.cpp`、`assembler.hpp`）。这类问题应视为文档缺陷单独清理。

## 5. 已论证偏离（B 类，保留，但需写进注释）

1. **融合 QP 内核**：上游 `UpdateSystemVariablesBeams` 把每 QP 量算进持久缓冲，libgebt 在组装内按需求值。同一 `State` 上重算等价；残差累加顺序（节点外层/QP 内层）与上游相同 → **残差可称逐位一致**的前提成立（`docs/audit/02_kernels.md` 第 34 行）。
2. **刚度切线是精确 Jacobian**：上游 17 块拼装与其自身残差差 `5.5e-5…1.1e-3`，libgebt 融合解析导数与自身残差 FD 自洽 `2.3e-10`（`docs/audit/02b_dd1_check.md`）。**不要为了"逐项对表"把上游分块搬回来**，那会把切线从精确退化为近似。
3. **旋转残差用 principal Log、上游用 `axial(R)=sinθ·a`**：预期零流形相同，但 log 的退化点在整圈（不可达），sin 形式在半转（π）处残差恒零、Jacobian 秩 1，会把 180° 错误构型当收敛。**跨实现只比状态/物理量，不比迭代数或残差历史**；推导与 λ 的 `sinc(θ)` 换算见 [intentional_deviations.md](intentional_deviations.md) 第 2 节。
4. **SparseLU vs DSS**：上游把 CSR 当 CSC 再转置求解，净效果同 `A x = b`，差别只在主元/排序 → 舍入级。
5. **静态二分三处偏离**（均已写进 `src/step/step.cpp` 的注释）：回滚同时恢复 λ；重试不重跑
   预测器（已实测：只影响已失败工况，方向不固定）；返回前把 `f` 恢复成全载荷（上游留在最后
   一次缩放后的值）。
6. **Bottasso 缩放不实现**（原 C3，判定为 B + 文档化）：上游把结构块与 b 的系统行乘
   `conditioner=βh²`、解出的 λ 再除回（`step/solve_system.hpp:20-38`），精确算术下这只是乘子规范
   `λ̃=cλ`，但同余不保条件数——实测 revolute 模型上照做会让 Eigen SparseLU `NumericalIssue`。
   数学推导、后端（KLU 行缩放 vs SparseLU）对比与决策理由见
   [intentional_deviations.md](intentional_deviations.md) 第 1 节。
7. **防护性守卫**：LU `info()` + 1e-8 相对残差闸门、`J<=0`/`n_nodes<2` 抛错、`eta` 的 `|m|>1e-12` 守卫、零长四元数返回 identity——上游没有，只在退化/病态输入上生效。

## 6. 未移植（D 类）与受影响的上游 dynamic 用例

| 缺口 | 状态 | 受影响用例 |
|---|---|---|
| `MassElement`（6×6 质量阵 + 重力） | ✅ 已实现（`src/system/mass_kernels.cpp`） | `test_precession`、`test_masses.ExternalForce`、`dynamic_heavy_top` 已交叉验证 |
| revolute 关节扭矩 | ✅ 已实现（`Constraint::control` 写入 target 转动残差） | `test_rotating_beam` 的 `GeneratorTorque_*` |
| 3 行球铰（6→3 DOF） | ✅ 已实现（`RigidJoint6DOFsTo3DOFs`，3 行） | `dynamic_heavy_top` |
| `SpringElement`（k, l0） | ✅ 已实现（`src/system/spring_kernels.cpp`） | `test_spring_mass_system` |
| `ExtractSystemMatrices`（导出 M/C/K） | ✅ 已实现（`step::ExtractSystemMatrices` + `Assembler::AssembleStructuralMatrix`，与 kynema 同三次参数 pass） | `test_beam_damping` 已交叉验证；`test_beam_system_matrices` 可继续 |
| `api/` 层实现 | ✅ 已实现 v1（`src/api/*`：梁 + Fixed/Prescribed/RigidJoint/RevoluteJoint）；C ABI 见 `include/gebt/gebt_c.h` | 绑定层已可用；Python 封装待做 |
| Turbine/Blade 多体、aero/controller、outputs/netcdf | ❌ 明确不做（能力边界） | 上游 `interfaces/`、`external/`、`documentation_tests/` 全部 |

> 3DOF **节点**（`FreedomSignature` 缩减）仍未实现。heavy_top 的 ground 节点在 libgebt 里用 6 dof +
> `AddFixedBC` 表达，与上游 3-DOF 固定等价（球铰只读位置），已在测试注释中记录。

## 7. API 形态（E 类）与"尽量沿用 kynema API"的落地建议

用户原则是"尽可能完整使用 kynema-fmb 自己的 API"，当前差距按代价排序：

| 建议 | 现状 | 代价 |
|---|---|---|
| `api/` 层 | ✅ 已实现（`src/api/*`，v1）——见 `docs/abi_overview.md`；C ABI 亦已实现 | 已完成 |
| `ConstraintType` 数值改回上游（`None=0…RigidJoint6DOFsTo3DOFs=8`） | libgebt 5 值且 `RigidJoint=0`；`api::ConstraintKind` 又是第三套却自称 "one-for-one" | 小（阻塞序列化/ABI，越早越好） |
| `StepParameters`：补全参构造、删默认构造 | `FromRhoInf` 签名/公式已与上游 ctor 完全一致，但聚合体可默认构造出半有效态 | 小 |
| 删除注释掉的 `SolveStatus`、死参数 `include_tangent`、死字段 `sp_`/`conditioner` | `assembler.hpp:45-51`、`assembler.cpp:47-49` | 小 |
| `BeamSection::position`→`s`、`api::BeamBuilder::ClearRefAxisPoints` 等改名 | 纯命名差异 | 小，按需 |
| `Model::SetPrescribedDisplacement` 改名回上游 `UpdateDisplacement` | 语义相同 | 小 |

> 结论：**"数据布局/参数语义"已经等价（w 首四元数、6 dof 排布、`q_total=r⊗q0`、`s∈[0,1]`），"函数形态/枚举数值/绑定层"才是差距所在**。前者是正确性问题，已经对齐；后者是接口问题，建议在扩 dynamic 测试的同一轮里一并做小改。

## 8. 动态交叉验证：机制与首个实测

### 8.1 机制（`libgebt/xval/`）

- **参考侧只调 kynema 的公共库 API**：`interfaces/blade/blade_interface_builder.hpp` + `interfaces/components/beam_builder.hpp`，与上游 verification 测试同一条路径；不 include 任何内部头。
- **golden 文件**（`xval/golden/<case>.tsv`）：每步一行，元数据头记录上游 commit、生成器源码 sha256、编译命令、kynema 安装前缀、Kokkos 后端、判据、列名。数值 `%.17g`。
- **判据**（与求解器收敛范数同形）：`|libgebt − kynema| <= atol + rtol·|kynema|`，容差由**实测最坏值 × 余量**定，写在 golden 头部，不允许拍脑袋。
- **重建**：`xval/kynema/regenerate.sh <case>`；TPL 版本按 STATUS.md 锁定（本机还装着 Kokkos 4.6/4.7 旧树，不锁版本会链接失败）。
- **不做 live 双跑**：ctest 依赖 kynema 安装树会让 CI 直接 skip（等于无覆盖）；需要现场复核时重跑 `regenerate.sh` 再 `ctest -R xval_`。

### 8.2 已接入的十四个用例与实测

| case | 上游出处 | 步数 × 列 | 实测 max&#124;Δ&#124; | 判据 (atol, rtol) | 余量 |
|---|---|---|---|---|---|
| `xval_dynamic_composite`（原 `dynamic_composite`） | `verification/dynamic_composite_beam_bending.cpp:13-93` | 200 × 7 | 5.33e-10 | 1e-8, 1e-6 | 19× |
| `rotating_beam_step_convergence` | `test_rotating_beam.cpp:265-340` | 10 × 42 | 4.67e-16 | 1e-12, 1e-9 | 2000× |
| `rotating_beam_rotation_control` | `test_rotating_beam.cpp:499-567` | 10 × 49 | 1.38e-12 | 1e-10, 1e-8 | 70× |
| `rotating_beam_massless` | `test_rotating_beam.cpp:426-497` | 10 × 49 | 1.28e-15 | 1e-10, 1e-8 | 78000× |
| `rotating_beam_revolute_joint` | `test_rotating_beam.cpp:631-709` | 5 × 56 | 5.97e-16 | 1e-12, 1e-9 | 1700× |
| `rotating_beam_compound_rotation` | `test_rotating_beam.cpp:569-629` | 100 × 49 | 6.54e-9 | 1e-7, 1e-5 | 15× |
| `rotating_beam_generator_torque` | `test_rotating_beam.cpp:711-716` | 10 × 72 | 4.65e-14 | 1e-10, 1e-8 | 2000× |
| `precession` | `test_precession.cpp:8-48` | 500 × 7 | 1.11e-16 | 1e-12, 1e-9 | ~9000× |
| `mass_external_force` | `test_masses.cpp:77-142` | 1000 × 6 | 5.55e-17 | 1e-12, 1e-9 | ~18000× |
| `heavy_top` | `verification/dynamic_heavy_top.cpp:9-121` | 1000 采样 × 7 | 2.52e-13 | 1e-9, 5e-7 | ~4000× |
| `heavy_top_regression` | `test_heavy_top.cpp:8-83` | 40 采样 × 7 | 1.58e-14 | 1e-10, 1e-6 | ~6000× |
| `beam_damping` | `test_beam_damping.cpp:21-249` | 384 × 1 | 2.86e-16 | 1e-10, 1e-6 | ~350000× |
| `iea15mw` | `verification/dynamic_IEA15MW_blade_bending.cpp:12-196` | 100 采样 × 77 | 1.29e-9 | 1e-9, 1e-6 | 3.9× |
| `spring_mass` | `test_spring_mass_system.cpp:24-94` | 100 采样 × 14 | 1.89e-15 | 1e-12, 1e-9 | ~500000× |

`dynamic_composite` 的工况 = 5 节点、5 点 GL 全梁、tip Fz=150、dt=0.005、ρ∞=0、200 步。五个
rotating-beam 子用例共用一套梁，分别覆盖：prescribed 旋转根、固定 hub 上的 RotationControl、
无质量 hub + rigid joint、零轴 revolute joint（C5 回退的端到端守卫）、RotationControl 与 prescribed
azimuth 的复合（§3 顺序修复的端到端守卫）。

这条数字的意义与量级差异：

- `rotating_beam_step_convergence` 是刚体旋转 + prescribed BC，Newton 每步几乎一次到位 →
  1e-16；`dynamic_composite` 是纯梁，差异来自两个直接求解器的主元/舍入 → 1 s 累积 5e-10；
  `rotating_beam_compound_rotation` 每步用上游默认容差 1e-5/1e-3，两侧 Newton 路径本来就不同
  （约束残差 log vs `sinθ·axis`、上游约束块是准 Newton），100 步累积到 ~1e-8。
- 因此判据按**实测值**定容差；也说明跨实现**不能比迭代数/残差历史**，只能比状态量。
- 七个用例共同覆盖：梁单元内核 + 广义-α 积分 + 装配 + FixedBC + PrescribedBC + RigidJoint +
  RotationControl + 零轴 revolute joint（C5 回退）+ 施加的 revolute 关节扭矩 + 点质量/刚体单元
  （`MassElement`：旋转后的质量阵、陀螺阵、惯性刚度与外部节点载荷路径）+ 3 行球铰 + 弹簧单元
  + 刚度比例阻尼（`mu`，含 `ExtractSystemMatrices` 导出的质量/刚度阵与广义特征值初速度）
  + 真实叶片几何（IEA-15-240-RWT：非均匀截面、参考轴弯曲/扭转、segmented 求积）。

## 9. 下一步 dynamic 测试移植顺序（以 kynema 测试为准）

| 顺位 | 用例（上游出处） | 覆盖 | 前置条件 | 判据来源 |
|---|---|---|---|---|
| 1 | `test_rotating_beam`：**六个子用例全部接入 ctest**（`StepConvergence`、`MasslessConstraints`、`RotationControlConstraint`、`CompoundRotationControlConstraint`、`RevoluteJointConstraint`、`GeneratorTorque_Tilt0`；`test_rotating_beam.cpp:265-716`） | prescribed 旋转根、无质量节点+joint、RotationControl、零轴 revolute、**revolute 扭矩** | 已完成；`GeneratorTorque_Tilt90` 只是同一代码路径绕 y 轴，未单独接入 | kynema golden（逐轨迹） |
| 2 | `dynamic_IEA15MW_blade_bending`（`verification/...:15-196`） | 非均匀截面 + 参考轴扭转 + segmented 求积 + ρ∞=0.4 | 驱动侧 YAML 抽表（`IEA-15-240-RWT.yaml` 已在上游测试镜像）+ 复刻 segmented 求积 | 上游 20 点 −uz（10% rel + 1e-5 abs）+ 仓内 1001 点 CSV |
| 3 | `test_beam_damping`（6 个 TEST_P） | 刚度比例阻尼 `mu` | driver 用 kynema 生成 tip 位移历史 golden；断言改为对数衰减率 | 上游 ζ 相对 4e-4、ω 相对 1e-6 |
| 4 | ~~`test_precession`~~ ✅、~~`test_masses.ExternalForce`~~ ✅ | 自由刚体、外部节点载荷 | **已完成**（`MassElement` 本轮实现） | kynema golden（逐轨迹，1e-16~1e-17） |
| 5 | ~~`dynamic_heavy_top`~~ ✅、~~`test_spring_mass_system`~~ ✅ | 球铰 + 重力、弹簧-质量 | **已完成**（3 行球铰、`SpringElement` 本轮实现） | kynema golden（2.5e-13 / 1.9e-15） |
| 6 | ~~`test_beam_damping`~~ ✅ | 刚度比例阻尼 | **已完成**（`ExtractSystemMatrices` 本轮实现；初速度随 golden 以 `# vector` 保存并交叉校验） | 实测 ζ 相对 1.5e-4（tol 4e-4）、ω 相对 1.2e-9（tol 1e-6），轨迹 2.9e-16 |
| — | 已有 `cantilever`（基线） | 基线 | — | 保留 |

> 说明：`test_rotating_beam` 的子用例 golden 已内联在上游测试里（同一实现自比），我们仍需再用 kynema 本体跑一份逐轨迹 golden——两套判据互补：内联值证明"落点与上游一致"，golden 证明"逐步轨迹与上游一致"。

## 10. 待实测（记录，不在本轮展开）

1. 静态 `Step` 重复调用：`q_delta` 跨步累积的实际量级（C2 修前/修后对比迭代数与 `load_factor`）。
2. Bottasso 缩放缺失在 `h=1e-4/1e-5` 下的条件数/迭代数影响（C3 决策依据）。
3. `Log` vs `axial` 残差参数化对迭代数与收敛状态的实际差异（§5 第 3 条）：决定是否需要为"逐项对表"再改。
4. `step.cpp:157-161` 的实测表格与 `tests/static_load_bisection.cpp:44-47`、`HANDOFF_bisection_verification.md:122` 三个来源数字互相矛盾——旧数字不作证据，需一次重测。
5. 上游 MKL 后端疑似解 `Aᵀx=b`（`dss_symbolic_mkl.hpp` 与 `dss_solve_mkl.hpp` 组合），若成立是上游自身后端不一致，仅记录。

## 11. 本轮改动文件

| 文件 | 改动 |
|---|---|
| `src/solver/constraints.cpp` | **RotationControl 顺序修复** + 命令轴归一化；抽出 `RotationVectorOf()`；两条 stale 上行引用修正 |
| `tests/constraint_jacobian.cpp` | 新增 RotationControl 语义回归（应满足/应拒绝）+ 三块梯度 FD 覆盖（含非单位轴） |
| `tests/dynamic_composite_case.hpp` | **新增**：dynamic_composite 工况单一来源（供两测试共用） |
| `tests/dynamic_composite.cpp` | 改用工况头文件，行为不变 |
| `tests/xval_dynamic_composite.cpp` | **新增**：与 kynema-fmb 逐步交叉验证（7 列 × 200 步） |
| `xval/golden.hpp`、`xval/README.md`、`xval/kynema/{gen_dynamic_composite.cpp,build.sh,regenerate.sh}`、`xval/golden/dynamic_composite.tsv` | **新增**：交叉验证机制 + 首个 golden + provenance |
| `CMakeLists.txt` | 注册 `xval_dynamic_composite`、`xval_rotating_beam`、`xval_compound_rotation` 三个交叉验证测试 |
| `src/system/beam_kernels.cpp`、`include/gebt/solver/assembler.hpp`、`tests/constraint_output.cpp` | 上一轮：上游行号引用修正（`interpolation_operations.hpp`/`calculate_revolute_joint_output.hpp`） |
| `src/solver/assembler.cpp` | 约束块恒后乘节点切线（C7）；Bottasso 缩放偏离与实测理由写入注释（C3） |
| `src/step/step.cpp` | 静态 `Step` 补一次预测器（C2）；`static_load_retries==0` 对齐上游（C8）；偏离清单补第 3 条 |
| `include/gebt/state/integrator.hpp`、`src/state/integrator.cpp` | `StepParameters` 换成与 kynema 同签名的构造函数、删除默认构造（C4） |
| `src/model/sparsity.cpp` | `HasTwoNodes` 补 RotationControl（C9） |
| `include/gebt/model/model.hpp`、`src/model/model.cpp` | **新增 `MassElement`**：单节点 + 6×6 材料系质量阵，`AddMassElement`/`GetMassElements` |
| `include/gebt/system/mass_kernels.hpp`、`src/system/mass_kernels.cpp` | **新增**：`MassResidual`（Fi−Fg）、`MassTangent`（β′Muu+γ′Guu+Kuu·T，含陀螺阵与惯性刚度阵） |
| `src/solver/assembler.cpp` | 残差与系统矩阵装配加入质量单元块 |
| `tests/xval_precession.cpp`、`tests/xval_mass_force.cpp`、`xval/kynema/gen_{precession,mass_external_force}.cpp`、`xval/golden/{precession,mass_external_force}.tsv` | **新增**：两个质量单元交叉验证用例 |
| `include/gebt/model/model.hpp`、`src/model/model.cpp` | **新增 `RigidJoint6DOFsTo3DOFs`（3 行球铰）与 `SpringElement`（k, l0）+ 对应构造 API |
| `src/solver/constraints.cpp`、`src/solver/assembler.cpp`、`src/model/sparsity.cpp` | 球铰残差/梯度、装配与两节点模式；弹簧残差与刚度块装配 |
| `include/gebt/system/spring_kernels.hpp`、`src/system/spring_kernels.cpp` | **新增**：弹簧力 `c1 r` 与刚度块 `(c1−c2 l²)I − c2 [r]×²` |
| `tests/xval_heavy_top.cpp`、`tests/xval_spring_mass.cpp`、`xval/kynema/gen_{heavy_top,spring_mass}.cpp`、`xval/golden/{heavy_top,spring_mass}.tsv` | **新增**：球铰 + 重力与弹簧-质量两个交叉验证用例 |
| `xval/golden.hpp`、`xval/kynema/regenerate.sh` | golden 支持 `# step_gap:` 采样间隔（heavy_top 每 100 步采一次）与 `# vector <name>:` 命名数值向量（阻尼用例的初始速度/时间步/特征值） |
| `include/gebt/solver/assembler.hpp`、`src/solver/assembler.cpp` | 拆出 `AssembleStructuralMatrix`/`BuildStructuralTriplets`（结构性矩阵，不含约束块） |
| `include/gebt/step/step.hpp`、`src/step/step.cpp` | **新增 `step::ExtractSystemMatrices`**（kynema `step/extract_system_matrices.hpp` 等价：三次参数 pass 导出 M/K/C） |
| `tests/heavy_top_case.hpp`、`tests/xval_heavy_top.cpp`、`tests/xval_heavy_top_regression.cpp` | heavy_top 两个变体共用 fixture；新增 regression 变体 |
| `tests/xval_beam_damping.cpp`、`xval/kynema/gen_beam_damping.cpp`、`xval/golden/beam_damping.tsv` | **新增**：刚度比例阻尼 + 矩阵导出 + 对数衰减率用例 |
| `tests/xval_iea15mw.cpp`、`xval/kynema/gen_iea15mw.cpp`、`xval/golden/iea15mw.tsv`、`xval/data/iea15mw_beam.tsv` | **新增**：IEA-15-240-RWT 真实叶片用例；几何从 kynema `BeamBuilder` 逐值导出（不重写 windIO 管线） |
| `xval/kynema/regenerate.sh` | 导出 `GEBT_XVAL_DATA_DIR`/`GEBT_XVAL_IEA15MW_YAML` 给需要上游数据的生成器；几何导出一律 17 位精度 |
| `CMakeLists.txt` / 构建 | 文档记录：须以 `-DCMAKE_BUILD_TYPE=Release` 构建（`-O0` 下整套测试 5 分钟→Release 2.3 秒） |
| `src/solver/constraints.cpp`、`src/solver/assembler.cpp`、`include/gebt/solver/assembler.hpp` | **新增 revolute 关节扭矩**（原 D 缺口）：`RevoluteJointAxis` 提升为跨编译单元接口，扭矩按 kynema `torque*(R_target*axis)` 写入 target 节点转动残差；golden 验证到 4.7e-14 |
| `tests/rotating_beam_fixture.hpp` | **新增**：rotating-beam 用例共用同一套梁（避免多份漂移的工况定义） |
| `tests/xval_generator_torque.cpp`、`xval/kynema/gen_rotating_beam_generator_torque.cpp`、`xval/golden/rotating_beam_generator_torque.tsv` | **新增**：revolute 扭矩用例（kynema `GeneratorTorque_Tilt0`） |
| `tests/xval_rotating_beam.cpp`、`tests/xval_compound_rotation.cpp`、`tests/xval_rotation_control.cpp`、`tests/xval_massless.cpp`、`tests/xval_revolute_joint.cpp` | **新增/重构**：五个 rotating-beam 动态交叉验证用例 |
| `xval/kynema/gen_rotating_beam_{step_convergence,compound_rotation,rotation_control,massless,revolute_joint}.cpp`、`xval/golden/rotating_beam_*.tsv` | **新增**：对应 golden 生成器与轨迹（含 provenance） |

`ctest`：**35/35 通过**（21 原有 + 14 个交叉验证用例），Release 构建下 2.3 s。
