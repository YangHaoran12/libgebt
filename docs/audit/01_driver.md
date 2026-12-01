> 状态（2026-12-01）：本文是 2026-11-30 审计快照；其中 C2（静态 Step 预测器）等 C 类已修复，
> 处置见 `docs/upstream_parity_audit.md` §4。

# 动态驱动与状态更新路径对照

## 结论摘要

- 动态路径的预测器、校正器、算法加速度、收敛范数与逐步输出与 kynema 公式、调用顺序逐项一致，主 Newton 循环判 A。[低]
- 未移植 masses/springs 元素及其 `UpdateSystemVariables` 分支，含刚体质量或弹簧的 kynema 动态模型（hub/nacelle、系泊）在 libgebt 中无法等价表达。[高]
- 静态 `step::Step` 整条路径一次 predictor 都不运行（不只是“重试时不重跑”），重复调用时 `q_delta` 跨步累积、`time_step` 不前进，会改变切线算子与收敛分母。[中]
- `StepParameters` 在 libgebt 可默认构造且 `gamma_prime/beta_prime/conditioner` 默认 0，默认构造的动态解不更新 `v/vd`；kynema 只有 rho_inf 构造函数，不存在这种半有效状态。[中]
- 两处约束相关偏差：约束矩阵的 `include_tangent` 门控与上游语义不同；约束输出用未归一化 `axis`。[低]
- Bottasso conditioner 缩放未复现（数学等价），但 `assembler.cpp:189-198` 注释虚报已实现，且 `step.cpp` 静态二分的注释数字与测试、交接文档互相矛盾。[低]
- 其余为 API 形态差异（State 字段布局、`StepResult` 取代 bool、`ExtractSystemMatrices` 缺失）与内部拆分（`ResetSolver`、`UpdateConstraintVariables` 折叠进组装）。[低]

## 对照表

| 主题 | libgebt | kynema-fmb | 判定 | 影响 | 建议 |
| --- | --- | --- | --- | --- | --- |
| StepParameters 换算 | `src/state/integrator.cpp:22-29`；默认值 `include/gebt/state/integrator.hpp:36-37`；结构体默认 `integrator.hpp:13-29` | `step/step_parameters.hpp:48-54`；构造默认 `:42-43`；include 标志 `:26-27` | A（低） | `alpha_m=(2ρ-1)/(ρ+1)`、`alpha_f=ρ/(ρ+1)`、`gamma=.5+alpha_f-alpha_m`、`beta=.25(gamma+.5)^2`、`gamma_prime`/`beta_prime` 的 `is_dynamic_solve` 门控、`conditioner=βh²` 逐项一致；静态时两 prime 为 0 一致 | 不改 |
| StepParameters 默认构造 | `include/gebt/state/integrator.hpp:13-29` 全部成员带默认值 | `step/step_parameters.hpp:12-28` 无默认构造，值只由 `:41-57` 产生 | E（中） | 默认构造得 `gamma_prime=beta_prime=conditioner=0`、`h=0.01` 的参数，动态解 v/vd 永不校正；当前调用点都用 `FromRhoInf`（`integrator.cpp:18`、tests 同） | 删默认构造或让默认值与 rho_inf 构造一致；代价：`FromRhoInf` 内部 `StepParameters p;` 需换私有构造 |
| 预测器 | `src/state/integrator.cpp:64-93`；调用 `src/step/step.cpp:121-124` | `step/predict_next_state.hpp:19-46`；`state/calculate_next_state.hpp:32-35`；`state/calculate_displacement.hpp:29-49` | A（低） | 快照→`vd=0`→`a`→`v`→`q_delta`→`q`→`time_step` 顺序与公式一致；`q_delta`（`disp=h*q_delta`）语义相同；动态下 `++time_step` 位置等价 | 不改 |
| 校正器 | `src/state/integrator.cpp:97-112`（动）、`115-128`（静） | `state/update_dynamic_prediction.hpp:36-43`+`step/update_state_prediction.hpp:33-70`；`state/update_static_prediction.hpp:31-36` | A（低） | `delta/h`、`gamma_prime`、`beta_prime` 一致，末尾重算 q 一致；节点 dof 取 `layout.active_dofs`（`src/model/model.cpp:179` 恒 6），与上游 `count_active_dofs` 等价 | 不改 |
| Newton 循环顺序与 max_iter | `src/step/step.cpp:66-98` | `step/step.hpp:56-85` | A（低） | 切线→残差→矩阵→解→err→状态→λ 顺序一致；两侧都在迭代前判 `iter>=max_iter` 返回 false，总迭代数同为 `max_iter`；err 都用更新前 `dx` 算（`step.cpp:86` vs `step.hpp:78`） | 不改 |
| UpdateSystemVariables 阶段 | 无独立阶段，融合在组装里按单元现算：`src/solver/assembler.cpp:72,129` | `step/step.hpp:64`；`step/update_system_variables.hpp:20-28`；`step/update_system_variables_beams.hpp:43-73` | A（低） | 上游把 qp 量算进持久缓冲供残差/矩阵共用；libgebt 在 `AssembleResidual`/`AssembleSystemMatrix` 内各自重算。`Beams` 只读、`Integrate*` 无跨迭代状态，同一 state 上重算等价 | 不改 |
| reset 时机 | λ 清零 `src/step/step.cpp:126`；b/A `src/solver/assembler.cpp:55,199-202` | `step/step.hpp:52`+`step/reset_constraints.hpp:13-14`；`step.hpp:60`+`step/reset_solver.hpp:13-14` | A（低） | λ 每 SolveStep 清一次；b 由 `std::fill`、A 由 triplet 整建，等价于 ResetSolver；`system_residual_terms` 在 libgebt 无持久缓冲 | 不改 |
| 约束变量/λ 预测 | 残差与矩阵各重算一次 `src/solver/assembler.cpp:88,150`；λ 更新 `step.cpp:96-97` | `step/step.hpp:70,84`；`step/update_constraint_variables.hpp:14-38`；`constraints/update_lambda_prediction.hpp:33-41` | A（低） | 同一 state 上算两次梯度确定性等价；λ 在状态更新之后累加，顺序相同 | 不改 |
| include_tangent 对约束块 | `src/solver/assembler.cpp:157` 用 `params.include_tangent`；残差侧参数 `assembler.cpp:47-48` 实际未使用 | `step/step.hpp:70` 调 `UpdateConstraintVariables` 用默认 true（`step/update_constraint_variables.hpp:14`），不看 `parameters.include_tangent` | C（低） | 仅 `include_tangent=false` 时约束块少乘 T；默认 true 时与上游一致 | 约束块恒用 tangent；删掉残差侧死参数 |
| include_stiffness | `src/system/beam_kernels.cpp:375,415-438` | `step/update_system_variables_beams.hpp:70-71`；`system/beams/calculate_system_matrix.hpp:53-59` | A（低） | 梁刚度块门控一致；上游弹簧矩阵另有门控（`step/assemble_system_matrix.hpp:49-58`），libgebt 无弹簧元素 | 随 masses/springs 项 |
| 收敛判据 | `src/step/step.cpp:20-48` | `step/calculate_convergence_error.hpp:24-53`；`solver/calculate_error_sum_squares.hpp:33-43,69-79` | A（低） | 分母 `atol+rtol|xi|`、系统行 `xi=h*q_delta`、约束行 `xi=lambda`、除以 `n_dofs`、开方逐项一致；`n_dofs`：`6*n_nodes+m`（`model.cpp:185,194-195`）vs `sum(active_dofs)+m`（`solver/solver.hpp:73-75`），因被引用节点均 AllComponents（`constraints/constraints.hpp:185-191`、`dof_management/assemble_node_freedom_allocation_table.hpp:106-120`）而相等 | 完全孤立节点才会差，见实测项 |
| Bottasso 缩放 | `src/solver/assembler.cpp:205-250`：只取负，A 不缩放，`conditioner` 从未使用 | `step/solve_system.hpp:20-38`；`solver/condition_system.hpp:16,30`；`solver/contribute_beams_to_sparse_matrix.hpp:62`；`copy_constraints_transpose_to_sparse_matrix.hpp:60-68` | B（低） | 上游令 `z=c·dλ` 并缩放系统行、解后除回，等价于 libgebt 解未缩放系统（两式相除即原方程）；只差舍入与条件数，不影响收敛解 | 保留；不必改回，但见下条注释 |
| assembler 注释与代码矛盾 | `src/solver/assembler.cpp:189-198` 声称乘 conditioner，`:199-202` 未乘，`:210-217` 又说不缩放 | `step/solve_system.hpp:20-38`（真正的缩放位置） | C（低） | 文档错误；“λ 带 `conditioner*h^2`”也不对（上游因子是 c，且 libgebt 未发生） | 改注释 |
| 线性求解失败 | `src/step/step.cpp:79-83`；`src/solver/assembler.cpp:228-239`（LU `info()` + 1e-8 相对残差闸门） | `step/solve_system.hpp:27-31` 不检查状态；`solver/linear_solver/dss_numeric_klu.hpp:12-31` 不检查 | B（低） | 只影响失败/病态路径，收敛解不变；1e-8 闸门在 κ(A) 很大时可能拒掉上游会继续的一步 | 见实测项 |
| 静态 Step：预测器 | `src/step/step.cpp:131-136,186-193`：静态→二分→`NewtonIterations`，全路径无 `CalculateNextState` | `step/step.hpp:167-204`：每次尝试 `SolveStep`（`:182`）→`PredictNextState`（`:51`） | C（中） | HANDOFF 偏离②（重试不再重跑 predictor）确实实现于 `step.cpp:193`；但代码更进一步：整条静态路径一次预测都不跑。单次全新 state 无影响（`q_delta=0`）；重复调用 `Step` 时 `q_delta` 从初始构型累积、`u_prev` 不更新，`psi=h*q_delta`（`integrator.cpp:142`）与收敛分母（`step.cpp:35`）偏大，`time_step` 也不前进；`step.cpp:190-192` 的“predictor 已跑过一次”在此路径为假 | 在 `Step` 开头补一次 `CalculateNextState`+`CalculateDisplacement`（并 `++time_step`），重试仍走 `NewtonIterations` |
| 静态二分控制流与回滚 | `src/step/step.cpp:174-233`；回滚 `:176-177,214-217` | `step/step.hpp:153-205`；`state/copy_state_data.hpp:24-33`；`state/clone_state.hpp:20-34` | B（低） | HANDOFF 偏离①（回滚含 λ）已实现且与 `step.cpp:148-152` 一致；low/current/high、初始 1.0、成功后跳回 1.0、失败二分与平均、重试次数均与上游一致；libgebt 额外恢复 `f` 基线并返回 `StepResult`（上游只回滚 State、`f` 留缩放值、返回 bool） | 把“恢复 f”这第三处偏离写进文档 |
| static_load_retries==0 | `src/step/step.cpp:134-135`：直接解一次 | `step/step.hpp:167-172`：循环不执行→返回 false 不求解 | C（低） | 仅该参数为 0 时行为相反 | 对齐 kynema 或文档化 |
| 结束输出 | `src/step/step.cpp:100-104`；约束输出 `src/solver/constraints.cpp:177-188` | `step/step.hpp:89-123`；`constraints/calculate_constraint_output.hpp:30-39`；`constraints/calculate_revolute_joint_output.hpp:30-90` | A（低） | `UpdateAlgorithmicAcceleration`→`UpdateGlobalPosition`→约束输出 顺序一致；上游 `host_output` 拷贝在 libgebt 是 host 直写；上游 `R0/RR0`（`:43-55`）是死代码，省略等价 | 不改 |
| 约束输出 axis | `src/solver/constraints.cpp:183` 用 `c.axis` 原值 | `constraints/calculate_revolute_joint_output.hpp:35-37,75`；axes 行 0 = 归一化 axis（`constraints/constraints.hpp:299-303,311-313`） | C（低） | `axis` 非单位时输出被缩放；与 libgebt 自身残差 `constraints.cpp:126` 的 `normalized()` 不自洽；`axis=0` 上游退化为 normalized(X0) 兜底 | 改为 `c.axis.normalized()` |
| State 字段 | `include/gebt/state/state.hpp:18-50` | `state/state.hpp:22-38` | E（低） | 动态所需字段齐全（`q_delta/v/vd/a/f/tangent/time_step`）；缺失的 `ID/active_dofs/node_freedom_allocation_table/node_freedom_map_table` 是 dof 簿记，移入 `include/gebt/model/model.hpp:92-99` 由 `Update*`/组装读取，对动态解无影响；新增的 `q0/q_total/x0` 只是 kynema `x0[7]`、`x[7]` 的拆分，`q→(u,r)` 同理 | 保持现状并补映射文档；改回 kynema 形态代价大且无收益 |
| State 初始化 | `src/state/state.cpp:69-89`（element/dof 部分由 `elements::Beams::Build`、`Model::Finalize` 分担） | `model/copy_nodes_to_state.hpp:26-59`；`model/model.hpp:642-648`（`CreateSystem`→`CreateState` `:465-468`） | B（低） | `a=vd`、`f=0`、`q_prev=q`、`x=x0+u` 一致；libgebt 额外归一化 `q0/qu0`（`:75,:77`）并预置 `tangent=I`/`q_delta=0`（`:84-85`）——单位四元数差 ~1e-16，非单位输入被静默修正 | 文档说明归一化；预置值无害 |
| 算法加速度 | `src/state/integrator.cpp:157-162` | `state/update_algorithmic_acceleration.hpp:19-23`；`step/step.hpp:89-98` | A（低） | 公式一致；遍历全部节点 vs `num_system_nodes`，因 State 按全部节点构造（`model/model.hpp:465-468`）而等价 | 不改 |
| 返回类型 | `include/gebt/step/step.hpp:13-20`（`StepResult`） | `step/step.hpp:44-48` 返回 bool，历史在 `solver.convergence_err`（`:54,80`） | E（低） | 信息更多；缺点是静态二分返回的是“最佳已收敛尝试”的历史，上游是最后一次尝试 | 保留 `StepResult`；如要 API 对齐可加 bool 包装 |
| masses/springs | 无：`include/gebt/elements` 仅 `beams.hpp` | `step/update_system_variables.hpp:20-28`；`step/update_system_variables_masses.hpp:14-31`；`step/update_system_variables_springs.hpp:13-28` | D（高） | 缺刚体惯性与弹簧：hub/nacelle 质量、系泊弹簧等 kynema 动态模型无法等价；libgebt 的 hub 节点只能无质量或被约束 | 若目标含多体叶轮需补；否则文档声明范围 |
| ExtractSystemMatrices | 无 | `step/extract_system_matrices.hpp:39-136` | D（低） | 不能导出 M/C/K，控制器/线性化接口缺失；不影响时间推进 | 后续补 |

## 需要实测/待确认

- 静态 `Step` 重复调用：同一 `State` 连续两次 `step::Step`（载荷不同），对比第二次首迭代的 `h*q_delta`、迭代数、`time_step` 与“新建 state + 同载荷”；kynema 同样跑两次 `Step`（每次尝试经 `step.hpp:182` 重跑 predictor），比较 `load_factor` 与 `convergence_err`。用来确认 C 项修正方案。
- `src/step/step.cpp:157-161` 的表格自相矛盾：同一注释“without predictor=0.560364”却写“libgebt reaches 0.487091”，而 `tests/static_load_bisection.cpp:44-47` 说失败工况二分到 0.560364、`HANDOFF_bisection_verification.md:122` 又说 1.000。用 My=1e4 单悬臂分别跑 kynema `Step` 与 libgebt `Step`，记录 `load_factor` 和迭代数；旧报告数字不作证据。
- 非单位 `axis`（如 `2*UnitY`）的 revolute joint：静态平衡后比较 `constraint.output[0..2]` 与 kynema `constraints.output`，确认 axis 归一化项的量级。
- `include_tangent=false`：同一模型分别以 true/false 跑 `SolveStep`，与 kynema 同设置（约束块仍为 true）对比迭代数与收敛。
- 病态系统（κ(A)>1e12，如近奇异自由-自由梁加弱约束）下 `assembler.cpp:239` 的 1e-8 相对残差闸门是否拒掉 kynema 能继续迭代的步。
- 孤立节点（无单元也无约束引用）：kynema `active_dofs=0`、libgebt 恒 6，构造该模型比较 `n_dofs` 与收敛历史；正常模型不应出现，只需验证文档假设。
- Bottasso 缩放缺失的多体影响：自由-自由多梁/关节模型的瞬态逐位对照（旧报告称 1.77e-11 / 1.29e-13，但不可作证据，必须重跑）。
