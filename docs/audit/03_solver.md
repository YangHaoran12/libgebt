> 状态（2026-12-01）：本文是 2026-11-30 审计快照；RotationControl 顺序、Bottasso 等条目已处置，
> 见 `docs/upstream_parity_audit.md` §4 与 `docs/intentional_deviations.md`。

# 装配/约束/自由度/求解对照

只读审计。`L:` = `/home/yhr/BYU/.refcode/libgebt/`，`U:` = `.refsrc/kynema-fmb-be5bd1b-src/`；两侧行号均自行 read 核对，旧报告未作证据。判定：A 等价｜B 有意偏离·已论证｜C 未论证/疑似错误｜D 未移植｜E API 形态，附 [高/中/低]。

## 结论摘要

- [高] **C Bottasso 缩放实际没做，且注释自相矛盾**：`conditioner=βh²` 只在 `L:src/state/integrator.cpp:29` 赋值，全库无读取；`AssembleSystemMatrix` 重建 A 时无任何因子（`L:src/solver/assembler.cpp:199-202`），`Solve` 只取负（`:217`）且解后不除回 λ（`:243-248`）。`assembler.cpp:189-198` 声称"乘了 conditioner"，`:210-216` 又说"没乘"，与代码一致的只有后者；`:243-247` 给的不除回理由（"kynema 另做了 z_lambda=c·dλ 代换"）不成立——上游除以 c 是因为它先把 A 的 system 块与 b_sys 乘了 c。上游：`U:step/step_parameters.hpp:54`（c=βh²）、`U:solver/contribute_beams_to_sparse_matrix.hpp:62`（A_sys×c）、`U:step/solve_system.hpp:20-25,33-38`（b_sys×c、λ÷c）。精确算术下两者解相同（缩放只让 dλ 放大 c 倍，约束行不动），但动态小 h 时 K~1/(βh²) 而 B=O(1)，libgebt 的 KKT 量级失衡且 SparseLU 无均衡 → 舍入/失败风险上升；实际幅度取决于 h，见待确认 3。
- [高] **C RotationControl 残差合成顺序与上游不同**：libgebt Φ_rot=Log(R_t(R_cR_b)⁻¹)（`L:src/solver/constraints.cpp:84-87`），零点 R_t=R_cR_b；上游 Φ_rot=axial(R_tR_c⁻¹R_b⁻¹)（`U:constraints/calculate_rotation_control_constraint.hpp:97-103`），零点 R_t=R_bR_c。base 姿态非单位时不等价：control=0 时上游要求 target 跟随 base，libgebt 把它拧回参考姿态。且 libgebt base 旋转块用 −Jᵀ（`L:constraints.cpp:94`），对它自己的残差应为 −JᵀR_c（缺 R_c 因子）。
- [中] **B 旋转残差用 Log、旋转块 Jacobian 与上游差一次转置**：libgebt Φ_rot 用 principal Log（`L:src/solver/constraints.cpp:24-34`），上游用 axial(R)=sinθ·axis（`U:constraints/calculate_rigid_joint_constraint.hpp:71-77` + `U:math/matrix_operations.hpp:44-49`），零点集相同。数值复核（numpy，本次审计）得 dLog(exp(δ)C)/dδ=J_r⁻¹(φ)=libgebt 的 `RotationGradient`（`L:constraints.cpp:36-43`）；左/右增量分别给 J 与 −Jᵀ，与 libgebt 的 target/base 块（`:107-111,152-163`）一致；上游 target=AX(C)ᵀ、base=−AX(C)（`U:constraints/calculate_rigid_joint_constraint.hpp:89-93,105-111`），而 d axial/dδ_left=AX(C)、d axial/dδ_right=AX(C)ᵀ，故上游那一对相对其自身残差是转置的。libgebt 是自身残差的精确 Jacobian（`L:tests/constraint_jacobian.cpp:33-53` 按左增量 FD），矩阵差 O(φ) → 迭代路径/迭代数不同、收敛解相同；该差异代码未记录。
- [中] **B 线性求解器不同但解同一个方程**：上游把 CSR 数组当 CSC 交给库（`U:solver/linear_solver/dss_symbolic_klu.hpp:28-29` klu_analyze 收 row_ptrs 作 Ap；`.../dss_numeric_klu.hpp:17-19`）再转置求解（`.../dss_solve_klu.hpp:24` klu_tsolve；`.../dss_solve_superlu.hpp:41` dgstrs(TRANS)；`.../dss_solve_umfpack.hpp:35` UMFPACK_At），净效果=A x=b，与 libgebt 的 SparseLU `lu.solve` 相同；差别在分解/主元/排序（KLU `Common.ordering=1`=COLAMD，`U:solver/linear_solver/dss_handle_klu.hpp:22`；SparseLU 默认 COLAMD）→ 舍入级。libgebt 另加 factorize/solve 状态与残差守卫（`L:src/solver/assembler.cpp:231-239`），上游完全不查 klu status（`U:solver/linear_solver/dss_numeric_klu.hpp:28-40`、`.../dss_solve_klu.hpp:24`）→ 失败路径更安全。
- [中] **A/B λ 预测与回滚**：每迭代末 λ+=dx_tail（`L:src/step/step.cpp:96-97` vs `U:constraints/update_lambda_prediction.hpp:33-41`、`U:step/step.hpp:84`）、每步开头 λ 清零（`L:src/step/step.cpp:126` vs `U:step/reset_constraints.hpp:13`）一致。静态二分回滚 λ 是有意偏离（`L:src/step/step.cpp:148-152,214-216,223-224`），理由成立（重试走 NewtonIterations，不再 ResetConstraints）；但重试因此从上次收敛的 λ 热启动，而上游每次 SolveStep 都清零，这半句未写进注释。
- [中] **D 缺口**：revolute 关节施加扭矩未移植（RevoluteJoint 分支从不读 `c.control`，`L:src/solver/constraints.cpp:115-165`；上游 `U:constraints/calculate_revolute_joint_force.hpp:43-45` 写 system_residual_terms，`U:step/assemble_constraints_residual.hpp:27-33` 加到 b）；masses/springs 元素及其 contribute_* 分支（D，动态无集中质量/弹簧）；FreedomSignature/active_dofs 缩减与 FixedBC3DOFs/PrescribedBC3DOFs/RigidJoint6DOFsTo3DOFs（D/E，`L:src/model/model.cpp:179` 恒 6）。
- [低] **C 稀疏模式生成有潜伏错**：非零集合与上游一致，但装配按"非零 triplet"重建模式（`L:src/solver/assembler.cpp:140,176-184,199-202`），上游是固定结构模式 + 全 36 项写入（`U:solver/solver.hpp:114-123`、`U:solver/contribute_beams_to_sparse_matrix.hpp:53-69`）→ 结构零被丢弃、每迭代重新 analyzePattern；且 `Sparsity`/`sp_` 实际不参与装配（`L:src/solver/assembler.cpp:199` 丢弃 `MakeMatrix` 结果），`sparsity.cpp` 把 RotationControl 当单节点（`L:src/model/sparsity.cpp:26-28,93,138-141`），预计算模式缺 target 6 列。

## 对照表

| 主题 | libgebt（路径:行） | kynema-fmb（路径:行） | 判定 | 影响/建议 |
| --- | --- | --- | --- | --- |
| 节点 dof 排布 | `L:src/model/model.cpp:174-185`；`L:include/gebt/model/model.hpp:90-99`；`L:src/elements/beams.cpp:55-58` | `U:dof_management/freedom_signature.hpp:12-23`（位 5-3 平移、2-0 旋转）；`U:dof_management/compute_node_freedom_map_table.hpp:20-27,42-49` | A 低 | 均为 [tx,ty,tz,rx,ry,rz]、map[i]=6i（前缀和）、元素表=map[node]+c；一致 |
| 约束行位置/顺序 | `L:src/model/model.cpp:187-195`（row_begin 从 n_system_dofs 起，模型序） | `U:constraints/constraints.hpp:175-228`（row_range 0 基，使用处加 num_system_dofs） | A 低 | 绝对行号相同；仅存储约定不同 |
| 每节点 dof 数缩减 | `L:src/model/model.cpp:179`（恒 6）；`L:src/model/sparsity.cpp:33` | `U:dof_management/assemble_node_freedom_allocation_table.hpp:183-190`；`U:constraints/constraints.hpp:185-217` | D 中 | 无 FreedomSignature/active_dofs<6，只有全 6 自由度节点 |
| 元素 dof 表 | `L:src/elements/beams.cpp:55-58` | `U:dof_management/create_element_freedom_table.hpp:28-34` | A 低 | 相同；`Beams::Build` 先于 `Finalize` 时回退 6*id，当前布局恒 6/节点故数值相同，但顺序契约未强制 |
| 约束 dof 表 / 1 节点约束端点 | `L:src/model/model.cpp:92-100`（base=target=node）；装配用 base 块 | `U:constraints/constraints.hpp:186-191`（base 特征 NoComponents、target=节点）；`U:model/model.hpp:481-508`（node_ids={InvalidNodeID,node}） | A/E 低 | 数值等价（同一节点 6 dof）；E：上游把被约束节点叫 target，移植代码读 base 语义会错 |
| 系统行非零集合 | `L:src/model/sparsity.cpp:59-132` | `U:solver/compute_system_row_entries.hpp:74-101`、`U:solver/compute_system_col_inds.hpp:91-131` | A 低 | 集合相同：自身 6+相邻节点 6+触达约束的 λ 列；上游按元素累加不去重，同节点被共享邻居的多个元素覆盖时会产生重复列（`U:solver/compute_system_row_entries.hpp:83-89`），libgebt SortUnique 去重 → 模式可能不同（见待确认 4） |
| 约束行非零集合 | `L:src/model/sparsity.cpp:134-148` | `U:solver/compute_constraints_row_entries.hpp:31-33`、`U:solver/compute_constraints_col_inds.hpp:30-58` | A 低 | 两节点 12 列、单节点 6 列；顺序无关（两边最终排序） |
| 模式来源/符号分解 | `L:src/solver/assembler.cpp:125-202`（每次由非零 triplet 重建 + `:229` analyzePattern 每迭代） | `U:solver/solver.hpp:114-123`（构造时一次 symbolic）；`U:step/reset_solver.hpp:13`（每迭代清零 values）；`U:step/solve_system.hpp:29`（每迭代 numeric） | C 低 | 结构零项被丢弃→LU 填充/消元序可能变化（只影响舍入）；`MakeMatrix`/`sp_` 结果在 `:199` 被丢弃，Sparsity 实际是死路径 |
| 装配块位置/符号 | `L:src/solver/assembler.cpp:59-118,121-203` | `U:step/assemble_system_{residual,matrix}.hpp`、`U:step/assemble_constraints_{residual,matrix}.hpp`、`U:solver/contribute_*.hpp`、`U:solver/copy_constraints*.hpp` | A 低 | 系统块=元素 M+G+K；约束行=B·T；节点-λ 行=raw Bᵀ；节点行先载荷(−f)再元素残差再 Bᵀλ；整向量最后取负（`L:src/solver/assembler.cpp:217` vs `U:step/solve_system.hpp:25`）一致 |
| B vs Bᵀ 与 λ | `L:src/solver/assembler.cpp:99-117`（用 raw B）；`:176-184` | `U:constraints/calculate_constraint_residual_gradient.hpp:322-330,479-487,560-568`；`U:solver/contribute_lambda_to_vector.hpp:37-49` | A 低 | λ 项与矩阵节点-λ 块都用 b_grad_trans=raw Bᵀ，且在 include_tangent 之外；只有约束行块乘 T |
| include_tangent 语义 | `L:src/solver/assembler.cpp:47-49`（形参收下但函数体未用）；`:157-162`（矩阵按 params 门控） | `U:step/step.hpp:70`（UpdateConstraintVariables 永远用默认 true）；`U:step/step_parameters.hpp:27`（该参数只影响梁单元） | A 低（默认）/E 低（非默认） | 默认 true 时等价；设 false 时上游约束行仍带 T、libgebt 不带 → 语义分歧，建议约束块恒用 T 并删掉残差里的死形参 |
| 累加顺序 | 节点/梁/约束顺序累加 + setFromTriplets 求和（`L:src/solver/assembler.cpp:57-118,125-202`） | 元素间原子加、非确定性（`U:solver/contribute_beams_to_sparse_matrix.hpp:63-67`） | B 低 | 只差浮点结合顺序 |
| Bottasso 缩放 | 无（见下节） | 见下节 | C 高 | 数学等价、条件数不等价 |
| 线性求解器 | `L:include/gebt/solver/assembler.hpp:17`（RowMajor）+ `L:src/solver/assembler.cpp:219-234`（拷贝 ColMajor、analyze+factorize+solve） | `U:solver/solver.hpp:58-66,122`；`U:solver/linear_solver/dss_symbolic_klu.hpp:28-29`；`.../dss_solve_klu.hpp:24`；`.../dss_solve_superlu.hpp:41`；`.../dss_solve_umfpack.hpp:35` | B 中 | 解的是同一方程 A x=b；算法/主元不同→舍入级。SparseLU 对 MatrixType 存储序无静态断言（Eigen 3.4/5.0.1 的 SparseLU.h 仅在 `_solve_impl` 断言解向量 Dest），`assembler.cpp:223-224` 的 ColMajor 拷贝是安全做法，成本 O(nnz)/迭代 |
| 求解失败路径 | `L:src/solver/assembler.cpp:231-239`（info+残差守卫，失败返回 false，`L:src/step/step.cpp:79-83` 终止） | 无任何检查（`U:solver/linear_solver/dss_numeric_klu.hpp:28-40`、`.../dss_solve_klu.hpp:24` 忽略 common.status） | B 低 | libgebt 更安全；但 1e-8 相对残差阈值对病态系统可能误报失败 |
| FixedBC/PrescribedBC 数学 | `L:src/solver/constraints.cpp:54-68` | `U:constraints/calculate_fixed_bc_constraint.hpp:58-71`、`U:constraints/calculate_prescribed_bc_constraint.hpp:59-72` | A 低 | Φ_pos=u+X0−u_b−R_bX0（上游 1 节点约束 X0=node.x0，但 R_b=I 时解析抵消）；Φ_rot 同零点（Log vs axial，见摘要） |
| RigidJoint 数学 | `L:src/solver/constraints.cpp:98-113` | `U:constraints/calculate_rigid_joint_constraint.hpp:63-111` | B 中 | base/target 顺序、位置块 ±I、tilde(R_bX0) 一致；旋转块 Log/axial+转置差异（摘要第 2-3 条），零点集相同 |
| RevoluteJoint 数学 | `L:src/solver/constraints.cpp:115-165` | `U:constraints/calculate_revolute_joint_constraint.hpp:64-113`、`U:constraints/constraints.hpp:298-324` | B 中 | 5 行、行 3/4 的 dot(R_tz0,R_bx0)/dot(R_ty0,R_bx0) 与 FD 梯度逐项一致；差异：①libgebt base 块含 tilde(R_bX0)（`:154`），上游漏此项（旋转-位置耦合，X0≠0 时上游为近似 Newton）；②y0/z0 三轴构造不同（上游把 e_x 转到 axis，libgebt 用 Gram-Schmidt 选种），仅差绕轴的基旋转 → 同一约束流形、λ 基不同 |
| RotationControl 数学 | `L:src/solver/constraints.cpp:70-96` | `U:constraints/calculate_rotation_control_constraint.hpp:75-141` | C 高 | 合成顺序/零点不同（摘要第 2 条）；base 旋转块缺 R_c 因子 |
| λ 预测/更新 | `L:src/step/step.cpp:86-97` | `U:step/update_constraint_prediction.hpp:33-41`；`U:step/step.hpp:78,84` | A 低 | 收敛误差先算（用未更新的 x/λ），再更新状态、再 λ+=x_tail；顺序一致 |
| 静态二分 λ 回滚 | `L:src/step/step.cpp:176-177,214-217,223-224` | `U:step/step.hpp:166,186,202`（只回滚 State；λ 由下次 SolveStep 的 ResetConstraints 清零） | B 中 | libgebt 结构上必须回滚 λ（重试不 reset）；热启动未记录 |
| 重置（每步/每迭代） | `L:src/step/step.cpp:126`（每步 λ=0）；`L:src/solver/assembler.cpp:55`、`:199`（每迭代重建 A、清零 residual） | `U:step/reset_constraints.hpp:13-14`；`U:step/reset_solver.hpp:13-14`；`U:step/step.hpp:52,60` | A 低 | 等价；上游另清 system_residual_terms（libgebt 无该项） |
| 跨步污染 | `lambda` 清零；`q_delta` 在 `CalculateNextState` 赋值而非累加（`L:src/state/integrator.cpp:76-77`）；`tangent` 每迭代重算（`L:src/state/integrator.cpp:138-153`） | 同（`U:step/predict_next_state.hpp:21-44`、`U:system/calculate_tangent_operator.hpp`） | A 低 | 无跨步污染；二分重试期间 `q_delta` 与 state/λ 一起回滚，一致 |
| 约束输出 | `L:src/solver/constraints.cpp:177-188`（只用 revolute；axis 未归一化） | `U:constraints/calculate_revolute_joint_output.hpp:40-89`（axis 已归一化） | A/E 低 | 三项定义相同；非单位 axis 时数值略异，建议 `c.axis.normalized()` |
| D 类缺口汇总 | 无 revolute 扭矩、masses、springs、3DOF 约束、active_dofs 缩减 | `U:constraints/calculate_revolute_joint_force.hpp`、`U:elements/masses/*`、`U:elements/springs/*`、`U:constraints/calculate_*_3DOF_constraint.hpp` | D 高 | 施加关节力矩、集中质量/弹簧、3 自由度节点的模型无法等价复现 |
| 死参数/死代码 | `include_tangent` 形参未用（`L:src/solver/assembler.cpp:47-49`）、`AddTo` 未用（`:20-22`）、`sp_` 未用（`L:include/gebt/solver/assembler.hpp:56`）、`conditioner` 未用 | — | E 低 | 建议删除或接上，避免注释/签名误导 |

### Bottasso 缩放逐步对照

| 步 | 上游 | libgebt | 差异 |
| --- | --- | --- | --- |
| 1 系数 | c=βh²（`U:step/step_parameters.hpp:54`） | c 计算（`L:src/state/integrator.cpp:29`）但从不读取 | 计算但不用 |
| 2 A_system | 元素块 ×c（`U:solver/contribute_beams_to_sparse_matrix.hpp:62`） | 无因子（`L:src/solver/assembler.cpp:135-141`） | 缺 |
| 3 A 的 B/Bᵀ 块 | 不缩放（`U:solver/copy_constraints*.hpp` 无 c） | 不缩放 | 同 |
| 4 b_system | ×c（`U:step/solve_system.hpp:20-23`） | 只取负（`L:src/solver/assembler.cpp:217`） | 缺 |
| 5 b_constraint | 不缩放 | 不缩放 | 同 |
| 6 解 | DSS 解 A x=b | SparseLU 解 A x=b | 后端不同 |
| 7 λ 尾部 | ÷c（`U:step/solve_system.hpp:33-38`） | 不做（`L:src/solver/assembler.cpp:243-248`） | 与 2/4 配套，故也无需做 |
| 8 净效果 | dq 与未缩放相同；dλ 放大 c 后除回 | dq、dλ 直接正确 | 精确算术等价；条件数不同（见摘要） |

## 需要实测/待确认

1. **RotationControl 合成顺序**（高）：构造 base 绕 z 转 90°、control=0 的两节点模型，收敛后比 R_t——上游语义应得 R_t=R_b，现实现应得 R_t≈I。也可不构建，用 numpy 按 `L:src/solver/constraints.cpp:84-87` 与 `U:constraints/calculate_rotation_control_constraint.hpp:97-103` 两式算同一组姿态，直接复现零点不同。
2. **Log vs axial + 旋转块转置**（中）：用 numpy 分别实现两侧 Φ/B（已复核 dLog(exp(δ)C)/dδ=J_r⁻¹、d axial/dδ_left=AX、d axial/dδ_right=AXᵀ），再在 kynema 可用环境中用 `L:tests/constraint_jacobian.cpp:33-53` 同样的左增量 FD 对比；预期两侧 B 互为"近转置"，同一初值下迭代数不同、收敛解到 1e-10 相同。
3. **Bottasso 缺失的数值后果**（高）：在动态用例（如 `L:tests/dynamic_composite_case.hpp`）取小 h（1e-4/1e-5），记录迭代数、λ 量级与 `‖Ax−b‖/‖b‖`；再在临时分支把 c 乘进 A_sys/b_sys 并除回 λ（需改源码，须由实现者做）对比。判据：若未缩放版迭代数明显上升或残差守卫误触发，则为可复现偏差。
4. **上游系统行重复列**（中）：构造一个节点同时属于两个共享同一邻居的元素（如两条重合梁），检查 `CreateFullMatrix` 的 `nnz` 与 `col_inds` 是否含重复列；若重复，`findRelOffset(is_sorted=true)` 只命中第一处 → 上游装配静默丢项。镜像无 Kokkos 源码，`sort_crs_graph`（`U:solver/create_full_matrix.hpp:62`）是否去重需在 kynema 构建环境验证。
5. **MKL 后端方向**（低）：`U:solver/linear_solver/dss_symbolic_mkl.hpp:14,23-25` 只给 `MKL_DSS_NON_SYMMETRIC`（默认列主序）却传 CSR 数组，`.../dss_solve_mkl.hpp:18` 用 opt=0 非转置求解，疑为解 Aᵀx=b，与 KLU/SuperLU/UMFPACK 相反；需在启用 MKL 的构建上确认（若成立，上游后端之间本身不一致）。
6. **静态二分 λ 热启动**（中）：用会触发二分的算例（大端弯矩 cantilever），记录每次 retry 的 `load_factor`/迭代数与 (a) 现实现、(b) 每次 retry 前 λ 清零两种做法对比；同时验证上游"只回滚 State"后靠 ResetConstraints 清零是否真与 libgebt 等价。
7. **`include_tangent=false`**（低）：同一约束模型下对比上游（约束矩阵恒带 T）与 libgebt（不带）的收敛；预期上游迭代数不变而 libgebt 变差，确认后应把约束块改为恒带 T。
