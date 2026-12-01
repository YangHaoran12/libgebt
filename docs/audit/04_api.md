# API 形态与数据模型对照

> 上游 U = `/home/yhr/BYU/.refcode/.refsrc/kynema-fmb-be5bd1b-src/`（kynema-fmb `be5bd1b`）；libgebt L = `/home/yhr/BYU/.refcode/libgebt/`。判定：A 等价｜B 有意偏离·已论证｜C 未论证偏离·建议改回｜D 缺失｜E 自造。本次只读，未构建、未运行；"需实测"项为未运行代码的推断。

> **状态更新（2026-12-01）**：本文写于 `api/` 层实现之前，文首"api/ 层是空壳"等结论已过时；
> `gebt::api` 门面与 C ABI v1 均已实现并通过测试，当前状态见 [../abi_overview.md](../abi_overview.md) §2。
> 下文保留写作时的审计证据，用于回溯。

## 结论摘要
- [高] **api/ 层是空壳**：`api/*.hpp` 共 1274 行只有声明，`CMakeLists.txt:134-146` 的 `add_library(gebt …)` 只编 11 个 `src/*.cpp`（无 `src/api/`），`docs/archive/api_compile_proof.txt` 自认 "Build() and Step() have no definitions"。因此"已对齐 kynema interface 层"不成立；当前可用 API 只有 `include/gebt/{model,elements,state,step,solver,system,math}`。
- [高] 核心数据模型与上游**语义等价**：四元数一律 w-首（U `model/node.hpp:20,69-71` 用 `Eigen::Quaternion(w,x,y,z)`；L `math/types.hpp:14`）；每节点 6 dof、编号 `[tx,ty,tz,rx,ry,rz]`（U `dof_management/create_element_freedom_table.hpp:26-31` + `state/calculate_displacement.hpp:31-44`；L `model/model.hpp:91`）；`q_total = r (x) q0` 与 U `state/update_global_position.hpp:38-40` 一致（注意 U `model/node.hpp:70-71` 的 `DisplacedPosition` 用了相反的 `q0*u`，是上游自身不一致，L 未实现它）。
- [高] **RotationControl 复合顺序错误**（会用错物理构型；另有待确认 #3 的 axis=0 静默欠约束）：U `constraints/calculate_rotation_control_constraint.hpp:95-100` 为 `R_t R_c^-1 R_b^-1`，L `src/solver/constraints.cpp:84-87` 算成 `R_t R_b^-1 R_c^-1`（注释却自称等号）。数值反证：取 `R_b`=绕 z 90°、`R_c`=绕 x 0.3 rad、`R_t=R_b R_c`，U 残差=0，L 残差 norm=0.4235 rad。上游 `test_rotating_beam.cpp:590`(Compound) 与 `test_rotor.cpp:286` 恰恰是基节点带方位角旋转的用例；L 自身测试 hub 均 `R_b=I`（`tests/prescribed_pitch_static.cpp:57-70`），故测不出。
- [中] 约束旋转残差形态不同但零集同：U `AxialVectorOfMatrix` = sinθ·a（`math/matrix_operations.hpp:45`），L 用主轴 log = θ·a（`src/solver/constraints.cpp:29-42`）。收敛位移应一致，但残差尺度/迭代路径不同，且 U 在 θ=π 另有零解。
- [中] `StepParameters` 构造签名已核对**一致**：`FromRhoInf(bool,size_t max_iter,double h,double rho_inf,double atol=1e-5,double rtol=1e-3,size_t num_retries=20)`（L `state/integrator.hpp:35-37`）≡ U ctor（`step/step_parameters.hpp:41-44`），派生公式逐行同（L `src/state/integrator.cpp:15-33`）。但 L 是聚合体：默认构造后 alpha_m…conditioner 全为 0，属静默陷阱。
- [高] 最大缺口：无 `MassElement`/`SpringElement`（转子惯量）、无 Turbine/Blade **多体**与 outputs 层、无 aero/controller → kynema 的 turbine dynamic 回归无法在 libgebt 上构建。
- [低] 头文件边界：U 也随安装发布全部内部头，故"只暴露 interfaces"是文档边界；L 的唯一 ABI 安全层（POD、无 Eigen 的 api/）恰好未实现，C-ABI/Python 绑定目前无从落地。

## 类型映射表

| kynema-fmb（U） | libgebt（L） | 判定 | 语义差异 | 建议 |
|---|---|---|---|---|
| `Model` `src/model/model.hpp:75` | `gebt::Model` `include/gebt/model/model.hpp:101` | A/合并 | 无 CreateSystem/CreateSolver/mesh_connectivity；`gravity` 为公开字段，U 是私有+`SetGravity`+ctor(`:88`) | 补 SetGravity/gravity ctor（小） |
| `AddNode()`→`NodeBuilder` `model.hpp:113`；`node.hpp:269` | `Model::AddNode(const Node&)` `model.hpp:108` | 拆开/改名 | U 是 fluent builder；L 是 POD 聚合。Node 均无独立 id 语义（id=索引，U `node.hpp:35`） | 保留；必要时加 NodeBuilder 薄壳（中） |
| `Node` `model/node.hpp:26-51` | `Node` `model/model.hpp:17-25` | 拆开 | `x0[7]`→`x0`+`q0`，`u[7]`→`u0`+`qu0`，`v/vd[6]` 同名；无 `Translate/RotateAboutPoint/SetVelocityAboutPoint/DisplacedPosition` 方法 | 数据 A；方法层 D（api::BeamBuilder 承担） |
| `BeamElement` `elements/beams/beam_element.hpp:17` | `BeamElement` `model/model.hpp:34` | A | 无 ID 字段；`node_ids` size_t→uint32；`M_star/C_star` 数组→`Mat6` | 保留 |
| `BeamSection` `beam_section.hpp:11` | `BeamSection` `model/model.hpp:28` | 改名 | `position`→`s`；均 [0,1]，均映射 2s−1 后线性插值（U `populate_element_views.hpp:80-99`；L `src/elements/beams.cpp:106-116`） | 可改回 `position`（小） |
| `Beams` `elements/beams/beams.hpp:39` | `elements::Beams` `elements/beams.hpp:52` | 合并 | U 20+ 个 SoA 派生视图（qp_x/qp_u/qp_r/qp_E/qp_Fe…）→ L 只留输入视图+residual/system_matrix，per-qp 改为按需求值 | 内部实现，保留（B） |
| `BeamsInput` `beams_input.hpp:20` | 无（`Beams::Build(const Model&)` `beams.hpp:58`） | 合并 | gravity 改由 `Model::gravity`→`BeamElementData::gravity` 承载 | 保留 |
| `State` `state/state.hpp:18-38` | `State` `state/state.hpp:18-50` | 拆开 | `q[7]`→`u`+`r`；`x[7]`→`x`+`q_total`；ID/dof 表移到 `Model::DofLayout`(`model.hpp:92`)；无 CloneState/CopyStateData（用默认拷贝） | 保留（B） |
| `dof::FreedomSignature` `freedom_signature.hpp:18` | 无 | D | `active_dofs` 恒 6，无 3DOF 节点 | 与 3DOF 约束同补（大） |
| `Constraint` `constraints/constraint.hpp:19` | `Constraint` `model/model.hpp:72` | 拆开+扩展 | U `node_ids{base,target}`（BC 时 base=`InvalidNodeID`=0、target=节点 `model.hpp:481-490`）；L 单节点约束 base=target=节点（`src/model/model.cpp:92-100`）；U `initial_displacement[7]`→`prescribed_u`+`prescribed_q`；L 新增 `offset`(X0)/`row_begin`/`output` | 保留但注释角色互换（中） |
| `ConstraintType` `constraint_type.hpp:7-18` | `ConstraintType` `model/model.hpp:41-52` | 拆开/数值不同 | U 9 值 `None=0…RigidJoint6DOFsTo3DOFs=8`；L 5 值且 `RigidJoint=0`，无 None/3DOF | 改回数值+补 3DOF（小） |
| `NumRowsForConstraint` `constraint_type.hpp:63` | `model.hpp:55`/`src/model/model.cpp:42` | A | 缺 3DOF 的 3 行；L 非 constexpr | 同上 |
| `AddFixedBC/AddPrescribedBC` `model.hpp:481-511` | `Model::AddFixedBC/AddPrescribedBC` `model.hpp:112-113` | A | FixedBC 的 U X0 项被 `R1=I` 抵消（`unit_tests/constraints/test_calculate_fixed_bc_constraint.cpp:26-46` 佐证），故等价；L 额外可设 offset | 保留 |
| `AddRigidJointConstraint/AddRevoluteJointConstraint/AddRotationControl` `model.hpp:516-570` | `AddRigidJoint/AddRevoluteJoint/AddRotationControl` `model.hpp:114-129` | 改名 | X0 在 U 由 `Constraints` 构造推导（`constraints.hpp:275-290`）、L 在 Model 推导后存入 Constraint；U control 为 `double*`，L RotationControl 取 `const double*` 再 const_cast | 保留（B） |
| `AddFixedBC3DOFs/AddPrescribedBC3DOFs/AddRigidJoint6DOFsTo3DOFs` `model.hpp:576-615` | 无 | D | 球铰/锚点 6→3 | 补（中） |
| `CreateSystem/CreateSolver/CreateElements/CreateState` `model.hpp:40-64,444-665` | `Model::Finalize`+`Beams::Build`+`State::InitFromModel`+`solver::Assembler` | 合并 | 无 num_dofs/A/b/x/handle 聚合体 | 保留（B） |
| `Solver` `solver/solver.hpp:21` | `solver::Assembler`+`SparseMat` `solver/assembler.hpp:17-57` | 合并/后端替换 | DSS(KLU/SUPERLU/MKL/UMFPACK)→Eigen SparseLU；`SparseMat`=RowMajor（≡CSR，与 U 布局同） | 保留（B） |
| `StepParameters` ctor `step_parameters.hpp:41-57` | `StepParameters::FromRhoInf` `state/integrator.hpp:35-37` | 改名（ctor→工厂） | 签名/顺序/默认值**一致**、公式一致；但 L 可默认构造，派生系数=0；`static_load_retries` 成员位置不同 | 加全参构造+删默认构造（小） |
| `SolveStep/Step` `step/step.hpp:51,141` | `step::SolveStep/Step` `step/step.hpp:24-35` | 拆开+改名 | 5 个系统对象→(Model,Beams,Sparsity,State,λ,params)；返回 bool→`StepResult`；λ 从 Constraints 外置 | 保留（B）；StepResult 有用 |
| 20+ 个 `step/*.hpp`+`state/*.hpp` kernel | `gebt::state::*` `integrator.hpp:40-62` | 合并 | 合并为 7 函数；tangent 仍存 `T^T`（L `state/state.hpp:7`；U `system/calculate_tangent_operator.hpp:55-64`） | 保留（A） |
| `system/beams/*`（30 文件）+`calculate_tangent_operator` | `system::beam_kernels` `system/beam_kernels.hpp:19-53` | 合并+E | QpValues 字段 `FC/FD/FD1/FD2/FI/FG` ≠ U `qp_F_E1/F_E2/F_D1/F_D2/Fi/Fe/Fg`；Fe/node_FX 恒零故省略（U `create_beams.hpp:126-127` 清零，`integrate_residual_vector.hpp:51` 减零） | 移入 detail（小） |
| `interfaces::NodeData` `interfaces/node_data.hpp:20` | `api::NodeData` `api/node_data.hpp:42` | A | 字段/method 逐一对应；U 绑 HostState，L 直接绑 State（无 Kokkos） | 保留 |
| `ConstraintData` `interfaces/constraint_data.hpp:26` | 无（仅 `GetConstraintLoads` `api/interface.hpp:324-329`） | D | 无 outputs/inputs 访问器 | 补（小） |
| `HostState/HostConstraints` `host_state.hpp:43`/`host_constraints.hpp:34` | 无 | 合并 | L 的 State 本身即 host 容器 | 保留（B） |
| `BladeInterface` `blade/blade_interface.hpp:38-54` | `api::BeamInterface` `api/interface.hpp:124-358` | 改名+超集 | +AddConstraint/GetBody/LastStep/TimeStepIndex；无 outputs | 保留 |
| `BladeInterfaceBuilder` `blade/blade_interface_builder.hpp:30-50` | `api::InterfaceBuilder` `api/builders.hpp:316-355` | 改名+扩 | `Outputs()` 丢弃；`Blade()`→`Beam(body)`（多体扩展） | 保留 |
| `BeamBuilder` `components/beam_builder.hpp:36-175` | `api::BeamBuilder` `builders.hpp:65-225` | 改名 | `ClearReferenceAxisPoints`→`ClearRefAxisPoints`；`PrescribedRootMotion(bool)`+运行时 SetRootDisplacement→`PrescribeRootMotion(Pose)`；+FixRoot/FreeRoot；`Build(Model&)`→`BuildIndependent` | 名字改回（小） |
| `SolutionBuilder` `solution_builder.hpp:20-84` | `api::SolutionBuilder` `builders.hpp:237-299` | A | 同名；+SetTolerances/SetStaticLoadRetries/Parameters | 保留 |
| `BeamInput/{ReferenceAxis,Section,Root}` `beam_input.hpp:14-120` | `api::{BeamInput,SectionInput,RootInput,RefAxisPointInput,RefAxisTwistInput}` `inputs.hpp:42-152` | 拆开/改名 | ReferenceAxis 拆成 ref_axis+twist 两 vector；`location`→`s`；Root 增 `prescribed_displacement` | 字段名改回（小） |
| `SolutionInput` `components/solution_input.hpp:14-40` | `api::SolutionInput` `inputs.hpp:161-208` | 改名/重排 | `gravity` 首→末；`dynamic_solve`→`dynamic`；`*_error_tolerance`→`atol/rtol`；`max_iter` 默认 5→10 | 改回（小） |
| `interfaces::Outputs/OutputsConfig/OutputsBuilder` `outputs.hpp:21`；`components/outputs_config.hpp:13` | 无 | D | 无任何文件输出 | 补或声明不做 |
| `TurbineInterface(+Builder)/TurbineInput` `turbine/turbine_interface.hpp:29`；`components/turbine_input.hpp:22` | 无 | D | blade×N/tower/hub/nacelle 惯量与 azimuth 编排无法构建 | 补（大） |
| `cfd::Interface/InterfaceBuilder/Turbine/MooringLine/FloatingPlatform` `interfaces/cfd/*` | 无 | D | CFD 耦合 | 不做 |
| `Aerodynamics*/Controller*/Inflow` `components/aerodynamics_input.hpp:5`；`controller_input.hpp`；`inflow.hpp` | 无 | D | 气弹/控制器 | 补（大） |
| `MassElement/MassesInput`；`SpringElement/SpringsInput` `elements/masses/masses_input.hpp:14`；`elements/springs/springs_input.hpp:13` | 无 | D | 无质量/弹簧元素 | 补（中） |
| `MeshConnectivity/ExportMeshConnectivityToYAML` `model/model.hpp:687`；`state/{read,write}_state_to_file.hpp`；`step/extract_system_matrices.hpp` | 无 | D | — | 低优先 |

## 数据布局语义核对（逐条）
- 节点存储：U `Node{x0[7],u[7],v[6],vd[6],s,id}`（`model/node.hpp:26-51`）↔ L `Node{x0,q0,u0,qu0,v0,vd0,s}`（`model/model.hpp:17-25`）。映射：`x0[0:3]`→`x0`、`x0[3:7]`→`q0`、`u[0:3]`→`u0`、`u[3:7]`→`qu0`。**同名不同物**：U `u` 是 7 元组，L `u0` 是 3 元——名字相近但类型不同（会编译失败，不会静默）；L 无 `id`（恒等于 AddNode 索引，U 亦如此）。
- `State`：U `q[7]`（位移+相对旋转，`state/state.hpp:33`）→ L `u`+`r`；U `q_prev`→L `u_prev/r_prev`；U `x[7]`（绝对位姿）→L `x`+`q_total`；U/L `tangent` 均为 `T^T`（L `state/state.hpp:7`；U `system/calculate_tangent_operator.hpp:55-64`）。
- 四元数分量序：两侧均 **w 首**；旋转增量均左乘 `r ← exp(ψ) ⊗ r_prev`（U `state/calculate_displacement.hpp:39-45`；L `src/state/integrator.cpp:84-92`），故 `q_total = r⊗q0` 与 U 一致。
- dof 编号：每节点 6、全局连续、序为 `[tx,ty,tz,rx,ry,rz]`；约束行接在系统 dof 之后、按模型顺序编号（U `dof_management/compute_node_freedom_map_table.hpp:22-31`+`constraints.hpp:227-228`；L `src/model/model.cpp:175-198`）。U 允许每节点 3 dof（`JustPosition`），L 恒 6（D）。
- beams 容器字段：U 的 `node_x0/node_u` 为 7 元组、`qp_x0_prime` 是归一化单位切向（`interpolate_QP_position.hpp:17`、`calculate_jacobian.hpp:60-76`）；L 拆成 `node_x0[3]+node_r0[4]`，`qp_x0_prime` 同为归一化切向（`src/elements/beams.cpp:88-100`）。U `node_FX/qp_Fe` 恒零却仍参与残差（`create_beams.hpp:126-127`、`integrate_residual_vector.hpp:45-51`），L 直接省略 → 数值等价。

## 参数语义核对（逐条）
- `BeamSection` 位置：U `position` / L `s`，均**参数化** [0,1]（非弧长），均映射 2s−1 后插值。
- quadrature 表示：两侧同为 `std::vector<std::array<double,2>>` = {ξ∈[−1,1], w}；L 的 ξ 直接进 Lagrange 权重（`src/elements/beams.cpp:75-90`），与 U `MapNodePositions` 一致。
- `StepParameters`：签名/派生公式一致（摘要）；差异只在"聚合体默认构造"与成员顺序。
- 约束 `axis`：U 语义为全局（未变形）系方向、残差中再被 `R_b` 旋转（`calculate_revolute_joint_constraint.hpp:74-82`），且 axis=0 时回退到归一化 X0（`constraints.hpp:301-303`）；L 残差内先归一化（`src/solver/constraints.cpp:126`）但不回退，输出/Rc 路径未归一化。
- 约束 `offset`：U 不存于 Constraint，X0 一律由 `Constraints` 构造时推导（`constraints.hpp:275-290`）；L 存进 `Constraint::offset` 并由 AddRigidJoint/AddRevoluteJoint/AddRotationControl 自动推导（`src/model/model.cpp:128,154,162`）——语义同，多一个手工钉住 X0 的入口（扩展）。
- 约束 `control`：U 把控制值写进 `host_input(constraint,0)` 并靠 `UpdateViews` 同步（`constraints.hpp:345-360`），作为角度/力矩指针；L 用 `Constraint::control` 直接读取（`src/solver/constraints.cpp:78-79`），等价但少了 7 元组 inputs 层。

## 自造 API 与缺口

自造项（E）：是否保留/改回、代价：

| 自造项（L 位置） | 必要性 | 改回 kynema 形态? | 代价/风险 |
|---|---|---|---|
| `system::beam_kernels::{QpValues,ElementTangentBlocks,EvaluateQp,IntegrateResidual,IntegrateTangent}` `system/beam_kernels.hpp:19-53`（`QpCore` 已在 .cpp 私有） | 必要（复用 per-qp 值、免 SoA 副本） | 否（U 对应物是 30 个 functor，改回无收益）；但应从公共头移走 | 小（改 include 路径/可见性） |
| `step::StepResult` `step/step.hpp:13-20` | 必要（U 的 convergence_err 藏在 `Solver::convergence_err` `solver/solver.hpp:83` 未暴露） | 否 | 小 |
| `solver::Assembler`+`MakeMatrix` `solver/assembler.hpp:20-57` | 必要（U 是散装 free functions） | 否 | 小 |
| 注释掉的 `SolveStatus` `assembler.hpp:45-51` | 不必要（死代码） | 删除或实现 | 小 |
| `SparseMat`=Eigen RowMajor `assembler.hpp:17` | 必要（无 DSS TPL） | 否（RowMajor≡CSR） | 小 |
| `StepParameters::FromRhoInf` `integrator.hpp:35` | 必要（签名已与 U ctor 一致） | 保留工厂**并补 U ctor**、删默认构造 | 小/中（聚合初始化调用点会变） |
| `Model::{AddRigidJoint,AddRevoluteJoint,AddRotationControl}` 便捷重载 `model.hpp:114-129` | 必要 | 保留（行为同 U） | 小 |
| `Model::SetPrescribedDisplacement` `model.hpp:141` | 必要 | 改名回 U `Constraints::UpdateDisplacement(array<7>)` | 小 |
| `api::ConstraintKind` `inputs.hpp:216-221` | **不必要且有害**：与 `gebt::ConstraintType` 数值不同，却注释称 "one-for-one"（`inputs.hpp:215`） | 删除，直接用 ConstraintType | 小 |
| `api::ConstraintInput::{Fixed,Prescribed,RigidJoint,RevoluteJoint}`+`derive_offset` `inputs.hpp:238-278` | 非必要（U 无） | 保留为扩展（低风险） | 小 |
| `api::RootInput::prescribed_displacement` `inputs.hpp:112` | 非必要（U Root 无，只能运行时 SetRootDisplacement） | 保留为扩展 | 小 |
| `api::{StepDiagnostics,BodyData}` `interface.hpp:51-98` | 必要（诊断） | 否，但先要有实现 | 中 |
| `Model` 非 const `GetNodes/GetBeams/GetConstraints` `model.hpp:132-136` | 非必要（U 只有 const GetNodes+GetNode(id)） | 建议移除（Finalize 后可破坏不变量） | 小 |
| `Model::gravity` 公开字段 `model.hpp:106` | 可保留 | 并补 U 的 `SetGravity(x,y,z)`/ctor | 小 |
| `gebt::SectionComponent` `math/types.hpp:21` | 有价值（把 6 元序钉死） | 保留 | — |

缺口（D），按对 dynamic 交叉验证的影响排序：①[高] masses/springs 元素（转子·机舱·轮毂惯量，`elements/masses/…`）→ 纯梁以外的 dynamic 案例全部无法构建；②[高] Turbine/Blade 多体层（`turbine_interface.hpp`、`turbine_input.hpp`）→ 无 hub/blade 节点复制与 joint 编排，只能手工 AddConstraint；③[高] aero+controller（`aerodynamics_*`、`controller_*`、`inflow.hpp`）→ 上游 turbine dynamic 多由气弹/控制器驱动；④[中] 3DOF 约束与 3DOF 节点（`AddFixedBC3DOFs` 等、`FreedomSignature`）→ 球铰/锚点案例；⑤[中] Outputs/NetCDF → 时间历程 golden 需自建 I/O；⑥[低] CFD/mooring、MeshConnectivity/YAML、state 文件 I/O、ExtractSystemMatrices。

头文件边界与绑定影响：U 也把 `model/solver/step/system` 全部内部头装进安装目录（`…/include/KynemaFMB/*`），所谓"只暴露 interfaces"只是**文档边界**；L 物理边界相同（`include/gebt/**` 全导出），差别在 L 的公共层把 Eigen 类型（`Vec3/Quat/Mat6`，`math/types.hpp:7-14`）写进 model/state/elements/solver 头，且唯一 Eigen-free、POD、可跨 ABI 的层恰好是未实现的 api/。⇒ 若做 C ABI/Python 绑定，必须先实现 api/（否则绑定只能依赖 Eigen/异常/STL，不可用）；反之上游可用 interfaces::NodeData 直接绑定。

## 需要实测待确认
1. **api/ 全层无实现**：分段求积权重（U `beam.cpp:150-156` 的 `Create*Quadrature`）、twist 再旋转、`section_refinement` 语义、static load bisection 目前只是声明，无法确认与 U 逐位一致；任何链接都会失败。需实测。
2. **约束旋转残差 sin vs log**：小角分支零集相同→收敛位移应一致，但残差尺度/迭代数不同、θ=π 分支不同；对 U golden（如 `test_rotating_beam` 90° 级）影响需实测。
3. **RevoluteJoint axis=(0,0,0)**：U 回退到归一化 X0 方向（`constraints.hpp:301-303`，`test_rotating_beam.cpp:678` 正依赖）；L `c.axis.normalized()` 对零向量返回零（Eigen 语义）→ `xb=0`，phi(3)/phi(4) 与梯度恒 0（`src/solver/constraints.cpp:126-147`），既不抛错也无有效铰，属静默欠约束。需实测并建议回退或显式抛错。
4. **RotationControl 顺序**：已数值反证不等价（见摘要）；L 现有测试基节点 `R_b=I` 覆盖不到，移植 U Compound/rotor 用例即可确认。需实测。
5. **RevoluteJoint 正交补 (y0,z0)**：U `CalculateAxes`(`constraints.hpp:294-341`) 与 L `seed+Gram-Schmidt`(`constraints.cpp:128-145`) 不同 → 约束流形相同、残差行差一个固定正交变换；位移解应同，但 `GetConstraintLoads`/反力乘子不可直接对比。需实测。
6. **axis 未归一化**：L `CalculateConstraintOutput`（`constraints.cpp:183`）与 RotationControl 的 `Rc`（`:79`）用未归一化 axis，U 的 `axes` 行 0 已归一化（`constraints.hpp:301-303`）→ 输出按 `|axis|` 缩放。需实测。
7. U `Node::DisplacedPosition` 用 `q0*u`（`node.hpp:70-71`）与求解器 `r*q0`（`update_global_position.hpp:38-40`）自相矛盾；L 只实现后者。若交叉验证复刻 `DisplacedPosition` 需注意。
