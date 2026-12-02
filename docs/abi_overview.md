# C ABI 设计决策记录（实现前必读）

本文件是 ABI/绑定层的**唯一权威决策表**。各份设计备忘（三份 `abi_*.md` 与 [python_binding_options.md](python_binding_options.md)）各自展开了论证，但在起草阶段出现过命名/签名分叉；以本文件为准。

| # | 决策 | 结论 | 备忘 |
|---|---|---|---|
| D0 | v1 范围 | **梁 + 7 种约束**（Fixed / Prescribed / RigidJoint / RevoluteJoint / RotationControl / SphericalJoint / RevoluteJointTorque）。v1.1 接入：独立节点、点质量/弹簧元素、RotationControl（kind 4）、初值分解标志。v1.2 接入：**参考扭转数组（`ref_twist_s`/`ref_twist`）、SphericalJoint（kind 5，3 行）、RevoluteJointTorque（kind 6，5 行 + 扭矩）、结构矩阵导出、节点初速/加速度**。 | [abi_array_layout.md](abi_array_layout.md) |
| D1 | handle 粒度 | **两级 C ABI**：`gebt_model`（finalize 前可写、之后冻结）+ `gebt_system`（每次求解一份 State/Beams/λ/参数/存档，对 model 做深拷贝快照）。单对象只在绑定层：Python/Julia 的 `Simulation` 持有 model+system。 | [abi_handle_design.md](abi_handle_design.md) |
| D2 | 错误模型 | **状态码 + per-handle last_error 两段式**；`0` 成功、`<0` 错误、`>0` 非错误状态；诊断回调只作日志，不作错误通道；异常绝不跨 C 边界（边界一处 `Guard` 转码）。 | [abi_error_model.md](abi_error_model.md) |
| D3 | 数组/矩阵布局与整型 | 6×6 **一律 36 个 double、行主序**（`m[6*行+列]`），不收 21 值；节点记录 **AoS**；批量接口 `(handle, T* buf, first, count, stride_bytes)`，`stride_bytes==0` 表示紧凑。**整型字段一律 `size_t`，状态返回 `int`；v1 只承诺 64 位平台**（`sizeof(size_t)==8`，别无其他整型宽度）。 | [abi_array_layout.md](abi_array_layout.md) |
| D4 | Python 绑定 | **ctypes over C ABI**（零构建依赖、与既有 `bindings/python/gebt.py` 一致、Julia 复用同一 ABI）；热点需 profile 证明后再加 cffi/pybind11 快路径包同一 ABI。 | [python_binding_options.md](python_binding_options.md) |

两处**有意偏离 kynema-fmb** 的数值/公式选择（不在 ABI 层，但会影响对比方式）见
[intentional_deviations.md](intentional_deviations.md)：不实现 Bottasso 缩放；约束旋转残差用
principal log 而非 `sinθ·a`。

## 1. 冻结的命名与语义

### handle 与所有权

- `gebt_model_*` 只碰 model；`gebt_system_*` 只碰 system；前缀即所有权。
- `model_finalize` 成功后 model 冻结：任何 `model_add_*` 返回 `GEBT_MODEL_FROZEN`。
- `system_create(model, defaults)` **深拷贝** model（含 CSR/Beams/约束定义/初值），并把每条
  `Constraint::control` 重绑到 system 自有的稳定存储（不能用会扩容的 `vector<double>`）。
- `system` 不引用 model：`model_destroy` 后已建 system 继续可用；反之不成立（system 独立）。
- λ、`StepParameters`、`state_save`、载荷、节点状态都归 system；模型几何/拓扑/约束定义归 model。
- `system_step(system, override_params, out_result)`：`override=NULL` 用 create 时的默认参数；
  不收敛**不是错误**（返回 `GEBT_OK`，`out_result.converged=0`）。

### 状态码（冻结；只追加）

```c
typedef int gebt_status;   /* 0 成功；<0 错误；>0 非错误状态 */
enum {
    GEBT_OK                  =  0,
    GEBT_NOT_CONVERGED       =  1,   /* 保留给二期单值便捷入口；v1 的 Step 用 out_result */
    GEBT_INVALID_ARGUMENT    = -1,   /* 输入自相矛盾 */
    GEBT_OUT_OF_RANGE        = -2,   /* 索引/数值域越界 */
    GEBT_INVALID_STATE       = -3,   /* 时序/对象状态（moved-from、未 save 就 restore） */
    GEBT_SIZE_MISMATCH       = -4,   /* 调用方缓冲不足 */
    GEBT_LINEAR_SOLVE_FAILED = -5,   /* Assembler::Solve 返回 false */
    GEBT_OOM                 = -6,
    GEBT_INTERNAL            = -7,
    GEBT_MODEL_FROZEN        = -8    /* finalize 之后的 model_add_*；新码，向后兼容追加 */
};
```

`-1..-8` 与 `+1` 永不变义、不复用；新错误从 `-9` 起追加，新非错误状态从 `+2` 起追加。
`gebt_abi_version()` 返回 `GEBT_ABI_VERSION`（**0x00010002**），返回类型 `size_t`；跨界描述符首字段
`size_t struct_size; size_t abi_version;`（16 B），字段只追加。

v1.2 在 v1.1 之上**只追加**：`gebt_beam_input` 尾部加 `ref_twist_s` / `ref_twist` / `n_twist`
（360→384 B），`gebt_constraint.kind` 追加 5（SphericalJoint，3 行）与 6（RevoluteJointTorque，
5 行 + 扭矩）且**布局不变**（仍 160 B），新增四个入口函数（矩阵维度、结构矩阵两段式拷贝、节点初速、
节点加速度；见下）。更早的 v1.1 在 v1.0 之上追加：`root_velocity_sets_acceleration`（352→360 B）、
`control`（152→160 B）、`gebt_mass_element`/`gebt_spring_element` 与四个入口函数。

v1.0/v1.1 调用方的描述符更小且 `abi_version` 不符，会在每个 `add_*`/`set_*`/`step` 入口被
`GEBT_INVALID_ARGUMENT` 拒绝；v1 未发布，因此没有兼容负担，重新编译即可。

### v1.2 能力（结构不变的部分）

- **参考扭转**：`gebt_beam_input.ref_twist_s[i]`（参数站位，[0,1]）/ `ref_twist[i]`（绕材料 1 轴的
  扭转角，rad）/ `n_twist`（0 = 无扭转），映射到 `BeamBuilder::AddRefAxisTwist`。扭转由门面作用在
  **截面矩阵**上（每个实际积分截面 RCR^T），不写入节点参考姿态；站位在 [0,1] 内且严格递增的校验由
  门面在 finalize 做（站间分段线性、两端外取端值，通常给 `{0,1}`），C 层只查 `n_twist>0` 时指针
  非 NULL。
- **kind 5 SphericalJoint**：3 行位置残差，`node_a`=base、`node_b`=target；`axis`/`offset`/
  `prescribed_*`/`derive_offset` 全部忽略（核心的 6→3 DOF 重载没有 offset 参数，X0 始终按参考几何推导）。
- **kind 6 RevoluteJointTorque**：5 行铰 + 绕 `axis`、作用于 target 节点的扭矩；`axis`/`control`
  是初值，`derive_offset`/`offset` 语义同 RevoluteJoint；运行期用
  `gebt_system_set_constraint_control` 改扭矩（每步读指针，不重建模型）。plain RevoluteJoint（kind 3）
  没有控制槽，该 setter 对其返回 `-2`。
- **结构矩阵导出**：`gebt_system_matrix_dimension` 返回 `n_system_dofs`（= 6 × 节点数），
  `gebt_system_copy_structural_matrices` 两段式导出 M/K/C：三个指针全 NULL 只回填 `*n`；否则每个
  缓冲需 `n*n` 个 double（`capacity_each`），不足返回 `-4` 且 `*n` 给出维度。矩阵是**结构块**：
  n×n、行主序、含被约束节点行列、不含约束块、不消元（与门面 `GetMassMatrix/GetStiffnessMatrix/
  GetDampingMatrix` 逐元素一致）。刚度是当前状态的切线。
- **节点初速/加速度**：`gebt_system_set_node_velocity` / `gebt_system_set_node_acceleration` 直接写
  当前 State（门面 `SetNodeVelocity`/`SetNodeAcceleration`），用于首步之前的自定义初值；属于 State，
  因此 save/restore 覆盖它；节点越界 → `-2`。

### 结构体（v1.2 冻结）

| 类型 | 大小 | 说明 |
|---|---|---|
| `gebt_header` | 16 B | `size_t struct_size, size_t abi_version`，仅描述符使用 |
| `gebt_pose` | 56 B | `[x,y,z,qw,qx,qy,qz]`，q 为 w 首 |
| `gebt_matrix6` | 288 B | `double m[6][6]`，行主序 `m[行][列]` |
| `gebt_node_input` | 216 B | `x0[7], u0[7], v0[6], vd0[6], s` |
| `gebt_node_data` | 264 B | `id(size_t), position[7], displacement[7], velocity[6], acceleration[6], loads[6]`（共 32 double） |
| `gebt_node_loads` | 48 B | `loads[6]`，全局系，赋值为 `SetLoads` 语义 |
| `gebt_section` | 600 B | header + `s` + 满 36 质量 + 满 36 刚度 |
| `gebt_beam_input` | 384 B | header + 引用轴/截面/求积/阻尼/根边界 + `root_velocity_sets_acceleration`（@352）+ `ref_twist_s`（@360）/`ref_twist`（@368）/`n_twist`（@376），v1.2；逐字段 offset 见 arrays 文档 |
| `gebt_constraint` | 160 B | header + 约束定义（`kind` 0..6）；`control` 为 RotationControl 的初始角度 / RevoluteJointTorque 的初始扭矩（v1.2 扩 kind，布局未变） |
| `gebt_mass_element` | 312 B | header + `node` + 材料系 6×6 质量矩阵 `M_star`（行主序），v1.1 |
| `gebt_spring_element` | 48 B | header + `node0`/`node1`/`stiffness`/`undeformed_length`，v1.1 |
| `gebt_params` | 96 B | `dynamic/static_load_bisection, dt, rho_inf, atol, rtol, max_iter, static_load_retries` |
| `gebt_step_result` | 80 B | `converged, iterations, solve_attempts, load_factor, linear_solve_failed, err_buf/err_cap/err_len` |

所有整型字段都是 `size_t`（尺寸因此按 64 位 `size_t` 计；v1 不承诺 32 位平台），函数状态返回值是
`int`。

**行主序**：`gebt_matrix6` 与 `api::Matrix6`（行主序嵌套 array）可 memcpy；`api::Matrix6 → Eigen Mat6`
必须显式转置一次（Eigen 默认列主序）。转换只发生在 `gebt::api` 边界。

### 函数族（v1.2）

```c
/* model：单线程构建；finalize 冻结 */
gebt_model_create / destroy / clone
gebt_model_add_beam(desc, size_t* body) / add_constraint(desc, size_t* id)
                                                   /* add_beam 消费 twist 数组；add_constraint 接受 kind 0..6 */
gebt_model_add_node(desc, size_t* id)              /* v1.1：独立节点，id 为最终全局 id */
gebt_model_add_mass_element(desc) / add_spring_element(desc)   /* v1.1：点质量 / 轴向弹簧 */
gebt_model_set_gravity / num_nodes
gebt_model_finalize

/* system：每次求解一份；可由同一 model 建多个，互不共享 */
gebt_system_create / destroy
gebt_system_step
gebt_system_set_node_load / set_node_loads / add_node_loads   /* node/id 均为 size_t */
gebt_system_get_node_states            /* (out, first, count, stride_bytes) */
gebt_system_set_node_velocity / set_node_acceleration  /* v1.2：节点初速/加速度，写当前 State */
gebt_system_set_prescribed             /* 按约束 id(size_t) 更新 u[7] */
gebt_system_set_constraint_control     /* v1.1：RotationControl 角度(rad)；v1.2 起也接受 kind 6 的扭矩(N·m) */
gebt_system_get_constraint_loads
gebt_system_matrix_dimension                       /* v1.2：n_system_dofs = 6*节点数 */
gebt_system_copy_structural_matrices               /* v1.2：两段式导出 M/K/C（n×n 行主序结构块） */
gebt_system_save / restore
gebt_system_num_nodes / num_constraint_rows / time / time_step_index
```

**相对两份备忘的裁决**（避免实现时踩到）：

1. handle 备忘草图里的 `GEBT_ERR_*` 全部改为上表 `GEBT_*`（`ERR_ARG→INVALID_ARGUMENT`、
   `ERR_RANGE/NOT_FOUND→OUT_OF_RANGE`、`ERR_STATE→INVALID_STATE`、`ERR_MODEL_FROZEN→MODEL_FROZEN`、
   `ERR_OOM→OOM`、`ERR_INTERNAL→INTERNAL`）。
2. 节点状态读取挂在 **system**（不是 model）：`gebt_system_get_node_states`；节点载荷写入同理
   `gebt_system_set_node_load(s)`。model 只负责几何/拓扑/约束。
3. 结构体统一命名：输入用 `gebt_node_input`，输出用 `gebt_node_data`（= `api::NodeData` 的
   C 版，32 double + id）。
4. `gebt_system_get_nodes(buf, cap, n)` 的写法作废，统一为 `(out, first, count, stride_bytes)`，
   便于 numpy `arr[::k]` 直写。

## 2. 实现状态

- **2026-12-02**：C ABI **v1.2** 已实现：`GEBT_ABI_VERSION` **0x00010002**。`gebt_beam_input` 尾部
  追加 `ref_twist_s`（@360）/`ref_twist`（@368）/`n_twist`（@376），360→**384 B**；
  `gebt_constraint.kind` 扩到 5（SphericalJoint，3 行，忽略 axis/offset/prescribed_*/derive_offset）
  与 6（RevoluteJointTorque，5 行 + 扭矩，`control` 为初值，`gebt_system_set_constraint_control`
  逐步改；plain kind 3 仍返回 -2），布局不变（160 B）；新增
  `gebt_system_matrix_dimension`（= `n_system_dofs` = 6×节点数）、
  `gebt_system_copy_structural_matrices`（两段式：三指针全 NULL 只回填 `*n`；否则每个缓冲需 `n*n`
  double，不足 `-4`；M/K/C 行主序、n×n、结构块不消元、与门面 getter 逐元素一致）、
  `gebt_system_set_node_velocity`/`gebt_system_set_node_acceleration`（写当前 State，node 越界 -2）。
  `_Static_assert`/`static_assert` 与 `capi_header_c11` 同步。新增 `capi_v12`：C ABI 与 C++ 门面
  构建同一模型逐步对比——球铰（行数增量 3）与关节扭矩（逐步改扭矩）各 5 步动态、90° 参考扭转
  3 步静态（与不带 twist 的模型端部位移差 ~0.12，证明 twist 真正生效）、结构矩阵（n=30，M/K/C
  逐元素相对误差）与节点初值，最差 **0.0**（容差 1e-12）；版本/尺寸/kind 5、6 接受、7 → -1。
  `ctest` **40/40**（含 `capi_header_c11`）。Python 镜像/parity 已同步到 v1.2：新增
  `xval_heavy_top`/`xval_heavy_top_regression`（球铰 + 质量元 + 重力）、`xval_generator_torque`
  （kind 6 扭矩）与 `xval_beam_damping`（结构矩阵导出求模态 + 节点初速）四个 CASE，
  `pytest` **114 passed / 1 skipped**（唯一 skip 为 `xval_iea15mw`，原因是离散化缺口）、13 个
  golden 严格复现、`test_parity.py` 对比 **22** 个静态/动态算例（21 个 0.0，
  `xval_beam_damping` 1.6e-15，来自 numpy 与 Eigen 两套特征解）。
- **2026-12-02**：C ABI v1.1 已实现：新增 `gebt_model_add_node`（消费此前一直未被使用的
  `gebt_node_input`；独立节点编号 0..n-1，位于梁节点之前）、`gebt_model_add_mass_element`、
  `gebt_model_add_spring_element`、`gebt_system_set_constraint_control`；`gebt_beam_input` 尾部追加
  `root_velocity_sets_acceleration`（352→360 B），`gebt_constraint` 尾部追加 `control` 且 `kind` 扩到
  RotationControl（4，152→160 B）；新增 312 B `gebt_mass_element` 与 48 B `gebt_spring_element`。
  `_Static_assert`/`static_assert` 与 `capi_header_c11` 同步。新增 `capi_elements`：C ABI 与 C++
  门面构建同一模型逐步对比（质量-弹簧 20 步、RotationControl 10 步与控制角 0.3 的初值，最差
  **0.0**），初值两模式（velocity-only vs 刚体场）与解析式 `ω×(ω×r)` 的最差误差 **0.0**；
  `capi_contract` 补 v1.0 描述符拒绝路径。`ctest` **38/38**。
- **2026-12-02（Python 镜像/parity 同步 v1.1）**：`bindings/python` 已升到 v1.1 布局（360 B
  `BeamInput`、160 B `Constraint`、216 B `NodeInput`、312 B `MassElement`、48 B `SpringElement`），
  新增 `Model.add_node`/`add_mass_element`/`add_spring_element`、`gebt.RotationControl`、
  `System.set_constraint_control` 与 `add_beam(root_velocity_sets_acceleration=...)`。Python
  测试 **92 passed / 5 skipped**：9 个 `xval/*.tsv` golden 按各自 `atol/rtol` 严格复现（此前
  skip 的 `xval_rotating_beam`、`xval_massless` 因 velocity-only 初值恢复严格比对），
  `test_parity.py` 经 `build/gebt_state_dump` 对比 18 个静态/动态算例，每个分量差 **0.0**。
- **2026-12-01**：`gebt::api` 门面（v1：梁 + 4 种约束）已实现并验收：`ctest` 37/37，
  facade 复现 `dynamic_composite` golden（5.3e-10），4 种约束与低层构造逐位一致。
  下一步：C 头 + 薄壳（本文件第 1 节），再 Python ctypes。
- **2026-12-01 修订**：C ABI 整型统一为 `size_t`（状态仍是 `int`），描述符类型名去掉后缀
  （`gebt_beam_input`/`gebt_section`），删除为凑固定布局而加的 `reserved` 字段；v1 只承诺 64 位
  平台。尺寸随之重算：`gebt_header` 16、`gebt_section` 600、`gebt_beam_input` 352、`gebt_params`
  96、`gebt_step_result` 80、`gebt_constraint` 152（`gebt_constraint` 同时补上版本头）；
  `_Static_assert`/`static_assert`、两个 capi 测试与四份设计文档已同步，`ctest` 36/36。
- **2026-12-01**：C ABI v1 已实现：`include/gebt/gebt_c.h` + `src/api/c_api.cpp`（两级 handle、
  边界单点 `Guard` 异常转码、per-handle 两段式 `last_error`、`finalize` 冻结、system 独立构建与
  约束重放）。`ctest` 36/36：`capi_single_beam` 经 C ABI 复现 `dynamic_composite` golden
  （最差 5.33e-10），`capi_contract` 覆盖码表/冻结/多 system 独立/save-restore/4 种约束，
  `capi_header_c11` 用 `gcc -std=c11 -fsyntax-only` 验证纯 C 头。下一步：Python ctypes。
- **2026-12-02**：Python API v1 已实现（`bindings/python/gebt/`，纯 ctypes + numpy）：
  `Model`/`System`/`Simulation`、264 B `NODE_DTYPE` 结构化数组与 `read_node_states(out=)`
  零分配路径、状态码→异常（含 per-handle 两段式 `last_error`）、惰性库加载。pytest 全绿；
  `dynamic_composite` golden 经 Python API 复现最差 5.3e-10。C++/C ABI 未改动，`ctest` 仍 36/36。

## 3. 实现顺序与工作量（估）

1. **`gebt::api` facade 实现**（前置，~1000–1500 行）：`InterfaceBuilder::Build` → `BeamInterface::Impl`
   持有 Model/Beams/State/Sparsity/λ/参数/save；补齐声明到现有核心能力（RotationControl、3 行球铰、
   revolute 扭矩、Mass/Spring 元素）。验收：把 14 个 xval 用例改成经 api 驱动，golden 仍逐一通过。
2. **C ABI 薄壳 + `include/gebt/gebt_c.h`**（~600–900 行 C++ + 200 行头）：按本文件命名；
   所有入口 `extern "C"` + `Guard` 转码；`nm -D` 只导出 `gebt_*`。
3. **Python 包**（~300 行）：ctypes；`Simulation` 持有 model+system；`(N,)` structured dtype
   （264 B）读写；状态码→异常；`close()` 幂等；pytest 复用 14 个 golden。
4. **打包**：CMake `install()`/`VERSION`/`SOVERSION`/符号可见性；scikit-build-core +
   `py3-none-manylinux_2_28_x86_64` 单轮子（ctypes 不绑定 CPython ABI）。

## 3. 与 kynema-fmb 的关系

- 内核轨对齐：两级 ABI 对应 kynema `Model::CreateSystem*`（按值快照语义一致）。
- 库轨对齐：Python `Simulation` 对应 kynema `BladeInterface` 的单对象体验。
- 必要偏移：错误通道由异常改为状态码；libgebt 把 layout+CSR 放进 model 并显式 finalize
  （kynema 在 `CreateSolver` 时成型）；λ 与 State 一起 save/restore（kynema 的 rollback 不带 λ）；
  `Constraint::output` 在 model 内靠快照隔离（kynema 在 per-system Constraints 里）。
- 非目标：netcdf/Outputs、HostState/设备后端、aero/controller；输出走 `get_node_states` 拷贝查询。

## 4. 验收清单（ABI 层）

- [ ] `nm -D` 只导出 `gebt_*`（无 `gebt::` C++ 符号、无 Eigen 模板外泄）。
- [ ] 同 model 建两个 system 交替 step，与两个独立单 system 逐位一致。
- [ ] `model_destroy` 后已建 system 继续可用且结果不变；finalize 后 `add_*` 返回 `-8`。
- [ ] save → step → restore → step 与直接 step 等价（λ 一并回滚）。
- [ ] 两线程各 step 一个 system，结果与串行一致，TSan 干净。
- [ ] 非收敛 step 返回 `GEBT_OK` + `converged=0`；`linear_solve_failed` 可观测。
- [ ] 旧描述符（v1.0 `struct_size` 352/152、v1.1 `gebt_beam_input` 360，或 `abi_version` 0x00010000/0x00010001）被 `-1` 明确拒绝（v1 未发布）；缓冲不足返回 `-4` 且给出所需长度（结构矩阵给维度，其余给长度）。
- [ ] 14 个 xval golden 经 C ABI + Python 全绿；非对称 6×6 矩阵行列主序一致性测试通过。
      （现状：14 个由 ctest 门禁；其中 13 个经 Python API 严格复现，C++ 门面 vs Python 的
      parity 覆盖 22 个静态/动态算例、21 个逐位一致 + `xval_beam_damping` 1.6e-15；唯一
      Python skip 是 `xval_iea15mw`（离散化缺口），见 `mirror_dynamic.SKIPPED`。）
