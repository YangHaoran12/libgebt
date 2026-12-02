# C ABI handle 粒度设计

> 范围：`include/gebt/api/` 之上 C ABI 的句柄粒度。只设计，不改代码。
> **命名、状态码与结构体以 [abi_overview.md](abi_overview.md) 为准；本文件里的草图已按该文对齐。**行号对应 libgebt `dev` 分支与只读镜像 `/home/yhr/BYU/.refcode/.refsrc/kynema-fmb-be5bd1b-src`（kynema `be5bd1b`）。

## 结论

- **推荐两级**：`gebt_model`（`finalize` 前可写、之后冻结）+ `gebt_system`（每次求解一份 State/Beams/λ/参数/存档）。C ABI 不提供单 simulation handle。
- 单 handle 只保留在**绑定层**：Python/Julia 的 `Simulation` 内部持有 `model + system`。这与 kynema 同构（内核轨 `Model::CreateSystem*`，`model/model.hpp:642,659`；库轨 `BladeInterface`，`blade_interface.hpp:19-69`），不是折中。
- 理由一（结构对齐）：内核已经是"只读 `Model` + 可变 `State`/`Beams`/`lambda`/`StepParameters`"（`beams.hpp:58`、`state.hpp:49`、`step.hpp:42-53`）；两级 ABI 是该自由度的直译，单 handle 会把只读部分一并私有化，"一 model 多 system"无从表达。
- 理由二（所有权）：λ、State、StepParameters、state_save、Beams 都只在一次求解内有意义；放进 system 后，回滚、参数扫描、Monte Carlo、存档都无需复制内核对象，模型只构建/校验一次，N 个 system 从它派生。
- `system_create` 对 model 做**快照**（深拷贝），不借用：内核把随系统变化的量留在 Model 里（`Constraint::control` `model.hpp:103`、`prescribed_u/q` `:101-102`、mutable `output` `:110`、初值 `Node::v0/vd0` `:22-23` 经 `InitFromModel`），共享一份 Model 时它们无法按 system 独立；`output` 又在每步末被写（`src/step/step.cpp:107`），借用会让并发 step 竞争。代价是每 system 一份 Model（含 CSR，KB–MB 量级），换来无悬空与并发确定性。
- 生命周期：system **不引用** model，`model_destroy` 可在 system 存活时调用；model 冻结后写操作一律 `GEBT_MODEL_FROZEN`。
- 版本化与错误：选项/描述/结果结构体首字段带 `struct_size` + `abi_version`（只追加；`gebt_node_input`/`gebt_node_data` 这类数组叶子类型 v1 冻结，扩展用新结构+新函数），错误走 `gebt_status` 返回码不抛异常；λ、`StepParameters`、state_save 绝不以裸指针出现，只提供值拷贝。
- 代价：C 侧每次仿真多 2–3 个调用；每 system 多一份 Model；需新增 C++ `System` 支撑类型（`api/` 目前只有单对象 facade）；C ABI 不复刻 facade 的"Build 后加约束"相位（见风险 6）。

## 方案对比

| 维度 | A：单 simulation handle | B：两级 model + system（推荐） |
|---|---|---|
| 调用方代码量 | 每仿真 1 create + N step + 少量 get，约 4–6 调用；但换初值/换参数必须重建整个 handle | 构建期 5–8 个 add + finalize，每 system 1 create + step；单系统多 2–3 调用，N 系统时摊薄 |
| 多实例/一模型多系统 | N 个 handle = N 份 Model+Beams+CSR，构建与内存 ×N；单 handle 内回滚靠 Save/Restore，分叉必须 clone 整句柄（需新增函数） | 1 个冻结 model → N 个 system，各自 State/λ/参数/存档；回滚=restore，扫描/Monte Carlo=多 system，模型只建一次 |
| 多体组合（多梁/质量/弹簧/关节） | 一个 Model 内可以多体，但"加约束"与"首次 step"的相位是隐式的（facade 已写成"Build 后、首步前"，`interface.hpp:286-306`） | 组合期与求解期显式分离：add_* 全在 `model_finalize` 前，finalize 即拓扑冻结，多体组合无隐式重建 |
| 内存与生命周期 | 单所有者，destroy 释放一切，无跨句柄引用；最省心，但每个仿真一份全部 | 每 system 多一份 Model（含 CSR）；model 可先于 system 销毁；system 之间零共享，语义清晰 |
| ABI 增长与函数数 | 约 20 个 `gebt_sim_*`；新能力（输出/线性化/矩阵导出）继续挂同一前缀，无法表达"每系统"维度 | 约 9 个 `model_*` + 11 个 `system_*`，与内核对象 1:1；新增能力落在对应层，`struct_size` 只追加尾部 |
| 错误面（悬空/阶段） | 无 model-system 关系错误；但 finalize 后改模型在 handle 内部不可见，只能给"首步前/后"的模糊判据 | 显式 `GEBT_MODEL_FROZEN`；无悬空 model 这一类错误；需文档写明 system 是快照、改 model 不影响已建 system |
| 线程安全与并行 | 不同 handle 天然独立；同 handle 无法并行（也无收益） | 不同 system 可并行 step（快照 + Model 只读），是选快照而非借用的直接原因；借用版会被 mutable `output` 破坏 |
| 与 C++ `api/` 映射 | 1:1 对应 `BeamInterface`（`interface.hpp:124-357`），C 层≈`unique_ptr<BeamInterface>`+字段转换，零新类型 | 需新增 C++ `System`（Model 副本+Beams+State+λ+Parameters+save），即把 `tests/cantilever.cpp:88-95` 的 `Finalize→Build→InitFromModel→λ` 四步对象化 |
| Python/Julia 易用性 | 最自然，一个对象一个仿真；但多仿真只能多次 create | C 侧机械、可组合；绑定层包一个 `Simulation(model, system)` 即同时拿到易用性与多实例；Julia `ccall` 同理 |
| 未来扩展（输出/线性化/矩阵） | 输出可挂 handle（kynema 的 `Outputs` 就在 `BladeInterface`，`blade_interface.hpp:68`）；但两系统耦合或不同参数并行必须 clone | 输出/矩阵导出挂 `system_*`（`step::ExtractSystemMatrices` 已有，`step.hpp:37-38`），网格导出挂 `model_*`；多 run 输出天然分开 |
| 内核语义贴合 | 需隐藏 Model，等于再造一个与内核不同粒度的对象；"finalize 后不可变"退化为调用约定 | 与 `Model::CreateSystem*` 同粒度；kynema 的 `CreateSystem` 本身也是按值快照，语义一致（见下节） |

> **状态（2026-12-01，含同日类型修订）**：本节的 C 草案已在 `include/gebt/gebt_c.h` 中实现
> （v1，梁 + 4 种约束），实现细节与最终命名以 `docs/abi_overview.md` 与头文件为准；下面保留
> 起草时的草案作对照。**整型与命名以 `gebt_c.h` 为最终答案：所有结构体整型字段与函数整型参数
> 一律 `size_t`，唯一例外是状态返回 `int`；v1 只承诺 64 位平台（`sizeof(size_t)==8`）**。草案
> 代码块的整型已按此改写，结构体名也换成最终名字（`gebt_beam_input`/`gebt_section` 等）。

## 推荐方案与 C 草案

```c
/* gebt_c.h —— 草案（最终以 include/gebt/gebt_c.h 为准）。返回值缓冲区由调用方提供，容量不足时
 * 返回长度要求。整型字段一律 size_t（状态返回 int）；v1 只承诺 64 位平台。 */
#define GEBT_ABI_VERSION 0x00010001u  /* v1.1 */
typedef struct { size_t struct_size; size_t abi_version; } gebt_header;

/* 状态码见 abi_overview.md / abi_error_model.md；冻结、只追加。 */
typedef int gebt_status;   /* 0 成功；<0 错误；>0 非错误状态 */

typedef struct gebt_model  gebt_model;   /* 几何/拓扑/约束；finalize 前可写 */
typedef struct gebt_system gebt_system;  /* Model 快照 + Beams + State + λ + 参数 + state_save */

typedef struct { double x0[3], q0[4], u0[3], qu0[4], v0[6], vd0[6], s; } gebt_node_input; /* v1 冻结 */
typedef struct { size_t id; double position[7], displacement[7], velocity[6],
                 acceleration[6], loads[6]; } gebt_node_data;                          /* v1 冻结 */
typedef struct { gebt_header h; double s, mass[36], stiffness[36]; } gebt_section;
typedef struct { gebt_header h; const size_t *node_ids; size_t n_nodes;
                 const gebt_section *sections; size_t n_sections;
                 const double *quad_xi_w; size_t n_qp; double mu[6]; } gebt_beam_element;
typedef struct { gebt_header h; size_t node; const double *m6; } gebt_mass_element;
typedef struct { gebt_header h; size_t kind; size_t node_a, node_b;   /* Fixed/Prescribed/Rigid/Rev */
                 double offset[3], axis[3], prescribed_u[3], prescribed_q[4];
                 size_t derive_offset; } gebt_constraint;
typedef struct { gebt_header h; double gravity[3]; } gebt_model_opts;
typedef struct { gebt_header h; size_t dynamic, static_load_bisection;  /* 1=step::Step, 0=SolveStep */
                 double dt, rho_inf, atol, rtol; size_t max_iter, static_load_retries; } gebt_params;
typedef struct { gebt_header h; size_t converged; size_t iterations, solve_attempts;
                 double load_factor; double *err_buf; size_t err_cap; size_t *err_len; } gebt_step_result;

/* ---- model：单线程构建，finalize 后冻结 ---- */
gebt_status gebt_model_create(const gebt_model_opts *, gebt_model **out);
gebt_status gebt_model_add_node(gebt_model *, const gebt_node_input *, size_t *id);
gebt_status gebt_model_add_beam_element(gebt_model *, const gebt_beam_element *);
gebt_status gebt_model_add_mass_element(gebt_model *, const gebt_mass_element *);
gebt_status gebt_model_add_spring_element(gebt_model *, size_t n0, size_t n1, double k, double l0);
gebt_status gebt_model_add_constraint(gebt_model *, const gebt_constraint *, size_t *id, size_t *row);
gebt_status gebt_model_finalize(gebt_model *);        /* layout+CSR 一次成型，可被 N 个 system 复用 */
gebt_status gebt_model_clone(const gebt_model *, gebt_model **out);  /* 返回未 finalize 的可写副本（改 BC/拓扑后重 finalize） */
gebt_status gebt_model_destroy(gebt_model *);         /* 不回收已建 system 的快照；NULL 安全 */

/* ---- system：每次求解一份，可由同一 model 建多个 ---- */
gebt_status gebt_system_create(const gebt_model *, const gebt_params *defaults, gebt_system **out);
gebt_status gebt_system_step(gebt_system *, const gebt_params *override /*NULL=defaults*/,
                             gebt_step_result *);
gebt_status gebt_system_set_node_load(gebt_system *, size_t node, const double loads[6]);
gebt_status gebt_system_get_node_states(const gebt_system *, gebt_node_data *out,
                                        size_t first, size_t count, size_t stride_bytes);
gebt_status gebt_system_set_prescribed(gebt_system *, size_t constraint, const double u[7]);
gebt_status gebt_system_set_control(gebt_system *, size_t constraint, double value);
gebt_status gebt_system_get_constraint_loads(const gebt_system *, double *buf, size_t cap, size_t *n);
gebt_status gebt_system_save(gebt_system *);          /* 快照 State + λ；Step 内部二分不干扰它 */
gebt_status gebt_system_restore(gebt_system *);
gebt_status gebt_system_get_matrices(const gebt_system *, gebt_header *req, void *out); /* v1.1 预留 */
gebt_status gebt_system_destroy(gebt_system *);
```

## 生命周期与所有权规则

- 前缀即所有者：`model_*` 只碰 model，`system_*` 只碰 system；`system` 不持有 model 指针，构造后两者无关。
- `gebt_model_create` 成功后 model 可写；`gebt_model_finalize` 成功后任何 `model_add_*` 返回 `GEBT_MODEL_FROZEN`；`model_destroy` 在任一时点合法，已建 system 继续可用。
- `gebt_system_create` 原子完成四步：Model 深拷贝 → `Beams::Build` → `State::InitFromModel` → 按 `layout.n_constraint_dofs` 分配 λ（`src/model/model.cpp:206-263`、`beams.hpp:58`、`state.hpp:49`）。失败不返回半初始化句柄。
- λ：system 私有 `std::vector<double>`，对外只经 `get_constraint_loads` 拷贝；`save/restore` 覆盖 λ。
- control 信号（revolute 力矩 / rotation-control 角）归 system：model 只存约束定义，system 创建时把每条 `Constraint::control` 重绑到自己的稳定存储，`system_set_control(id, value)` 只改本 system；同一 model 的不同 system 可有不同 control 值。
- `StepParameters`：`system_create` 的 `defaults` 为默认值，`system_step` 的 `override` 逐次生效（对应 `SolveStep(..., const StepParameters&)`，`step.hpp:42`）；改 `dt` 的物理一致性由调用方负责。注意 `static_load_bisection=1` 且 `static_load_retries=0` 时内核按 kynema 语义直接返回未收敛而不求解（`src/step/step.cpp:145-151`）。
- state_save：`save` 前 `restore` 返回 `GEBT_INVALID_STATE`；与 kynema 的 `SaveState/RestoreState`（`blade_interface.hpp:44-48`）同义。
- 不收敛不是错误：`converged=0` + `load_factor` 且 `gebt_status=GEBT_OK`，只有非法调用才非 OK（对齐 `api/types.hpp:105-115` 的错误策略）。

## 与 kynema-fmb 的偏移

- 两轨对照。内核轨：`Model::CreateBeams/CreateElements/CreateState/CreateConstraints`（`model/model.hpp:227,445,465,629`）、`CreateSystem`（`:642`）、`CreateSystemWithSolver`（`:659`）；DoF 表与 CSR 由 `CreateSolver`（`:43-63`）一次成型，全为返回值语义、无句柄。库轨：`BladeInterface` 构造时一次串起 `model→blade→state→elements→constraints→solver→state_save→host_state`（`blade_interface.cpp:11-34`，成员见 `blade_interface.hpp:57-69`），之后只有 Step/Save/Restore/SetRootDisplacement/`Blade()`；`TurbineInterface` 同构（`turbine_interface.hpp:147-164`）。
- 对应关系：libgebt 的两级 C ABI ≈ kynema 内核轨；推荐的 Python 单对象 ≈ kynema 库轨；`gebt::api::BeamInterface` 是库轨的 C++ 版，因此 C ABI 取内核轨不与它冲突。
- **不是偏离**：kynema 的 `CreateSystem` 返回 tuple<State,Elements,Constraints>，本身就是一份按值快照——之后继续改 Model 再 `Create*` 会得到独立系统。libgebt 的 `system_create` 快照与此语义一致。
- 偏离一：libgebt 把 layout+CSR 放进 Model（`model.hpp:184-192`）并只算一次；kynema 的 dof/CSR 属于 system 构建。后果：必须显式暴露 `finalize` 相位和冻结错误码。
- 偏离二：λ 在 libgebt 是独立向量、与 State 一起 save/restore；kynema 的 λ 在 Constraints 里、rollback 不覆盖它（`interface.hpp:151-158` 记录了这一点）。这是修正而非对齐。
- 偏离三：`Constraint::output` 在 kynema 是 per-system 的 Constraints 成员（`constraints/constraints.hpp:59`），libgebt 放在 Model 里并标 mutable（`model.hpp:105-110`）；靠快照隔离。
- 偏离四：无 HostState/设备后端/`Outputs`（`blade_interface.hpp:67-68`）；输出走 `system_get_nodes` 等拷贝函数。kynema 的 netcdf 写在库轨单 handle 内部，libgebt 把它降为 system 级查询。

## 风险与验收清单

1. **finalize 后改 model 无防护**：`AddNode`/`AddBeamElement` 不检查 `finalized_`（`src/model/model.cpp:69-79`），`Finalize()` 幂等返回旧 layout（`:206-209`）。若 ABI 不拦，会产生 dof 表与节点数不一致的 system，静默错解。必须在 C 层设 frozen 标志。
2. **Model 拷贝里的裸指针**：`Constraint::control` 是 `double*`（`model.hpp:103`），拷贝 Model 只拷指针。`system_create` 必须把每条 control 重绑到 system 自己的稳定存储（`std::deque<double>` 或 `unique_ptr` 数组，**不能**用会扩容的 `vector<double>`），否则出现跨 system 串写或悬空。
3. **线程安全结论的条件**：快照 + Model 只读 → 不同 system 并行安全。若将来改借用（省内存的 v2），必须先把 `Constraint::output` 移出 Model（当前每步末写，`step.cpp:107`），否则 TSan 报竞争。
4. **快照不是视图**：改 model 不影响已建 system；gravity 在 `Beams::Build` 时被复制进单元视图（`beams.hpp:22-25`），运行期改 `Model::gravity` 对已有 system 无效。文档必须写明。
5. **ABI 兼容策略**：结构体只追加尾部字段（按 `struct_size` 解析，新库接受旧尺寸结构）、函数只增不改、枚举只追加；`.so.1` + soname。CMake 目前没有 `install()` 规则，需先补（现有只有 build 目标与 `BUILD_SHARED_LIBS` 选项）。
6. **与 C++ facade 的相位冲突**：`BeamInterface::AddConstraint` 允许 Build 之后加约束（`interface.hpp:286-306`），但 `Model::Finalize` 一次性，facade 实现只能重建 Model 或改核心。C ABI v1 采用"finalize 前加"，把该问题挡在 ABI 外。
7. 验收：同 model 两 system 交替 step 与两个独立单 system 逐位一致；`model_destroy` 后 step 已建 system 不崩溃且结果不变；finalize 后 add 返回 `GEBT_MODEL_FROZEN`；save→step→restore→step 与直接 step 等价；两线程各 step 一个 system 与串行一致且 TSan 干净；旧尺寸结构调用新库返回 OK；非收敛 step 返回 `GEBT_OK`+`converged=0`。
