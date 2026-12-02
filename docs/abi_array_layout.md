# C ABI 数组与内存布局

> **修订（2026-12-03，ABI v1.3）**：在 v1.2 之上只追加——`gebt_beam_input` 尾部加 `nodes`（@384）/
> `n_nodes`（@392）/`quadrature`（@400）/`n_quadrature`（@408），384→**416 B**；新增值类型
> `gebt_quadrature_point { double xi; double weight; }`（16 B，xi@0/weight@8）。`n_nodes >= 2`
> 时该 body 走**显式几何**：`nodes` 是 AoS 的 `gebt_node_input` 数组（216 B，含元素参数坐标 `s`），
> `quadrature` 是 `{xi∈[-1,1], weight}` 数组，两者逐项照用；`n_nodes == 0` 仍是拟合路径。
> **没有新增/改名函数**。版本号 `0x00010003`。
>
> **修订（2026-12-02，ABI v1.2）**：在 v1.1 之上只追加——`gebt_beam_input` 尾部加 `ref_twist_s` /
> `ref_twist` / `n_twist`（360→384 B）；`gebt_constraint.kind` 追加 5（SphericalJoint，3 行）与
> 6（RevoluteJointTorque，5 行 + 扭矩），**布局不变**（160 B）；新增结构矩阵导出
> （`gebt_system_matrix_dimension` / `gebt_system_copy_structural_matrices`，`n×n` 行主序、无约束块、
> 不消元）与节点初速/加速度入口（`gebt_system_set_node_velocity` / `set_node_acceleration`）。
> 版本号 `0x00010002`。
>
> **修订（2026-12-02，ABI v1.1）**：在 v1.0 之上只追加——`gebt_beam_input` 尾部加
> `root_velocity_sets_acceleration`（352→360 B）、`gebt_constraint` 尾部加 `control`（152→160 B）、
> 新增 `gebt_mass_element`（312 B）与 `gebt_spring_element`（48 B）；`gebt_node_input` 由
> `gebt_model_add_node` 消费（`s` 字段对独立节点忽略）。版本号 `0x00010001`。
>
> **修订（2026-12-01）**：C ABI 的整型字段统一为 `size_t`（状态返回仍是 `int`），并去掉描述符
> 类型名的后缀（梁与截面现名 `gebt_beam_input`/`gebt_section`）；尺寸与 `offsetof` 已按 64 位
> `size_t` 重算，v1 只承诺 64 位平台。

冻结 `include/gebt/gebt_c.h`（v1.3 已实现；`types.hpp:19-20`）中数组、矩阵与节点缓冲区的布局约定。
**命名与函数签名以 [abi_overview.md](abi_overview.md) 为准**（本文件原先的 `gebt_node_state`/`gebt_model_get_node_states` 已按该文改为 `gebt_node_data`/`gebt_system_get_node_states`）。函数语义与错误码见 [abi_overview.md](abi_overview.md)（历史草案见 [archive/api_design.md](archive/api_design.md)）。证据取自本仓 `include/gebt/*`、`src/system/beam_kernels.cpp`；上游路径 `K = .refsrc/kynema-fmb-be5bd1b-src`、`KT = .refsrc/kynema-fmb-be5bd1b-tests`（相对本仓父目录）。

## 结论

- 6x6 一律 **36 个 double、行主序**（`m[行][列]`，平坦下标 `6*行+列`）；C ABI 不设 21 值入口。21 值只允许出现在高层 Python/Julia 转换里。
- 不是"质量/刚度对称所以 21 够"：`D = diag(mu)·C` 一般不对称，内核按满阵使用；只收上三角等于断言一个实现并不维护的不变量。
- 节点数据一律 **AoS**：`gebt_node_input[]` / `gebt_node_data[]`，记录内字段连续、无填充；批量调用带 `stride_bytes`（0 = 紧凑）。
- 四条语义不能动：四元数 `[w,x,y,z]`；6 元序 `[axial,shear1,shear2,bend1,bend2,torsion]`（运动量 `[vx,vy,vz,wx,wy,wz]`）；`s∈[0,1]`；矩阵行主序。
- Eigen `Mat6` 是列主序，行主序缓冲→`Mat6` 必须转置一次。转换只在 api 层发生，且只有两步：C 结构↔`api::Matrix6` 用 memcpy，`api::Matrix6`↔`Mat6` 用转置。
- **整型只有一种**：所有结构体的整型字段、所有函数的整型参数与出参一律 `size_t`（id、计数、枚举选择器、迭代次数、容量）。唯一例外是调用状态 `gebt_status`，它保持 `int`（0 成功 / 负数错误 / 正数非错误，错误模型依赖符号位）。因此结构体尺寸随字宽变化——这是用户明确选择的简化：**v1 只承诺 64 位平台**（`sizeof(size_t) == 8`，头文件在非 64 位平台上直接 `_Static_assert` 失败）。
- 版本与所有权：`struct_size` 只给描述符（当前是 `gebt_section`、`gebt_beam_input`、`gebt_params`、`gebt_step_result`、`gebt_constraint`、`gebt_mass_element`、`gebt_spring_element`），按节点/元素批量传的记录直接冻结、不带版本头（`gebt_node_input`/`gebt_node_data`/`gebt_node_loads`；扩展=新结构+新函数）；批量输出由调用方分配，库不分配、不保留调用方指针。
- 行/列主序混用**无法在运行时检测**（对称矩阵转置后不变），只能靠命名、文档和"非对称矩阵"一致性测试兜住。
- **结构矩阵导出（v1.2）**：`gebt_system_copy_structural_matrices` 写 3 个**稠密、行主序**的 `n×n`
  double 缓冲（`n = n_system_dofs = 6×节点数`），元素 `(i,j) = buf[i*n + j]`。**不含约束块**、
  不消元（被约束节点的行列保留原值）；调用方提供容量 `capacity_each >= n*n`（每个缓冲），
  三个指针全 NULL 是纯维度查询（只回填 `*n`）。
- **显式几何（v1.3）**：`gebt_beam_input.nodes` 是 `n_nodes` 条 `gebt_node_input` 的 **AoS 连续
  数组**（stride = 216，无 stride 参数；每条的 `s` 是该梁单元内的参数坐标，`[0,1]`、非降），
  `gebt_beam_input.quadrature` 是 `n_quadrature` 条 `gebt_quadrature_point`（16 B）的连续数组，
  即 numpy `(N,2) float64` 可直接映射（`xi = q[:,0]`、`weight = q[:,1]`）；两者都在
  `gebt_model_add_beam` 返回前被拷贝，调用方可立即释放。`n_nodes == 0` 时这两个数组被忽略。

## 6x6 矩阵：36 vs 21

- 事实：输入侧只有满阵：`SectionInput::mass/stiffness` 是 `Matrix6 = std::array<std::array<double,6>,6>`（`inputs.hpp:81-85`、`types.hpp:64`）。上游同形：`Section::mass_matrix/stiffness_matrix`（`K/interfaces/components/beam_input.hpp:39,42`），`BeamBuilder::AddSection` 收同样的嵌套 `std::array`（`K/interfaces/components/beam_builder.hpp:158-160`）。
- 21 值只活在 kynema 的 YAML 驱动层：IEA-15MW 用例把 windIO 的 21 个值手工展开成对称 6x6 再喂接口（`KT/regression_tests/regression/verification/dynamic_IEA15MW_blade_bending.cpp:84-103`）。上游分层是"21 属于输入格式适配，36 属于接口"。
- 阻尼不对称：`Dstar(i,j) = mu[i]·Cstar(i,j)`（`beam_kernels.cpp:166-176`；上游 `K/system/beams/calculate_quadrature_point_damping_values.hpp:159-164`），仅当 `mu` 全零才整块跳过（`beam_kernels.cpp:65-72`）。`mu` 分量不同时 D 不对称，之后以满阵进入 `D·strain_dot` 与切线（`beam_kernels.cpp:206,401-406,431-433`）。
- 质量/刚度物理上对称，内核却不假设：`q.C*q.strain`（`beam_kernels.cpp:197`），`M` 直接读 `M(0,0)`、`M(5,1)`、`M(4,0)`、`M(3:6,3:6)`（`:215-220`），旋转是 `R C R^T`（`:54-63`），没有 `selfadjointView`。非对称输入不被拒绝，原样参与运算。
- Eigen 默认列主序：未定义 `EIGEN_DEFAULT_TO_ROW_MAJOR` 时 `EIGEN_DEFAULT_MATRIX_STORAGE_ORDER_OPTION` 为 `ColMajor`（`Eigen/src/Core/util/Macros.h:24-28`），6x6 取该默认（`Eigen/src/Core/util/XprHelper.h:345-351`），本仓未定义该宏。故 `Mat6::data()[6*列+行] == m(行,列)`，而行主序 C 缓冲是 `buf[6*行+列]`：直接 memcpy 会**转置**。`api::Matrix6` 是行主序嵌套数组，与 C 结构同址可 memcpy；两者之间只差一次显式转置。

**决策：收 36（行主序）。**
1. 语义封闭：36 能表达任意 6x6；库内部确实存在非对称 6x6（`D` 由 `mu` 与 `C` 构造；约束与切线块也不是对称量）。
2. 与上游接口一致，21→36 的展开留在驱动/绑定层，不污染 ABI。
3. 免去冻结一张"21 值 Voigt 索引表"（windIO 的对角在 0,6,11,15,18,20，上三角镜像到下半；换一种文件格式又是另一张表），索引表错了只能以错误答案暴露。
4. "只传 21 + 分开传 mu、让库自己造 D"确实可行，本库正是这么做的（`mu` 在 `BeamInput::damping`，`inputs.hpp:146-148`）。但这只说明 **D 不该由 ABI 表达**，不说明 C 可以只收 21：真实输入会出现非对称 C（实测、带偏置截面），21 通道只能悄悄对称化或报错。
5. 不把"对称性校验"写进 ABI：接受并原样使用，"M/C 应物理对称"是文档约束；需要检查时放在显式调用的调试校验里（`|m_ij-m_ji| > tol·scale` 报警），默认关闭，不属于 ABI 版本语义。
6. 若提供 21 值便捷入口：**只能**是高层转换（一张索引表、一个函数），C ABI 始终收 36；将来导出 D/M/C 同样收 36 行主序。稀疏矩阵不在 v1 ABI（`ExtractSystemMatrices` 返回 Eigen sparse，`step/step.hpp:32-34`；RowMajor 声明见 `assembler.hpp:17`，分解前拷 ColMajor 见 `assembler.cpp:316-321`），导出须另定 CSR/CSC 与索引宽度。

## 节点数组：AoS vs SoA

**事实。** 内部 `State` 是 SoA：`std::vector<Vec3> u`、`std::vector<Quat> r`、`std::vector<Vec6> v, vd, f`，7 元组存成 `(Vec3,Quat)` 两列（`state/state.hpp:22-39`）。上游 kynema 相反：`View<double*[7]> x0,x,q`、`View<double*[6]> v,vd,f`（`K/state/state.hpp:29-38`），对外 `NodeData` 是"一节点一结构"（`K/interfaces/node_data.hpp:22-36`）；libgebt 的 `NodeData` 逐字段照抄（`api/node_data.hpp:42-59`）。

| 维度 | AoS：`gebt_node_data[]` | SoA：每字段一个 `double*` |
|---|---|---|
| numpy | 一个 `(N,)` 结构化视图，`st['position']` 零拷贝但非连续（步长 264） | 每字段 `(N,)` 连续 |
| 喂旧式连续接口 | 整条记录连续，正好是本 ABI 的入参单位 | 单字段连续，可直接喂 `(N,7)` |
| kynema / NodeData | 同构，逐字段转换即可 | 需重组 |
| C 签名 | 一个 `const T*` + `n` + `stride` | 5–7 个指针，各需 stride |

**决策：AoS。** 求解器性能与边界布局无关——库内不零拷贝（`State` 是自有 `std::vector`），任何 ABI 读写在返回值里都要 pack 一次；因此布局按调用侧简单来选，而不是按"假设能免拷贝"来选。AoS 让"一节点 = 一个记录"成为唯一索引单位，一个 `stride_bytes` 就能表达 `[::2]` 切片；与 `NodeData`、与 kynema 的 `double*[7]` 同构；Python 侧 `np.zeros(N, D)` 可直接当输出缓冲。代价是单字段视图带步长——需要连续时在 Python 里 `np.ascontiguousarray`，不要为此把 ABI 改成 SoA。内部 SoA 只影响 get/set 的实现（每次 O(N) 打包），不影响布局选择。

> **状态（2026-12-03 修订）**：下面的结构已在 `include/gebt/gebt_c.h` 中实现（ABI v1.3）并通过
> C11 `_Static_assert`（`src/api/c_api.cpp` 用 `static_assert` 断言同一批数字）；类型与尺寸以头文件为准。

## C 结构（代码块，v1.3 已实现）

```c
/* gebt_c.h（v1.3 已实现；只需 <stddef.h>）。无填充、全 8 字节对齐、无位域、无 bool/enum；
   整型字段一律 size_t（唯一例外：gebt_status 是 int）；v1 要求 64 位平台。 */
#define GEBT_ABI_VERSION 0x00010003u      /* v1.3；布局破坏性变更才动主版本；头文件、gebt_abi_version()、本文档三处同步 */

typedef struct { size_t struct_size; size_t abi_version; } gebt_header;  /* 16 B，仅描述符使用 */

typedef struct { double v[3]; }    gebt_vec3;     /* 24 B */
typedef struct { double p[7]; }    gebt_pose;     /* [x,y,z,qw,qx,qy,qz]，56 B */
typedef struct { double m[6][6]; } gebt_matrix6;  /* 行主序：m[行][列] == flat[6*行+列]，288 B */

/* 节点输入（无版本头，布局冻结），216 B。两种用途：
   - gebt_model_add_node(h, desc, size_t* id)：独立节点，x0/u0/v0/vd0 原样存储，`s` 被忽略（置 0）；
   - gebt_beam_input.nodes[]（v1.3 显式几何）：显式梁节点，所有字段含 `s` 全部照用。
   v1.3 给 api::NodeInput 追加了同一个 `s`@208，故本记录与 api::NodeInput 216 B 完全同布局。 */
typedef struct {
    gebt_pose x0;      /* @0    参考位姿 [x,y,z,qw,qx,qy,qz]（几何，不是状态） */
    gebt_pose u0;      /* @56   初始位移 + 初始转动位移，w 首 */
    double    v0[6];   /* @112  [vx,vy,vz,wx,wy,wz] */
    double    vd0[6];  /* @160  [ax,ay,az,αx,αy,αz] */
    double    s;       /* @208  独立节点：忽略；显式梁节点：元素参数坐标 [0,1]，xi = 2s-1，
                          数组内非降（允许相邻相等） */
} gebt_node_input;

/* 批量输出，一节点一条：gebt_system_get_node_states(h, out, first, n, stride_bytes)。264 B */
typedef struct {
    size_t    id;              /* @0   size_t（8 字节；v1 只承诺 64 位） */
    gebt_pose position;        /* @8   全局绝对位姿 */
    gebt_pose displacement;    /* @64  相对参考的位移+转动，w 首 */
    double    velocity[6];     /* @120 */
    double    acceleration[6]; /* @168 */
    double    loads[6];        /* @216 全局 [Fx,Fy,Fz,Mx,My,Mz]；正号 = 沿 +c 拉节点 */
} gebt_node_data;

/* 写负荷，48 B：gebt_system_set_node_loads(...)，赋值不累加（对应 NodeData::SetLoads）。 */
typedef struct { double loads[6]; } gebt_node_loads;

/* 截面描述符（带版本头，可增长；截面仍是满 36 值）。600 B */
typedef struct {
    gebt_header  h;          /* @0   struct_size = 600，abi_version = GEBT_ABI_VERSION */
    double       s;          /* @16  [0,1] */
    gebt_matrix6 mass;       /* @24  M*，材料系，每单位长度 */
    gebt_matrix6 stiffness;  /* @312 C*，材料系 */
} gebt_section;

/* 显式求积点（v1.3 值类型，无版本头）。16 B。numpy (N,2) float64 直接映射。 */
typedef struct {
    double xi;      /* @0  单元域 [-1,1] 内的横坐标 */
    double weight;  /* @8  积分权重 */
} gebt_quadrature_point;

/* 梁描述符：拟合引用轴 或 显式节点/求积（v1.3）+ 参考扭转 + 截面 + 求积规则 + 阻尼 + 根边界。
   416 B（v1.3；v1.2 为 384 B）。 */
typedef struct {
    gebt_header h;               /* @0   struct_size = 416 */
    size_t element_order;        /* @16  谱阶 p -> p+1 节点 */
    size_t quadrature_rule;      /* @24  0=GaussLegendre 1=GaussLobatto */
    size_t quadrature_style;     /* @32  0=Segmented 1=WholeBeam */
    size_t section_refinement;   /* @40  用户截面之间的额外求积点 */
    double mu[6];                /* @48  刚度比例阻尼 */
    size_t root_kind;            /* @96  0=Free 1=Fixed 2=Prescribed */
    gebt_pose root_u;            /* @104 */
    gebt_pose root_position;     /* @160 */
    gebt_vec6 root_velocity;     /* @216 */
    gebt_vec6 root_acceleration; /* @264 */
    const double* ref_s;         /* @312 n_ref 个参数位置 */
    const double* ref_pts;       /* @320 n_ref*3 全局坐标 */
    size_t n_ref;                /* @328 */
    const gebt_section* sections;/* @336 */
    size_t n_sections;           /* @344 */
    size_t root_velocity_sets_acceleration; /* @352 v1.1：0 = vd0 不含向心项（velocity-only），
                                               非 0 = 完整刚体场（v1.0 行为）。
                                               C 结构无成员初值，零初始化即选 velocity-only。 */
    const double* ref_twist_s;   /* @360 v1.2 n_twist 个扭转站位，[0,1] 内严格递增
                                    （由门面在 finalize 校验；n_twist>0 时不得为 NULL） */
    const double* ref_twist;     /* @368 n_twist 个绕材料 1 轴的扭转角(rad)，站间分段线性、
                                    两端外取端值（通常给 {0,1} 覆盖全梁） */
    size_t n_twist;              /* @376 0 = 无参考扭转 */
    /* v1.3 显式几何：`n_nodes >= 2` 启用；此时 element_order/quadrature_rule/quadrature_style/
       section_refinement/ref_s/ref_pts/n_ref 全部忽略，root_position/root_velocity/
       root_acceleration 也忽略（节点自带全局坐标与初值），root_kind 仍生效（Prescribed -> 首节点）。 */
    const gebt_node_input* nodes; /* @384 n_nodes 条显式节点（AoS，216 B/条）；n_nodes==0 时为 NULL */
    size_t n_nodes;              /* @392 显式节点数；0 = 拟合路径，>=2 = 显式几何，1 -> -1 */
    const gebt_quadrature_point* quadrature; /* @400 n_quadrature 条求积点；显式模式必填 */
    size_t n_quadrature;         /* @408 显式模式 >=1；n_nodes==0 时给 >0 -> -1 */
} gebt_beam_input;

/* 求解参数，96 B；步进结果，80 B（头文件里有逐字段 offset） */
typedef struct { gebt_header h; size_t dynamic; double dt, rho_inf, atol, rtol;
                 size_t max_iter, static_load_retries; gebt_vec3 gravity; } gebt_params;
typedef struct { gebt_header h; size_t converged, linear_solve_failed, iterations, solve_attempts;
                 double load_factor; double* err_buf; size_t err_cap; size_t* err_len; } gebt_step_result;

/* 点质量/刚体，v1.1 描述符（带版本头）。312 B：gebt_model_add_mass_element(h, desc)。
   M_star 材料系、行主序；node 可为独立节点或梁节点（越界在 finalize 报 -2）。 */
typedef struct {
    gebt_header  h;         /* @0   struct_size = 312，abi_version = GEBT_ABI_VERSION */
    size_t       node;      /* @16 */
    gebt_matrix6 M_star;    /* @24  6x6，行主序 */
} gebt_mass_element;

/* 轴向弹簧，v1.1 描述符（带版本头）。48 B：gebt_model_add_spring_element(h, desc)。
   力 = k*(l0/l - 1)*(x1 - x0 + u1 - u0)；node0 == node1 在 finalize 报 -1。 */
typedef struct {
    gebt_header h;              /* @0  struct_size = 48，abi_version = GEBT_ABI_VERSION */
    size_t      node0;          /* @16 */
    size_t      node1;          /* @24 */
    double      stiffness;      /* @32 */
    double      undeformed_length; /* @40 */
} gebt_spring_element;

/* 约束：api::ConstraintInput（inputs.hpp:311-393）。160 B（v1.2 扩 kind，布局不变）；
   与其他描述符一样带版本头。kind 取值表见下一节。 */
typedef struct {
    gebt_header h;            /* @0   struct_size = 160，abi_version = GEBT_ABI_VERSION */
    size_t    kind;            /* @16  0..6（见 kind 取值表） */
    size_t    derive_offset;   /* @24  1=由参考几何推 X0（默认），0=用 offset */
    size_t    node_a;          /* @32  Fixed/Prescribed 的节点；joint 的 base */
    size_t    node_b;          /* @40  joint 的 target，否则忽略 */
    gebt_vec3 offset;          /* @48  全局系 X0 */
    gebt_vec3 axis;            /* @72  基节点参考系，无需归一 */
    gebt_vec3 prescribed_u;    /* @96  Prescribed：强制相对位移 */
    double    prescribed_q[4]; /* @120 Prescribed：强制相对转动，w 首 */
    double    control;         /* @152 drive signal 的初值：
                                  kind 4 RotationControl -> 控制角(rad)；
                                  kind 6 RevoluteJointTorque -> 扭矩(N·m)；
                                  运行期用 gebt_system_set_constraint_control 更新；
                                  kind 0..3、5 忽略 */
} gebt_constraint;
```

**`gebt_constraint.kind` 取值表（v1.2；只追加，0..4 含义不变）。**

| kind | 名称 | 行数 | 用到的字段 | 说明 |
|---|---|---|---|---|
| 0 | Fixed | 6 | `node_a` | 夹住一个节点 |
| 1 | Prescribed | 6 | `node_a`, `prescribed_u`, `prescribed_q` | 驱动一个节点；`set_prescribed` 运行期改 |
| 2 | RigidJoint | 6 | `node_a`, `node_b`, `offset`, `derive_offset` | 焊接两节点（X0 默认按参考几何推导） |
| 3 | RevoluteJoint | 5 | `node_a`, `node_b`, `axis`, `offset`, `derive_offset` | 自由铰；**没有控制槽**，`set_constraint_control` 返回 -2 |
| 4 | RotationControl | 6 | `node_a`, `node_b`, `axis`, `control`, `offset`, `derive_offset` | 相对转角驱动到 `control`(rad) |
| 5 | SphericalJoint | 3 | `node_a`(base), `node_b`(target) | 球铰：位置一致、三个转动自由；`axis`/`offset`/`prescribed_*`/`derive_offset` **忽略**（X0 始终按参考几何推导） |
| 6 | RevoluteJointTorque | 5 | `node_a`, `node_b`, `axis`, `control`, `offset`, `derive_offset` | 铰 + 绕 `axis` 作用在 target 上的扭矩；`control` 为初值(N·m)，运行期可改 |

**`gebt_constraint.kind` 未知值（如 7）由 `gebt_model_add_constraint` 以 `-1` 拒绝。**

**对齐/填充。** 全部成员是 `double`/`size_t`/指针，最大对齐 8，`sizeof` 均为 8 的倍数，故数组 stride == sizeof，无内部填充；`offsetof` 见每行注释。因为整型统一是 `size_t`，这些数字就是 **64 位平台**的数字（v1 唯一支持的平台）；`_Static_assert(sizeof(size_t) == 8, ...)` 在 32 位平台上会直接编译失败。独立节点走 `gebt_model_add_node` 时同一 `gebt_node_input` 映射到 core `Node`：`x0[0:3]→x0`、`x0[3:7]→q0`、`u0[0:3]→u0`、`u0[3:7]→qu0`、`v0/vd0` 同名，`s` 不写入（独立节点无参数位置）。显式梁节点（`gebt_beam_input.nodes`）用完全相同的映射，但 `s` **写入**（元素参数坐标）；因为 `api::NodeInput` 在 v1.3 也把 `s` 追加到同一 offset 208，C 层是把 216 B 记录逐字段拷成 `api::NodeInput`，不是查表转换。`double m[6][6]` 与 `std::array<std::array<double,6>,6>` 同布局（288 B），`gebt_matrix6` 与 `api::Matrix6` 可 memcpy。版本规则：`struct_size` 由调用方填，库校验 `>= 已知最小值` 且 `abi_version == GEBT_ABI_VERSION`；字段只追加不重用，新增字段只能加在尾部。**描述符**（`gebt_section`/`gebt_beam_input`/`gebt_params`/`gebt_step_result`/`gebt_constraint`/`gebt_mass_element`/`gebt_spring_element`）带版本头；按节点批量传的记录（`gebt_node_input`/`gebt_node_data`/`gebt_node_loads`）不带版本头：要改布局就新增结构体 + 新函数名，绝不原地改旧函数。v1.1/v1.2/v1.3 只追加尾部字段/结构/函数；v1.0 调用方（`struct_size` 352/152、`abi_version`
0x00010000）、v1.1 调用方（`gebt_beam_input` 360 B、0x00010001）与 v1.2 调用方（384 B、
0x00010002）都被每个入口以 `-1` 拒绝（v1 未发布，重新编译即可）。**注意 v1.2 的
`gebt_constraint` 布局仍没变，但仍需 `abi_version` 匹配 0x00010003**。

**v1.3 实测尺寸/对齐（64 位，`_Static_assert`/`static_assert` 钉死；v1.2 及更早的字段全部不变）。**

| 类型 | `sizeof` | 对齐 | 关键 `offsetof` |
|---|---|---|---|
| `gebt_header` | 16 | 8 | `struct_size`@0, `abi_version`@8 |
| `gebt_vec3` / `gebt_vec6` / `gebt_pose` / `gebt_matrix6` | 24 / 48 / 56 / 288 | 8 | — |
| `gebt_node_input` | 216 | 8 | `x0`@0, `u0`@56, `v0`@112, `vd0`@160, `s`@208 |
| `gebt_node_data` | 264 | 8 | `id`@0, `position`@8, `displacement`@64, `velocity`@120, `acceleration`@168, `loads`@216 |
| `gebt_node_loads` | 48 | 8 | `loads`@0 |
| `gebt_section` | 600 | 8 | `h`@0, `s`@16, `mass`@24, `stiffness`@312 |
| `gebt_quadrature_point` | 16 | 8 | `xi`@0, `weight`@8 |
| `gebt_beam_input` | 416 | 8 | `h`@0, `element_order`@16, `quadrature_rule`@24, `quadrature_style`@32, `section_refinement`@40, `mu`@48, `root_kind`@96, `root_u`@104, `root_position`@160, `root_velocity`@216, `root_acceleration`@264, `ref_s`@312, `ref_pts`@320, `n_ref`@328, `sections`@336, `n_sections`@344, `root_velocity_sets_acceleration`@352, `ref_twist_s`@360, `ref_twist`@368, `n_twist`@376, `nodes`@384, `n_nodes`@392, `quadrature`@400, `n_quadrature`@408 |
| `gebt_params` | 96 | 8 | `h`@0, `dynamic`@16, `dt`@24, `rho_inf`@32, `atol`@40, `rtol`@48, `max_iter`@56, `static_load_retries`@64, `gravity`@72 |
| `gebt_step_result` | 80 | 8 | `h`@0, `converged`@16, `linear_solve_failed`@24, `iterations`@32, `solve_attempts`@40, `load_factor`@48, `err_buf`@56, `err_cap`@64, `err_len`@72 |
| `gebt_constraint` | 160 | 8 | `h`@0, `kind`@16, `derive_offset`@24, `node_a`@32, `node_b`@40, `offset`@48, `axis`@72, `prescribed_u`@96, `prescribed_q`@120, `control`@152 |
| `gebt_mass_element` | 312 | 8 | `h`@0, `node`@16, `M_star`@24 |
| `gebt_spring_element` | 48 | 8 | `h`@0, `node0`@16, `node1`@24, `stiffness`@32, `undeformed_length`@40 |

## v1.2 新入口：结构矩阵与节点初值

### `gebt_system_matrix_dimension` / `gebt_system_copy_structural_matrices`

- 维度 `n = n_system_dofs = 6 × gebt_system_num_nodes(system)`；**不是**求解器全系统尺寸
  `n + gebt_system_num_constraint_rows()`。每个矩阵是 `n×n`。
- 导出的三个矩阵是**结构算子**（梁 + 点质量/弹簧）在当前状态的 M/K/C，与门面
  `GetMassMatrix`/`GetStiffnessMatrix`/`GetDampingMatrix` 逐元素一致：**行主序、稠密、不含约束块**；
  被约束节点的行列**保留原值（不消元）**；刚度 K 是当前状态的切线（含几何/初应力项），
  未步进时调用即参考构型切线。
- 两段式：

  ```c
  size_t n = 0;
  gebt_system_copy_structural_matrices(system, NULL, NULL, NULL, 0, &n);  /* 只回填 n */
  /* 分配 3 个 n*n double 缓冲 M/K/C */
  gebt_system_copy_structural_matrices(system, M, K, C, n*n, &n);         /* 填充 */
  ```

  三个指针必须**全给或全 NULL**（部分 NULL → `-1`）；`capacity_each` 是**每个缓冲**的 double
  容量，必须 `>= n*n`，不足返回 `-4`（不写缓冲）且 `*n` 给出维度，所需容量 = `*n * *n`。
- 约束行/列被排除，所以 n 与约束数无关；需要 KKT 全矩阵时由调用方自行拼约束块。Python 侧
  `M = np.empty((n, n))`，把 `M.ctypes.data` 传进来即可：C 侧行主序写入意味着
  `M[i, j] == flat[i*n + j]`（`np.frombuffer(...).reshape(n, n, order='C')`）。

### `gebt_system_set_node_velocity` / `gebt_system_set_node_acceleration`

- 写**当前 State**（`State::v` / `State::vd`），不是模型：用于第一次 `step` 之前的自定义初值
  （模态初速、非刚体初值场等），门面 `SetNodeVelocity`/`SetNodeAcceleration` 的同名能力。
- 属于 State：`gebt_system_save()`/`restore()` 覆盖它；step 之后调用改的是下一步的起点。
- 越界 node → `-2`；NULL 向量 → `-1`。

## v1.3：显式几何（explicit geometry）

### 布局与语义

- **选择开关**：`gebt_beam_input.n_nodes >= 2` 表示该 body 使用显式几何；`n_nodes == 0` 是拟合
  路径（v1.2 行为不变）；`n_nodes == 1` 由 `gebt_model_add_beam` 以 `-1` 拒绝（一个节点不是梁单元）。
- `nodes` 指向 `n_nodes` 条 `gebt_node_input`（216 B AoS，stride == `sizeof`）。每条的所有字段照用：
  `x0/u0/v0/vd0` 是全局坐标/初值，`s` 是**该单元内的参数坐标**（`xi = 2s - 1`），整个数组必须
  **非降**（允许相邻相等）。不做参考线拟合、不做根放置、不生成刚体速度/加速度场——因此
  `root_position`/`root_velocity`/`root_velocity_sets_acceleration`/`root_acceleration` 在显式模式
  被忽略；`root_kind` 仍生效（Prescribed 对首个显式节点加 PrescribedBC，`root_u` 为强制位移）。
- `quadrature` 指向 `n_quadrature` 条 `gebt_quadrature_point`（16 B AoS），`n_quadrature >= 1`；
  每条的 `xi` 必须落在 `[-1, 1]`，`weight` 为积分权重。点序原样保留，不跑 GL/GLL 生成器、不重排。
- `sections` 仍必填（>= 1，`s∈[0,1]` 严格递增），且**逐项照用**：不精化、不插值；材料系已是最终
  系。若 `n_twist > 0`，门面仍按每个截面自己的 `s` 施加 `R C R^T`（扭转属于截面系）。显式模式下
  `element_order`/`quadrature_rule`/`quadrature_style`/`section_refinement`/`ref_s`/`ref_pts`/`n_ref`
  被忽略（可以留零/NULL）。
- **校验分工**：C 层（`gebt_model_add_beam`）只查自相矛盾的指针/计数并返回 `-1`：
  `n_nodes == 1`；`nodes == NULL` 且 `n_nodes > 0`；显式模式 `quadrature == NULL` 或
  `n_quadrature == 0`；`n_nodes == 0 && n_quadrature > 0`；缺 `sections`；`n_twist > 0` 时扭转指针
  NULL；`abi_version`/`struct_size` 过期。被拒绝的 body 不会进入模型（原子）。数值级校验归门面、
  在 `gebt_model_finalize()` 由 `-1` 报出：节点 `s` 非降、无 NaN/Inf、`xi ∈ [-1,1]`。
- 指针数组只在调用期间有效：`gebt_model_add_beam` 在返回前把节点和求积点都拷贝进 C++ 容器。

### Python 用法提示

高层包装已把这一节封装成两个参数（`bindings/python/gebt/_model.py` 的 `Model.add_beam`）：

```python
# 节点：[(s, x0_7)] / [(s, x0_7, u0_7)] / [(s, x0_7, u0_7, v0_6)] / [..., vd0_6]
# 求积点：(xi, weight) 序列，xi∈[-1,1]（同一个 quadrature= 参数在拟合路径上是规则名/码）
model.add_beam(nodes=[(0.0, (0, 0, 0, 1, 0, 0, 0)), (1.0, (10, 0, 0, 1, 0, 0, 0))],
               quadrature=[(-0.5773502691896257, 1.0), (0.5773502691896257, 1.0)],
               sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
               root="prescribed")
```

手工填 `gebt_beam_input` 时的 ctypes 对应关系（低层做法）：

```python
# 显式节点：结构化数组 (N,) itemsize 216，字段与 gebt_node_input 相同
NODE_DTYPE = np.dtype([('x0', np.float64, (7,)), ('u0', np.float64, (7,)),
                       ('v0', np.float64, (6,)), ('vd0', np.float64, (6,)),
                       ('s',  np.float64)], align=True)
assert NODE_DTYPE.itemsize == 216

# 显式求积点：numpy (N, 2) float64 与 gebt_quadrature_point[] 同布局，直接传 data 指针
quad = np.ascontiguousarray(np.array([[xi0, w0], [xi1, w1], ...], dtype=np.float64))
assert quad.ndim == 2 and quad.shape[1] == 2

beam.nodes = nodes.ctypes.data_as(POINTER(gebt_node_input)) if n else None
beam.n_nodes = n
beam.quadrature = quad.ctypes.data_as(POINTER(gebt_quadrature_point))
beam.n_quadrature = quad.shape[0]
```

- 节点数组是 AoS、没有 stride 参数：要传切片请先 `np.ascontiguousarray`。
- 求积点数组的列就是 `xi`/`weight`：`(N,2)` C 序 `float64` 与 C 结构数组逐字节同布局，不需要逐条
  构造 ctypes 结构体。
- 显式模式下 `element_order`/`quadrature_rule`/`quadrature_style`/`section_refinement`/
  `ref_s`/`ref_pts`/`n_ref` 不用填（零/NULL 即可），`root_position`/`root_velocity`/
  `root_acceleration` 也不用填；只有 `root_kind`（及 Prescribed 的 `root_u`）仍要设置。
- 现成的完整例子：`gebt.read_iea15mw_beam_tsv("xval/data/iea15mw_beam.tsv")` 返回的
  `nodes`/`sections`/`quadrature`/`mu` 可直接喂给 `add_beam`（`bindings/python/gebt/io.py`；
  该 TSV 是 kynema builder 导出的结构化数据，C++ xval 测试与 Python 镜像共读，库不解析 YAML）。

## 读写与 numpy 映射规则

- 签名固定为 `(handle, T* buf, size_t first, size_t count, size_t stride_bytes)`，纯追加型（`add_*`）省略 `first`；`stride_bytes == 0` 表示 `sizeof(记录)`，非零时必须 `>= sizeof(记录)` 且 `% 8 == 0`。记录内部（最后一维）必须连续，只有记录之间允许间隔——即 stride 只表达 `arr[::k]`，不表达 `arr.T`；不满足则返回参数错误，不做隐式拷贝。
- 输入缓冲是 `const T*`，库在调用返回前拷完，返回后调用方可立即释放/复用；输出缓冲由调用方分配、库只写，库不扩容、不分配。错误返回（非 0）时输出缓冲内容未定义，只有出参结构体（如 step 诊断）是有效的。
- 单条访问 = `first=k, count=1, stride=0`，不另设一套函数。`set_node_loads` 是**赋值**（对应 `NodeData::SetLoads`，`api/node_data.hpp:77-83`），另有 `add_node_loads` 做累加。
- 不提供借用视图（`*_ptr()`）：`State` 是内部 SoA（`state/state.hpp:22-39`），没有现成的 AoS 连续块；每次读做一次 pack（264 B/节点），1e4 节点约 2.6 MB，相对一次 Newton 步可忽略。真需要零拷贝再引入镜像缓冲 + epoch 失效计数，并且必须是新函数名。

```python
D = np.dtype([('id', np.uintp), ('position', np.float64, (7,)), ('displacement', np.float64, (7,)),
              ('velocity', np.float64, (6,)), ('acceleration', np.float64, (6,)),
              ('loads', np.float64, (6,))], align=True)
assert D.itemsize == ctypes.sizeof(gebt_node_data) == 264
st = np.zeros(n, D)                                   # 调用方分配 → 库就地写入
lib.gebt_system_get_node_states(h, st.ctypes.data, 0, n, 0)
q = st['position'][:, 3:7]                            # 零拷贝视图（非连续）
lib.gebt_system_get_node_states(h, st.ctypes.data, 0, n // 2, 2 * D.itemsize)  # 写 arr[::2]
```

- 端序/格式：v1 只支持宿主原生 IEEE-754 binary64（`np.float64`、`np.uintp`，不要写死 `'<f8'` 再加转换）；`id` 的 dtype 用 `np.uintp`（与 C 侧 `size_t` 对应；v1 只承诺 64 位平台，故实测 `np.dtype(np.uintp).itemsize == 8`）；`np.ctypeslib.ndpointer` 只能断言 dtype/连续性，不能断言 stride，故指针参数用 `c_void_p` 并在 Python 侧手工传 `st.ctypes.data`；只读方向观察库已写好的缓冲可用 `np.ctypeslib.as_array`（ctypes 结构体）或 `np.frombuffer(...).view(D)`，两种都只是视图。
- 行/列主序无法运行时检测：约定是 (a) 类型只能叫 `gebt_matrix6`、字段只能叫 `m`；(b) 头文件与本文档都写"行主序 `m[行][列]`"；(c) 提供 `static inline` 访问器 `gebt_matrix6_at(const gebt_matrix6*, row, col)`，非 C 语言绑定一律走它；(d) 一致性测试必须用非对称矩阵。

## 与 kynema-fmb 的偏移

| 项 | kynema-fmb | libgebt C ABI | 性质 |
|---|---|---|---|
| 节点容器 | Kokkos `View<double*[7]>`（`K/state/state.hpp:29-38`）、`NodeData` 内 `std::array<double,7>`（`K/interfaces/node_data.hpp:24,27`） | 裸记录数组 + stride | 形式：都是 AoS 连续；View 还带 rank/extent/stride/device，绑定层取 `data()/extent(0)` 后即可映射 |
| 节点记录顺序 | id, position[7], displacement[7], velocity[6], acceleration[6], loads[6]（`K/interfaces/node_data.hpp:22-36`） | 同字段同序 | 语义一致；唯一差别是 `id` 用 `size_t`（v1 只承诺 64 位，故 8 字节） |
| 截面矩阵 | 满 `std::array<std::array<double,6>,6>`（`beam_input.hpp:39,42`） | 满 `double[6][6]` 行主序 | 语义一致；形式：`std::array` 展平后同址 |
| 21 值 Voigt | 只在 YAML 驱动层展开（`KT/.../dynamic_IEA15MW_blade_bending.cpp:84-103`） | 不收 21 | 语义：保留"21 是输入格式、36 是接口"的分层 |
| 6 元序 | GEBT 序，轴向 = 局部 1（`math/types.hpp:18-21`） | 同一序，不重排 | 语义必须保持；21 值索引表若存在也必须按此序 |
| 四元数 | w 首（`K/interfaces/node_data.hpp:24`） | w 首 | 语义 |
| `s` 与 `xi` | 截面 `s∈[0,1]`（`beam_input.hpp:36,55-57`）；单元 `xi∈[-1,1]` | 只出现 `s∈[0,1]` | 语义：core 的 quadrature 是 `[-1,1]`（`model.hpp:56`），api 层统一 `[0,1]`（`types.hpp:81-85`） |
| `mu` 与 `D` | `mu`(6) 输入，内核造 `D=diag(mu)C`（`K/system/beams/calculate_quadrature_point_damping_values.hpp:159-164`） | 同样只收 `mu`，不收 `D`；导出时按 36 满阵 | 语义：D 是派生量，不是输入格式 |
| 切线 | `View<double*[6][6]> tangent`，语义是 **T^T**（`K/state/state.hpp:38`；libgebt `state/state.hpp:7-10`） | v1 不暴露；暴露则用 `gebt_matrix6` 并标注 T^T | 语义陷阱：展平无碍，转置语义必须写明 |
| 内存空间 | 可能是 device 内存 | 纯 host | 形式：绑定层负责 deep_copy |

## 验收清单

- [ ] `size_t gebt_abi_version(void)` 返回 `GEBT_ABI_VERSION`（头文件、实现、本文档三处一致）；每个结构的 `sizeof`/`offsetof` 有静态断言（C++ `static_assert`、C11 `_Static_assert`），与上表逐项相等且 `_Alignof` 均为 8，并断言 `sizeof(size_t) == 8`。
- [ ] **非对称矩阵检测转置**：令 `m[行][列] = 100*行 + 列`（必须非对称），同一矩阵分别经 C ABI 与直接 `Mat6` 构造 C++ 模型，比较残差/端部位移逐项相等；对称矩阵转置后不变，用它测不出主序错误。
- [ ] 语义回读：`x0={1,2,3}`、`q0={0.5,0.5,0.5,0.5}`、`v0={1..6}` 建两节点模型，读回 `displacement/velocity` 逐分量相等，`w` 在 `[3]` 而不是 `[6]`。
- [ ] 长度/步长：`s=-1e-9`、`s=1+1e-9` 返回参数错误而 `s=0/1` 通过；`first=1, n=3, stride=2*sizeof(记录)` 与紧凑缓冲对应元素逐字节相同，`stride=sizeof(记录)-8` 被拒。
- [ ] 阻尼：`mu={1,0,0,0,0,0}` + 非对角 C 的模型，内部 `D[0][j]==C[0][j]`、`D[1][j]==0`（即 D 不对称），且与 `mu=0` 的残差不同。
- [ ] v1.2：`sizeof(gebt_beam_input) == 384` 且 `ref_twist_s`@360 / `ref_twist`@368 / `n_twist`@376；`kind` 5（球铰，行数增量 3）与 6（扭矩铰，5 行）被接受、7 被 `-1` 拒绝；`gebt_constraint` 仍 160 B。
- [ ] v1.2：`gebt_system_copy_structural_matrices` 两段式——三指针全 NULL 只回填 `*n`；`capacity_each = n*n-1` 返回 `-4` 且 `*n` 给出维度、缓冲不被写；按 `n*n` 填充后 M/K/C 与门面 getter 逐元素相对误差 ≤1e-12；矩阵行主序 `(i,j) == buf[i*n+j]`、n 与约束行数无关。
- [ ] v1.3：`sizeof(gebt_beam_input) == 416` 且 `nodes`@384 / `n_nodes`@392 / `quadrature`@400 /
      `n_quadrature`@408，`gebt_quadrature_point` 16 B（`xi`@0、`weight`@8）；`n_nodes >= 2` 的显式
      路径与门面显式路径逐位一致（0.0），也与拟合路径一致；`n_nodes == 1`、显式缺求积、
      `n_nodes == 0 && n_quadrature > 0` 返回 `-1`，xi 越界 / NaN / s 非降在 finalize 返回 `-1`；
      旧 v1.2 描述符（384 B / 0x00010002）被 `-1` 拒绝。
- [ ] Python：`assert D.itemsize == ctypes.sizeof(gebt_node_data)`；`np.zeros(N, D)` 传入后与 C++ 端结果 `assert_array_equal`；21 值便捷入口只存在于 Python 层，且有"21 值展开 == 已知对称 36 值"的单元测试。
- [ ] v1.3 Python：`ctypes.sizeof(BeamInput) == 416`（`nodes`@384 / `n_nodes`@392 / `quadrature`@400 /
      `n_quadrature`@408）、`ctypes.sizeof(QuadraturePoint) == 16`；`add_beam(nodes=..., quadrature=...)`
      与拟合路径对同一离散结果一致（实测 ~3e-16）；`n_nodes==0 && n_quadrature>0` 由库以 `-1` 拒绝并
      映射为 `ValueError`；IEA-15MW TSV 经 `gebt.read_iea15mw_beam_tsv` 严格复现 golden
      （最差 \|Δ\| = 1.286e-9，判据 1e-9/1e-6）。
