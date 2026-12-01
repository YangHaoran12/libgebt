# C ABI 数组与内存布局

冻结 `include/gebt/gebt_c.h`（v1 已实现；`types.hpp:19-20`）中数组、矩阵与节点缓冲区的布局约定。
**命名与函数签名以 [abi_overview.md](abi_overview.md) 为准**（本文件原先的 `gebt_node_state`/`gebt_model_get_node_states` 已按该文改为 `gebt_node_data`/`gebt_system_get_node_states`）。函数语义与错误码见 [abi_overview.md](abi_overview.md)（历史草案见 [archive/api_design.md](archive/api_design.md)）。证据取自本仓 `include/gebt/*`、`src/system/beam_kernels.cpp`；上游路径 `K = .refsrc/kynema-fmb-be5bd1b-src`、`KT = .refsrc/kynema-fmb-be5bd1b-tests`（相对本仓父目录）。

## 结论

- 6x6 一律 **36 个 double、行主序**（`m[行][列]`，平坦下标 `6*行+列`）；C ABI 不设 21 值入口。21 值只允许出现在高层 Python/Julia 转换里。
- 不是"质量/刚度对称所以 21 够"：`D = diag(mu)·C` 一般不对称，内核按满阵使用；只收上三角等于断言一个实现并不维护的不变量。
- 节点数据一律 **AoS**：`gebt_node_input[]` / `gebt_node_data[]`，记录内字段连续、无填充；批量调用带 `stride_bytes`（0 = 紧凑）。
- 四条语义不能动：四元数 `[w,x,y,z]`；6 元序 `[axial,shear1,shear2,bend1,bend2,torsion]`（运动量 `[vx,vy,vz,wx,wy,wz]`）；`s∈[0,1]`；矩阵行主序。
- Eigen `Mat6` 是列主序，行主序缓冲→`Mat6` 必须转置一次。转换只在 api 层发生，且只有两步：C 结构↔`api::Matrix6` 用 memcpy，`api::Matrix6`↔`Mat6` 用转置。
- 版本与所有权：`struct_size` 只给"条目少、字段可能增长"的描述符，按节点批量传的记录布局冻结、不带版本头（扩展=新结构+新函数）；批量输出由调用方分配，库不分配、不保留调用方指针。
- 行/列主序混用**无法在运行时检测**（对称矩阵转置后不变），只能靠命名、文档和"非对称矩阵"一致性测试兜住。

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

> **状态（2026-12-01）**：下面的结构已在 `include/gebt/gebt_c.h` 中实现并通过 `_Static_assert`；
> 与实现不一致处以头文件为准。

## C 结构草案（代码块）

```c
/* gebt_c.h（草案；需 <stdint.h>）。无填充、全 8 字节对齐、无位域、无 bool/enum/size_t。 */
#define GEBT_ABI_VERSION 0x00010000u      /* 布局破坏性变更才动主版本；头文件、gebt_abi_version()、本文档三处同步 */

typedef struct { uint32_t struct_size; uint32_t abi_version; } gebt_header;  /* 8 B，仅描述符使用 */

typedef struct { double v[3]; }    gebt_vec3;     /* 24 B */
typedef struct { double p[7]; }    gebt_pose;     /* [x,y,z,qw,qx,qy,qz]，56 B */
typedef struct { double m[6][6]; } gebt_matrix6;  /* 行主序：m[行][列] == flat[6*行+列]，288 B */

/* 批量输入，一节点一条：gebt_model_add_nodes(h, nodes, n, stride_bytes)。216 B */
typedef struct {
    gebt_pose x0;      /* @0    参考位姿 [x,y,z,qw,qx,qy,qz]（几何，不是状态） */
    gebt_pose u0;      /* @56   初始位移 + 初始转动位移，w 首 */
    double    v0[6];   /* @112  [vx,vy,vz,wx,wy,wz] */
    double    vd0[6];  /* @160  [ax,ay,az,αx,αy,αz] */
    double    s;       /* @208  [0,1] 参数位置，非弧长 */
} gebt_node_input;

/* 批量输出，一节点一条：gebt_system_get_node_states(h, out, first, n, stride_bytes)。264 B */
typedef struct {
    uint64_t  id;              /* @0   固定 8 字节（不用 size_t：32/64 位偏移必须相同） */
    gebt_pose position;        /* @8   全局绝对位姿 */
    gebt_pose displacement;    /* @64  相对参考的位移+转动，w 首 */
    double    velocity[6];     /* @120 */
    double    acceleration[6]; /* @168 */
    double    loads[6];        /* @216 全局 [Fx,Fy,Fz,Mx,My,Mz]；正号 = 沿 +c 拉节点 */
} gebt_node_data;

/* 写负荷，48 B：gebt_system_set_node_loads(...)，赋值不累加（对应 NodeData::SetLoads）。 */
typedef struct { double loads[6]; } gebt_node_loads;

/* 截面描述符（带版本头，可增长；截面仍是满 36 值）。592 B */
typedef struct {
    gebt_header  h;          /* @0   struct_size = 592，abi_version = GEBT_ABI_VERSION */
    double       s;          /* @8   [0,1] */
    gebt_matrix6 mass;       /* @16  M*，材料系，每单位长度 */
    gebt_matrix6 stiffness;  /* @304 C*，材料系 */
} gebt_section_desc;

/* 点质量/刚体 = gebt::MassElement（model.hpp:41-44），296 B；轴向弹簧 = gebt::SpringElement（model.hpp:29-34），32 B */
typedef struct { uint64_t node; gebt_matrix6 M_star; } gebt_mass;
typedef struct { uint64_t node0, node1; double stiffness, undeformed_length; } gebt_spring;

/* 约束：api::ConstraintInput（inputs.hpp:238-278）。128 B。core 的 RotationControl /
   RigidJoint6DOFsTo3DOFs 不在 v1 ABI。 */
typedef struct {
    uint32_t  kind;            /* @0  0=Fixed 1=Prescribed 2=RigidJoint 3=RevoluteJoint */
    uint32_t  derive_offset;   /* @4  1=由参考几何推 X0（默认），0=用 offset */
    uint64_t  node_a;          /* @8  Fixed/Prescribed 的节点；joint 的 base */
    uint64_t  node_b;          /* @16 joint 的 target，否则忽略 */
    gebt_vec3 offset;          /* @24 全局系 X0 */
    gebt_vec3 axis;            /* @48 基节点参考系，无需归一 */
    gebt_vec3 prescribed_u;    /* @72 Prescribed：强制相对位移 */
    double    prescribed_q[4]; /* @96 Prescribed：强制相对转动，w 首 */
} gebt_constraint;
```

**对齐/填充。** 全部成员是 `double`/`uint64_t`/成对的 `uint32_t`，最大对齐 8，`sizeof` 均为 8 的倍数，故数组 stride == sizeof，无内部填充；`offsetof` 见每行注释（32/64 位、GCC/Clang/MSVC 均相同）。`double m[6][6]` 与 `std::array<std::array<double,6>,6>` 同布局（288 B），`gebt_matrix6` 与 `api::Matrix6` 可 memcpy。`gebt_node_input` → core `Node`（`model.hpp:17-25`）的映射：`x0[0:3]→x0`、`x0[3:7]→q0`、`u0[0:3]→u0`、`u0[3:7]→qu0`、`v0/vd0/s` 同名。版本规则：`struct_size` 由调用方填，库校验 `>= 已知最小值` 且 `abi_version == GEBT_ABI_VERSION`；字段只追加不重用，新增字段只能加在尾部。批量记录（`gebt_node_input`/`gebt_node_data`/`gebt_node_loads` 与 `gebt_mass`/`gebt_spring`/`gebt_constraint`）不带版本头：要改布局就新增结构体 + 新函数名，绝不原地改旧函数。

## 读写与 numpy 映射规则

- 签名固定为 `(handle, T* buf, size_t first, size_t count, size_t stride_bytes)`，纯追加型（`add_*`）省略 `first`；`stride_bytes == 0` 表示 `sizeof(记录)`，非零时必须 `>= sizeof(记录)` 且 `% 8 == 0`。记录内部（最后一维）必须连续，只有记录之间允许间隔——即 stride 只表达 `arr[::k]`，不表达 `arr.T`；不满足则返回参数错误，不做隐式拷贝。
- 输入缓冲是 `const T*`，库在调用返回前拷完，返回后调用方可立即释放/复用；输出缓冲由调用方分配、库只写，库不扩容、不分配。错误返回（非 0）时输出缓冲内容未定义，只有出参结构体（如 step 诊断）是有效的。
- 单条访问 = `first=k, count=1, stride=0`，不另设一套函数。`set_node_loads` 是**赋值**（对应 `NodeData::SetLoads`，`api/node_data.hpp:77-83`），另有 `add_node_loads` 做累加。
- 不提供借用视图（`*_ptr()`）：`State` 是内部 SoA（`state/state.hpp:22-39`），没有现成的 AoS 连续块；每次读做一次 pack（264 B/节点），1e4 节点约 2.6 MB，相对一次 Newton 步可忽略。真需要零拷贝再引入镜像缓冲 + epoch 失效计数，并且必须是新函数名。

```python
D = np.dtype([('id', np.uint64), ('position', np.float64, (7,)), ('displacement', np.float64, (7,)),
              ('velocity', np.float64, (6,)), ('acceleration', np.float64, (6,)),
              ('loads', np.float64, (6,))], align=True)
assert D.itemsize == ctypes.sizeof(gebt_node_data) == 264
st = np.zeros(n, D)                                   # 调用方分配 → 库就地写入
lib.gebt_system_get_node_states(h, st.ctypes.data, 0, n, 0)
q = st['position'][:, 3:7]                            # 零拷贝视图（非连续）
lib.gebt_system_get_node_states(h, st.ctypes.data, 0, n // 2, 2 * D.itemsize)  # 写 arr[::2]
```

- 端序/格式：v1 只支持宿主原生 IEEE-754 binary64（`np.float64`、`np.uint64`，不要写死 `'<f8'` 再加转换）；`np.ctypeslib.ndpointer` 只能断言 dtype/连续性，不能断言 stride，故指针参数用 `c_void_p` 并在 Python 侧手工传 `st.ctypes.data`；只读方向观察库已写好的缓冲可用 `np.ctypeslib.as_array`（ctypes 结构体）或 `np.frombuffer(...).view(D)`，两种都只是视图。
- 行/列主序无法运行时检测：约定是 (a) 类型只能叫 `gebt_matrix6`、字段只能叫 `m`；(b) 头文件与本文档都写"行主序 `m[行][列]`"；(c) 提供 `static inline` 访问器 `gebt_matrix6_at(const gebt_matrix6*, row, col)`，非 C 语言绑定一律走它；(d) 一致性测试必须用非对称矩阵。

## 与 kynema-fmb 的偏移

| 项 | kynema-fmb | libgebt C ABI | 性质 |
|---|---|---|---|
| 节点容器 | Kokkos `View<double*[7]>`（`K/state/state.hpp:29-38`）、`NodeData` 内 `std::array<double,7>`（`K/interfaces/node_data.hpp:24,27`） | 裸记录数组 + stride | 形式：都是 AoS 连续；View 还带 rank/extent/stride/device，绑定层取 `data()/extent(0)` 后即可映射 |
| 节点记录顺序 | id, position[7], displacement[7], velocity[6], acceleration[6], loads[6]（`K/interfaces/node_data.hpp:22-36`） | 同字段同序 | 语义一致；唯一差别是 `id` 用固定 `uint64_t` |
| 截面矩阵 | 满 `std::array<std::array<double,6>,6>`（`beam_input.hpp:39,42`） | 满 `double[6][6]` 行主序 | 语义一致；形式：`std::array` 展平后同址 |
| 21 值 Voigt | 只在 YAML 驱动层展开（`KT/.../dynamic_IEA15MW_blade_bending.cpp:84-103`） | 不收 21 | 语义：保留"21 是输入格式、36 是接口"的分层 |
| 6 元序 | GEBT 序，轴向 = 局部 1（`math/types.hpp:18-21`） | 同一序，不重排 | 语义必须保持；21 值索引表若存在也必须按此序 |
| 四元数 | w 首（`K/interfaces/node_data.hpp:24`） | w 首 | 语义 |
| `s` 与 `xi` | 截面 `s∈[0,1]`（`beam_input.hpp:36,55-57`）；单元 `xi∈[-1,1]` | 只出现 `s∈[0,1]` | 语义：core 的 quadrature 是 `[-1,1]`（`model.hpp:56`），api 层统一 `[0,1]`（`types.hpp:81-85`） |
| `mu` 与 `D` | `mu`(6) 输入，内核造 `D=diag(mu)C`（`K/system/beams/calculate_quadrature_point_damping_values.hpp:159-164`） | 同样只收 `mu`，不收 `D`；导出时按 36 满阵 | 语义：D 是派生量，不是输入格式 |
| 切线 | `View<double*[6][6]> tangent`，语义是 **T^T**（`K/state/state.hpp:38`；libgebt `state/state.hpp:7-10`） | v1 不暴露；暴露则用 `gebt_matrix6` 并标注 T^T | 语义陷阱：展平无碍，转置语义必须写明 |
| 内存空间 | 可能是 device 内存 | 纯 host | 形式：绑定层负责 deep_copy |

## 验收清单

- [ ] `uint32_t gebt_abi_version(void)` 返回 `GEBT_ABI_VERSION`（头文件、实现、本文档三处一致）；每个结构的 `sizeof`/`offsetof` 有静态断言（C++ `static_assert`、C11 `_Static_assert`），与上表逐项相等且 `_Alignof` 均为 8。
- [ ] **非对称矩阵检测转置**：令 `m[行][列] = 100*行 + 列`（必须非对称），同一矩阵分别经 C ABI 与直接 `Mat6` 构造 C++ 模型，比较残差/端部位移逐项相等；对称矩阵转置后不变，用它测不出主序错误。
- [ ] 语义回读：`x0={1,2,3}`、`q0={0.5,0.5,0.5,0.5}`、`v0={1..6}` 建两节点模型，读回 `displacement/velocity` 逐分量相等，`w` 在 `[3]` 而不是 `[6]`。
- [ ] 长度/步长：`s=-1e-9`、`s=1+1e-9` 返回参数错误而 `s=0/1` 通过；`first=1, n=3, stride=2*sizeof(记录)` 与紧凑缓冲对应元素逐字节相同，`stride=sizeof(记录)-8` 被拒。
- [ ] 阻尼：`mu={1,0,0,0,0,0}` + 非对角 C 的模型，内部 `D[0][j]==C[0][j]`、`D[1][j]==0`（即 D 不对称），且与 `mu=0` 的残差不同。
- [ ] Python：`assert D.itemsize == ctypes.sizeof(gebt_node_data)`；`np.zeros(N, D)` 传入后与 C++ 端结果 `assert_array_equal`；21 值便捷入口只存在于 Python 层，且有"21 值展开 == 已知对称 36 值"的单元测试。
