# Python 绑定方案

范围：只决定 Python 侧绑定方式与落地路径，不改代码。**handle 分层、状态码与数组布局以 [abi_overview.md](abi_overview.md) 为准。**

> **基线时点（数据采集于 2026-11-30）**：下文的"`api/` 零实现、无 C 符号、81 个 `gebt::` 符号外泄"
> 是起草时实测的状态，选型结论（ctypes over C ABI）不因此改变。实现后：`gebt::api` 门面
> （`src/api/`）与 C ABI v1（`include/gebt/gebt_c.h`、`src/api/c_api.cpp`）均已实现，`ctest`
> 38/38（C ABI v1.1；测试清理后曾为 36/36，原 40/40）；导出符号数与 `install()`/SONAME 状态已变化，打包时需重新统计，不沿用本文数字。
>
> **修订（2026-12-02，Python 包 ABI v1.1）**：Python 侧已同步到 C ABI **v1.1**（`GEBT_ABI_VERSION
> == 0x00010001`）。新增 `Model.add_node` / `add_mass_element` / `add_spring_element`、
> `gebt.RotationControl`（约束 kind 4）与 `System.set_constraint_control`，`add_beam` 增加
> `root_velocity_sets_acceleration=True` 参数；节点编号改为"独立节点 0..n-1 在前、梁节点在后"。
> 镜像/parity 同步后 pytest 为 **92 passed / 5 skipped**，9 个 golden 严格复现、18 个算例
> 跨语言逐位一致（`0.0`）。详见 `bindings/python/README.md` 的 "ABI v1.1 additions" 一节与
> `bindings/python/tests/PARITY.md`。

> **修订（2026-12-02，Python 包 ABI v1.2）**：Python 侧已同步到 C ABI **v1.2**
> （`GEBT_ABI_VERSION == 0x00010002`）。新增 `Model.add_beam(twist=[(s, angle), ...])`（参考扭转
> 数组，作用在截面矩阵上）、`gebt.SphericalJoint`（kind 5，3 行）、
> `gebt.RevoluteJointTorque`（kind 6，5 行 + 扭矩，运行期用 `System.set_constraint_control` 改）、
> `System.num_system_dofs` 与 `System.structural_matrices()`（稠密 n×n 行主序 M/K/C，
> n = 6×节点数，不含约束块、不消元）、`System.set_node_velocity`/`set_node_acceleration`（写当前
> State），`Simulation` 全量转发；`_capi.py` 断言 384 B `BeamInput`（`ref_twist_s`@360 /
> `ref_twist`@368 / `n_twist`@376）与 kind 5/6。**镜像/parity 已同步完成**（见下方
> "测试状态（2026-12-02，ABI v1.2 镜像/parity 同步后）"）：pytest 为 **114 passed / 1 skipped**，
> 13 个 golden 严格复现，22 个 parity 算例中 21 个逐位一致、`xval_beam_damping` 差 1.6e-15；唯一
> skip 是 `xval_iea15mw`，原因是离散化缺口（dump 里只有 50 个已扭转的 refined 截面，没有
> 26 个未扭转 user 截面与扭转分布，高层 `add_beam` 无法重建同一离散模型）。详见
> `bindings/python/README.md` 的 "ABI v1.2 additions" 一节与
> `bindings/python/tests/PARITY.md`。

> **修订（2026-12-03，Python 包 ABI v1.3）**：Python 侧已同步到 C ABI **v1.3**
> （`GEBT_ABI_VERSION == 0x00010003`）。新增**显式几何**入口
> `Model.add_beam(nodes=[...], quadrature=[(xi, weight), ...])`（`nodes` 每条
> `(s, x0_7)` / `(s, x0_7, u0_7)` / `(s, x0_7, u0_7, v0_6)` / `(s, x0_7, u0_7, v0_6, vd0_6)`，
> 库逐项照用：不拟合参考线、不做根放置、不精化截面、不生成 GL/GLL 求积点），`root="prescribed"`
> 作为 identity 强制位移的简写；`_capi.py` 断言 416 B `BeamInput`（`nodes`@384 / `n_nodes`@392 /
> `quadrature`@400 / `n_quadrature`@408）与 16 B `gebt_quadrature_point`（`xi`@0/`weight`@8）。
> 新增 `gebt/io.py`（`gebt.read_iea15mw_beam_tsv`）读取
> `xval/data/iea15mw_beam.tsv`：**YAML→数组的翻译留在 Python，库不解析 YAML**；该 TSV 是
> kynema builder 导出的结构化数据，C++ xval 测试与 Python 镜像共读同一份。
> **镜像/parity 已同步完成**：pytest **121 passed / 0 skipped**（IEA 关闭，`SKIPPED` 为空），
> 14 个 golden 严格复现（IEA 最差 \|Δ\| = 1.286e-9，判据 1e-9/1e-6，ratio 0.256），
> 23 个静态/动态 parity 算例全部通过、22 个逐位一致（`0.0`）、`xval_beam_damping` 差 1.6e-15；
> `ctest` 42/42。详见 `bindings/python/README.md` 的 "ABI v1.3 additions" 一节与
> `bindings/python/tests/PARITY.md`。

**事实基线（2026-11-30 实测）：`bindings/python/gebt.py` 38 行，只有 `CDLL` 查找器（`GEBT_LIB` → `build/libgebt.so` → `find_library("gebt")`，`gebt.py:14-27`），无 C 符号可用；`include/gebt/api/*` 共 1274 行、零实现（`nm -D libgebt.so` 中 `gebt::api` 符号数为 0）；`CMakeLists.txt` 有 `BUILD_SHARED_LIBS`（L16）但**无任何 `install()` 规则**，`project()` 无 `VERSION`（L2），生成的 SONAME 为无版本 `libgebt.so`，并有 81 个 `gebt::` C++ 符号与 Eigen 模板外泄；14 个 `xval/golden/*.tsv` 与 14 个 `tests/xval_*.cpp` 一一对应。

## 结论

- **v1 用 ctypes over 新的 C ABI**（`include/gebt/gebt_c.h`），纯 `.py` 包 + 预编译 `libgebt.so`；不引入 pybind11/nanobind/cffi 的任何构建期依赖。
- C ABI 是本项目既定规划（历史草案 `docs/archive/api_design.md`；决策见 `docs/abi_overview.md`；README intro）且是 Julia/第三方 C 驱动的唯一界面；它的成本**不属于** ctypes（pybind11 要么另写一套 C++ 绑定表面，要么最终仍包 C ABI）。
- 开销不是决策因素：设每步 4 次调用（read_nodes、set_loads、step、一次结果/诊断读取），1e4 步；按 1–3 µs/次的假设 = 0.04–0.12 s，本机实测简单/指针参数调用 0.12–0.23 µs、128 KB bulk 写 2.9 µs，实测路径约 0.01–0.04 s——对比每步 0.1–1 ms 的求解（1e4 步共 1–10 s），占比 0.1%–4%。pybind11 每步省 ~0.4 µs，全 1e4 步只省 ~4 ms。
- 性能靠**批量化 ABI**而非 FFI 选型：每步只做 3 次必要的 bulk 调用（read/set/step），输入数组直接传 numpy 指针，输出写进调用方预分配的 `(N,)` `NODE_DTYPE` 缓冲（32 double/记录），稳态零分配。
- 错误策略：C ABI 全 `extern "C"` + 内部 `try/catch(...)`，返回状态码 + 线程局部 `last_error`；Python 侧映射为 `GebtError` 子类（同时继承对应的内建 `ValueError`/`IndexError`/`RuntimeError`）。**Step 不收敛是物理结果不是错误**（`api/types.hpp:105-115` 的既定策略），返回 `StepResult`，默认不抛；`NotConverged` 只作 `strict=True` 的载体。
- 打包：补 CMake `install()`/`VERSION`/`SOVERSION`/符号可见性，用 scikit-build-core + auditwheel 出一条 `py3-none-manylinux_2_28_x86_64` 轮子，**一个轮子覆盖所有 Python 版本**（ctypes 不绑定 CPython ABI）；头文件不随 wheel 发布（运行时不需要），但随 `cmake --install` 发布给 C/Julia 使用者。
- 前置依赖：C ABI 应是 `gebt::api` 的薄壳，所以真正的前置是**实现 api/**（1274 行声明）；若跳过 api/ 直接接 `gebt::Model`，会多出第三条建模路径，与 `tests/*` 漂移。
- 与 kynema 的偏移是**取向**不是缺口：不做 C++ 对象镜像、自建 C ABI；数值语义按 golden 对齐，但 Python 对象模型与 kynema 的 C++ 类不兼容（迁移需重写驱动层）。

## 方案对比

| 维度 | ctypes（推荐） | pybind11 | cffi（API 模式） | nanobind |
|---|---|---|---|---|
| 依赖/构建复杂度 | 0：stdlib；只需 `.so` | 构建期需 Python 头、C++ 编译器、pybind11 包 | 运行时需 `cffi`；API 模式额外 C 编译步骤 | 同 pybind11（更轻），需 nanobind 包 |
| 调用开销（实测/量级） | 0.12–0.23 µs（简单/指针）；`ndpointer` 校验 +1.3 µs | ~0.05–0.2 µs | ~0.3–1 µs（ABI 模式），API 模式接近 C | ~0.1 µs |
| 4 调用/步 × 1e4 步总开销 | 0.01–0.04 s（保守假设 0.04–0.12 s） | ~0.004 s | ~0.02–0.05 s | ~0.004 s |
| numpy 互操作 | 手工：`arr.ctypes.data` 直接传指针；输出写 numpy 缓冲，无中间对象 | 自动 `py::array_t`（仍需 numpy 头） | 较好：`frombuffer`/`as_array`，手写 cdef | 自动，numpy 支持成熟度弱于 pybind11 |
| 异常映射 | 手写 `_check(status)`，可控且零魔法 | 自动（需在 C++ 侧暴露异常，或仍转状态码） | 手写 | 自动 |
| 调试/打包 | 纯 `.py` 可 `pdb`/改后即生效；轮子 `py3-none-<platform>` | 需为每个 CPython 版本出轮子（或 abi3 折衷），调试进 C++ | 轮子需带 cffi，API 模式需编译 | 同 pybind11，工具链生态较新 |
| Windows/macOS | 同一套代码；`CDLL`、`add_dll_directory`、`.dylib` 差异小 | 每平台各自编译/链接 | 同左 | 同左 |
| Julia 复用 | **同一 C ABI 直接 `ccall`** | 不能复用（除非再写 C ABI） | 不能直接复用 | 不能直接复用 |
| 长期维护 | 需自管 ABI（版本号、符号检查、结构体演进）；绑定层易改 | C++ 表面即公开 API，重构即破坏绑定；多平台构建链维护重 | 中等：cdef 与 C 头两处同步 | 同 pybind11，且上游较新 |

## 推荐与模块 API（已定设计；v1 已实现）

分层不变：`gebt::api`（C++，唯一实现）→ `gebt_c.h`（薄壳 C ABI）→ `bindings/python/gebt/`
（纯 Python ctypes）。**`numpy` 是必需依赖**（数据交换、结构化 dtype、指针直传）；不引入
pybind11/cffi，也没有构建期依赖。热点若真出现（需 profile 证明 >5%），才加 cffi/pybind11
快路径**包同一 C ABI**，不动语义。

**两级对象模型 + 便捷壳**（对应 C 的两个句柄）：

- `gebt.Model` = `gebt_model`：几何/拓扑/约束**定义**。`add_beam`/`add_node`/
  `add_mass_element`/`add_spring_element`/`add_constraint` 之后 `finalize()` 冻结；冻结后仍可
  反复 `system()`，每个 system 是 model 的深拷贝快照。ABI v1.1 的独立节点编号为 `0..n-1`
  且位于所有梁节点之前（`add_node` 直接返回最终全局 id），`body_node_range`/`root_node`/
  `tip_node` 会加上该偏移；`add_mass_element`/`add_spring_element` 的节点越界或弹簧自连接由
  `finalize()` 报 `-2`/`-1`（对应 `GebtRangeError`/`GebtInvalidArgumentError`）。
- `gebt.System` = `gebt_system`：一次仿真。同一 model 可开任意多个，互不共享（步进一个不会
  影响另一个）；system 在 `Model.close()` 之后仍有效（C 侧是快照）。
- `gebt.Simulation(model)`：便捷壳，内部持 Model+System（model 未 finalize 则自动 finalize），
  是 context manager；`close()` 只释放自己创建的 system，不释放外部传入的 model。

**节点状态默认返回 numpy 结构化数组**：`(num_nodes,)` 的 `gebt.NODE_DTYPE`（264 B/记录，
`align=True`，断言 `itemsize == ctypes.sizeof(gebt_node_data)`），字段 `id / position /
displacement / velocity / acceleration / loads` 可命名访问；另提供
`read_node_states(out=...)` 写调用方预分配缓冲的零分配路径。`NODE_COLUMNS = 32`。

**错误映射**：状态码 → 异常，基类 `GebtError(Exception)` 可统一捕获，子类同时是内建异常：
`-1` ValueError、`-2` `GebtRangeError(IndexError, ValueError)`、`-3`
`GebtStateError(RuntimeError)`、`-4` `GebtSizeError(RuntimeError)`、`-5`
`GebtLinearSolveError(RuntimeError)`、`-6` `GebtMemoryError(MemoryError)`、`-7`
`GebtInternalError(RuntimeError)`、`-8` `GebtModelFrozenError(RuntimeError)`。消息取自
per-handle `last_error` 的两段式读取（先查长度再分配 `len+1`），句柄为 NULL 时用线程局部
兜底。**不收敛不是错误**：`step()` 返回
`StepResult(converged, iterations, solve_attempts, load_factor, linear_solve_failed, errors)`，
默认不抛；`step(strict=True)` 才抛 `NotConverged`（结果挂在 `.result`）。

**库加载顺序**（`_capi.load_library`）：`GEBT_LIB` 环境变量（设置即权威，路径不存在直接
报错）→ 包内 `_libs/libgebt.so` → 仓库开发树 `build/libgebt.so`（从 `__file__` 逐级上溯）→
`ctypes.util.find_library("gebt")`；找不到抛 `ImportError` 并提示设置 `GEBT_LIB`。
**导入包时不加载 `.so`**（首次创建 Model 或调用 `abi_version()` 时才加载），所以无库环境下
`import gebt` 仍然成功。句柄**非线程安全**（每个句柄的 `last_error` 与求解状态可变）：一个
句柄同一时刻只属于一个线程；同一 model 的不同 system 相互独立，可并发步进。

```python
import numpy as np, gebt

model = gebt.Model(dynamic=True, dt=0.005, rho_inf=0.0, atol=1e-7, rtol=1e-5, max_iter=15)
model.add_beam(
    element_order=4,                                   # 5 nodes
    quadrature="gauss-legendre", style="whole-beam", section_refinement=4,
    ref_axis=[(0.0, (0, 0, 0)), (1.0, (10, 0, 0))],    # (s, (x, y, z)), s in [0, 1]
    sections=[(0.0, M6, C6), (1.0, M6, C6)],           # (6, 6) or 36 row-major float64
    damping=np.zeros(6),
    root="fixed",                                      # "fixed" | "free" | ("prescribed", u7)
)
model.add_constraint(gebt.RevoluteJoint(node_a=5, node_b=6, axis=(0, 0, 1)))
# also: gebt.Fixed(node), gebt.Prescribed(node, u=(3,), q=(4,) wxyz), gebt.RigidJoint(a, b),
#       gebt.RotationControl(a, b, axis=(0, 0, 1), control=0.0)      # ABI v1.1, kind 4
#       gebt.SphericalJoint(a, b)                                     # ABI v1.2, kind 5
#       gebt.RevoluteJointTorque(a, b, axis=(0, 0, 1), torque=0.0)    # ABI v1.2, kind 6
model.finalize()

sim = model.system()                     # many systems per model; model frozen but reusable
sim.set_tip_load([0, 0, 150, 0, 0, 0])   # v1 has no body query -> last node
states = sim.node_states()               # (N,) structured array
out = np.empty(sim.num_nodes, dtype=gebt.NODE_DTYPE)
sim.read_node_states(out=out)            # zero-allocation path
result = sim.step()                      # StepResult; non-convergence does not raise
sim.constraint_loads()                   # np.ndarray of multipliers
sim.save(); sim.restore()
sim.close(); model.close()               # idempotent; both support `with`
```

ABI v1.1 追加（不改既有调用形状，`add_beam` 默认值保持旧数值）：

```python
# 独立节点 + 点质量 + 轴向弹簧（可单独构成无梁模型）
support = model.add_node()                                            # 全局 id 0（独立节点在前）
body    = model.add_node(x0=(0, 0, -1, 1, 0, 0, 0), v0=(0,)*6, vd0=(0,)*6)   # id 1
model.add_mass_element(body, np.diag([2, 2, 2, 0.5, 0.5, 0.5]))       # 6x6 或 36 个行主序 float
model.add_spring_element(support, body, stiffness=50.0, undeformed_length=1.0)
model.add_constraint(gebt.Fixed(support))

# RotationControl：控制角是外部输入（save/restore 不回滚），下一步按最后一次写入求解
cid = model.add_constraint(gebt.RotationControl(0, 1, axis=(0, 0, 1), control=0.3))
model.finalize()
sim = model.system()
for step in range(1, 11):
    sim.set_constraint_control(cid, 0.1 * 0.01 * step)   # rad; 非法 id / 非 kind 4 -> GebtRangeError
    sim.step()

# 初值分解：True（默认）= v1.0 刚体场（含向心项）；False = velocity-only（vd0 只来自显式加速度）
model.add_beam(..., root_velocity=[0, 0, 0, 0, 0, 2.0], root_velocity_sets_acceleration=False)
```

ABI v1.2 追加（同样只加不改；`add_beam` 不带 `twist=` 时数值与 v1.1 完全一致）：

```python
# 参考扭转：站位 s∈[0,1]、角度 rad，绕材料 1 轴（梁切向）；库把每个积分截面矩阵旋转 RCR^T，
# 不写进节点参考姿态。站位越界/非严格递增由 finalize() 报 -1（GebtInvalidArgumentError）。
model.add_beam(..., twist=[(0.0, np.pi / 2), (1.0, np.pi / 2)])   # 全梁 90°

# 球铰（kind 5）：3 行，只约束位置；node_a=base、node_b=target，axis/offset/prescribed_* 全部忽略
model.add_constraint(gebt.Fixed(0))
model.add_constraint(gebt.SphericalJoint(0, 1))                    # num_constraint_rows += 3

# 铰 + 扭矩（kind 6）：5 行；torque 是描述符初值，运行期用 set_constraint_control 改
# （外部输入，save/restore 不回滚）；plain RevoluteJoint（kind 3）仍被拒绝（-2 -> GebtRangeError）
jid = model.add_constraint(gebt.RevoluteJointTorque(0, 1, axis=(0, 0, 1), torque=25.0))
model.finalize(); sim = model.system()
for step in range(1, 6):
    sim.set_constraint_control(jid, 40.0 * step)                   # N·m
    sim.step()

# 结构矩阵：n = num_system_dofs = 6×节点数；返回 (M, K, C)，每个 n×n 行主序 float64；
# 不含约束块、不消元，K 是当前状态的切线；capacity_each = n*n 由包装层内部处理。
mass, stiffness, damping = sim.structural_matrices()
evals, evecs = np.linalg.eigh(stiffness, mass)                     # K v = lambda M v

# 节点初速/加速度：写当前 State（首步前设置自定义初值），越界 node -> -2（IndexError）
mode = evecs[:, 0] * 1e-3
for node in range(sim.num_nodes):
    sim.set_node_velocity(node, mode[6*node:6*node+6])
    sim.set_node_acceleration(node, np.zeros(6))
```

ABI v1.3 追加（只加不改；`nodes=None` 时仍是原拟合路径，数值不变）。显式几何把**最终离散**交给库，
YAML/TSV 等输入格式的翻译由调用方（Python）负责，库本身不解析任何 deck：

```python
# 显式节点：s∈[0,1]（元素参数坐标 xi=2s-1，非降）、x0_7 全局参考位姿、
# u0_7 初位移+转动（缺省 identity）、v0_6/vd0_6 初速/初加速度（缺省 0）。
# 显式模式下 element_order/ref_axis/style/section_refinement/root_position/root_velocity/
# root_acceleration 全被忽略；root_kind 仍生效（Prescribed -> 首个显式节点）。
model.add_beam(
    nodes=[(0.0, (0, 0, 0, 1, 0, 0, 0)),
           (0.5, (5, 0, 0, 1, 0, 0, 0)),
           (1.0, (10, 0, 0, 1, 0, 0, 0))],
    quadrature=[(-0.5773502691896257, 1.0), (0.5773502691896257, 1.0)],  # (xi∈[-1,1], weight) 逐项照用
    sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],          # 不再精化/插值
    damping=np.zeros(6), root="prescribed")                             # identity 强制位移 == clamped

# IEA-15MW 结构 dump：库不解析 YAML；该 TSV 由 kynema builder 导出，C++/Python 共读
import gebt
beam = gebt.read_iea15mw_beam_tsv("xval/data/iea15mw_beam.tsv")
model.add_beam(nodes=beam["nodes"], sections=beam["sections"],
               quadrature=beam["quadrature"], damping=beam["mu"], root="prescribed")
```

Python 侧只做基本校验（条目长度、`s` 非降、至少 2 个节点、`xi∈[-1,1]`、attributes 可解析），
消息清楚；数值级校验（NaN/Inf、截面/扭转站位范围）仍由 `finalize()` 以 -1 报出。
`quadrature` 给了点列表但 `nodes=None`（`n_nodes==0 && n_quadrature>0`）故意**不在 Python 侧拦截**，
交给库以 -1 拒绝并映射为 `GebtInvalidArgumentError`（`ValueError`），与 C ABI 契约一致。

**实现状态（2026-12-02，ABI v1.1）**：已在 `bindings/python/gebt/` 实现（`__init__.py` 公开 API、
`_capi.py` ctypes 结构/加载/异常、`_model.py` Model/System/Simulation），并同步到 C ABI v1.1：
`_capi.py` 断言 360 B `BeamInput`（`root_velocity_sets_acceleration` @352）、160 B
`Constraint`（`control` @152）、216 B `NodeInput`、312 B `MassElement`、48 B `SpringElement`，
绑定 `gebt_model_add_node`/`add_mass_element`/`add_spring_element` 与
`gebt_system_set_constraint_control`；`_model.py` 提供 `Model.add_node`/`add_mass_element`/
`add_spring_element`、`gebt.RotationControl`、`System.set_constraint_control` 与
`add_beam(root_velocity_sets_acceleration=True)`。

**实现状态（2026-12-02，ABI v1.2）**：`bindings/python/gebt/` 已同步到 C ABI v1.2：`_capi.py`
版本号 `0x00010002`，断言 384 B `BeamInput`（`ref_twist_s`@360、`ref_twist`@368、`n_twist`@376）
与 160 B `Constraint`（kind 0..6），绑定 `gebt_system_matrix_dimension` /
`gebt_system_copy_structural_matrices` / `gebt_system_set_node_velocity` /
`gebt_system_set_node_acceleration`；`_model.py` 提供 `Model.add_beam(twist=...)`、
`gebt.SphericalJoint`、`gebt.RevoluteJointTorque`、`System.num_system_dofs`、
`System.structural_matrices()`（内部做两段式维度查询，容量 `n*n`）、
`System.set_node_velocity`/`set_node_acceleration`（`set_constraint_control` 放行 kind 4/6），
`Simulation` 全部转发；`__init__.py` 导出新类并把 `__version__` 升到 `"1.2"`。

**实现状态（2026-12-03，ABI v1.3）**：`bindings/python/gebt/` 已同步到 C ABI v1.3：`_capi.py`
版本号 `0x00010003`，断言 416 B `BeamInput`（`nodes`@384 / `n_nodes`@392 / `quadrature`@400 /
`n_quadrature`@408）与 16 B `QuadraturePoint`（`xi`@0/`weight`@8）；`_model.py` 的 `add_beam`
增加 `nodes=`/`quadrature=` 两个显式几何入口（`nodes=None` 时行为与 v1.2 完全一致），
`root="prescribed"` 表示 identity 强制位移；新增 `gebt/io.py` 的
`read_iea15mw_beam_tsv`（解析 `xval/data/iea15mw_beam.tsv`，校验 `# n_nodes`/`# n_sections`/
`# n_quad` 声明与行数、缺失文件抛 `FileNotFoundError`），`__init__.py` 导出该函数并把
`__version__` 升到 `"1.3"`。**库不解析 YAML**：deck→数组的翻译属于绑定/调用方。

**测试状态（2026-12-02，ABI v1.1 镜像/parity 更新后）**：`pytest bindings/python/tests` 全绿
**92 passed / 5 skipped**。9 条 `xval/*.tsv` 轨迹（`test_mirror_dynamic.py` 的
`rotating_beam_step_convergence` / `rotating_beam_massless` / `rotating_beam_rotation_control` /
`rotating_beam_compound_rotation` / `mass_external_force` / `precession` / `spring_mass` /
`rotating_beam_revolute_joint`，外加 `test_golden.py` 的 `dynamic_composite`）按 golden 自带判据
`|Δ| ≤ atol + rtol|g|` 逐步严格复现，实测最差 1.1e-16…6.5e-9（见 `bindings/python/README.md` 表）；
此前被 skip 的两条（`xval_rotating_beam`、`xval_massless`）因 v1.1 的
`root_velocity_sets_acceleration=False` 能精确表达 C++ fixture 的"只给速度"初值而恢复严格比对
（2.6e-15 / 1.5e-15）。跨语言 parity `test_parity.py` 覆盖 18 个静态/动态算例，经
`build/gebt_state_dump`（C++ `gebt::api` 门面）对比，本 checkout 每个分量差均为 **0.0**
（`bindings/python/tests/PARITY.md`）。（当时）剩余 5 个 skip 是能力真缺口（关节力矩、
3 行球铰、系统矩阵导出、twist 数组），逐条写在 `mirror_dynamic.SKIPPED` 里；v1.2 镜像同步后
只剩 `xval_iea15mw` 一个离散化缺口，见下一段。布局与状态码的权威定义仍是
`include/gebt/gebt_c.h`；使用/安装说明见 `bindings/python/README.md`。

**测试状态（2026-12-02，ABI v1.2 镜像/parity 同步后；v1.3 已关闭其 skip，见下段）**：
`pytest bindings/python/tests` 全绿
**114 passed / 1 skipped**。13 条 `xval/*.tsv` 轨迹按 golden 自带判据 `|Δ| ≤ atol + rtol|g|`
逐步严格复现：既有 9 条（`dynamic_composite`、`rotating_beam_step_convergence`、
`rotating_beam_massless`、`rotating_beam_rotation_control`、`rotating_beam_compound_rotation`、
`mass_external_force`、`precession`、`spring_mass`、`rotating_beam_revolute_joint`），加上本轮
用 v1.2 能力接入的 4 条——`xval_heavy_top`（球铰 + 质量元 + 重力，2.5e-13）、
`xval_heavy_top_regression`（1.6e-14）、`xval_generator_torque`（关节扭矩，5.5e-14，行里还含
方位节点速度与关节 output 的复算值）、`xval_beam_damping`（`structural_matrices()` 求广义特征
问题 → 首阶模态作初速，1.4e-15；模态与 golden 的 `# vector initial_velocity` 差 1.4e-14，
ω 相对 1.5e-13，对数衰减率/频率断言 4e-4 / 1e-6 均满足）。跨语言 parity `test_parity.py` 覆盖
**22** 个静态/动态算例，经 `build/gebt_state_dump`（C++ `gebt::api` 门面）对比，21 个逐位一致
（**0.0**），`xval_beam_damping` 差 **1.6e-15**（numpy Cholesky 约化 `eigh` 与 C++
`GeneralizedEigenSolver` 的特征向量只到舍入误差一致）。唯一 skip 是 `xval_iea15mw`：dump 里是
26 个 user 截面经分段 2 点 Gauss-Legendre 生成的 50 个**已扭转 refined** 截面 + 50 个求积点，
没有 26 个未扭转 user 截面、也没有参考扭转分布（节点 q0 只含切向转角、扭转分量恒为 0），
高层 `add_beam` 只能从 user 截面 + twist 推导自己的分段细化（50 个 user 截面 → 98 个点），
实测与 golden 最差 \|Δ\| = 2.2e-1（判据 1e-9/1e-6 的 1.6e6 倍），属离散化缺口而非容差问题；
逐条原因写在 `mirror_dynamic.SKIPPED` 里。布局与状态码的权威定义仍是 `include/gebt/gebt_c.h`；
使用/安装说明见 `bindings/python/README.md`。`ctest` 保持 **42/42**。

**测试状态（2026-12-03，ABI v1.3 镜像/parity 同步后）**：`pytest bindings/python/tests` 全绿
**121 passed / 0 skipped**。14 条 `xval/*.tsv` 轨迹按 golden 自带判据 `|Δ| ≤ atol + rtol|g|`
逐步严格复现：v1.2 的 13 条之外新增 `xval_iea15mw`（显式几何；1000 步、每 10 步采样、77 列，
实测最差 \|Δ\| = **1.286e-9**、worst ratio-to-tol **0.256**（step 550, uy10），与 C++
`xval_iea15mw` 的打印逐位相同；判据 1e-9/1e-6）。`mirror_dynamic.SKIPPED` 已清空。
跨语言 parity `test_parity.py` 覆盖 **23** 个静态/动态算例，经 `build/gebt_state_dump`
（C++ `gebt::api` 门面）对比，22 个逐位一致（**0.0**），`xval_beam_damping` 差 **1.6e-15**；
`xval_iea15mw` 也在其中：两端都从 `xval/data/iea15mw_beam.tsv` 读同一份最终离散（C++ 端
`BeamBuilder::SetExplicitNodes`/`SetExplicitQuadrature`，Python 端 `add_beam(nodes=..., ...)`），
终态逐位一致（0.0）。`ctest` 42/42。详见 `bindings/python/tests/PARITY.md`。

## ctypes 实现细节（错误/内存/生命周期）

- **argtypes/restype 在库加载时一次性声明**（`_capi._bind`），不在调用点现场建列表；热路径用裸指针 + `arr.ctypes.data`（实测 ~0.23 µs），**不用 `ndpointer`**（每次 +1.3 µs）；dtype/contiguity/尺寸校验放在 Python 侧冷路径（`read_node_states`/`set_node_loads`），不逐调用走 ctypes 校验。
- **错误**：`int` 状态码（`gebt_status`；0=OK、负数=错误、正数=非错误状态）；消息经 per-handle `gebt_{model,system}_last_error()` 两段式读取（先查长度、再分配 `len+1` 拷贝；NULL 句柄读线程局部兜底），Python 立即 `decode()` 成 `str`。每个 C 入口 `try/catch(...)`，任何 C++ 异常不得跨 ABI（`gebt::api` 本身是抛异常的，见 `types.hpp:91-115`）。
- **异常类**：`GebtError(Exception)` 作统一基类；按状态派生 `GebtInvalidArgumentError(GebtError, ValueError)`、`GebtRangeError(GebtError, IndexError, ValueError)`、`GebtStateError`/`GebtSizeError`/`GebtLinearSolveError`/`GebtModelFrozenError`（`GebtError` + `RuntimeError`）、`GebtMemoryError(GebtError, MemoryError)`、`GebtInternalError(GebtError, RuntimeError)`，这样 `except ValueError` 等 Python 惯用法仍成立。`NotConverged(GebtError)` 只由 `sim.step(strict=True)` 抛，理由：不收敛时状态已回滚到最近一次收敛构型，属正常控制流（静态加载爬升必然经历），默认抛会把循环写成 try/except 且丢掉 `load_factor` 诊断。
- **内存**：所有输入/输出数组由 **Python 分配并持有**，C 只借指针、不保存、不释放；`read_node_states(out=...)` 返回 `out` 本身（同一块内存），不返回 `np.ctypeslib.as_array` 的 C 内存视图——否则 `Simulation` 释放后视图悬垂，且 `frombuffer`/`as_array` 的可写标志与 stride 语义要额外维护。确实需要零拷贝视图时，提供 `owner` 包装类（数组 + 强引用 sim + `writeable=False`），不进 v1。
- **生命周期**：`close()` 幂等——`h = self._h; self._h = None; free(h)`（先摘句柄再 free，防重入/双 free）；所有方法先 `_require_handle()` 检查，已关闭抛 `GebtStateError`（RuntimeError）。`__del__` 只做 `try: self.close() except Exception: pass`（解释器关闭时模块全局可能已失效，吞掉异常）。把 `with` 写成文档推荐用法，`__del__` 只作兜底；`System` 不强引用 `Model`，模型关闭后 system 仍有效。
- **线程**：`CDLL` 调用期间释放 GIL（ctypes 默认），`Step()` 不冻结其它线程；但一个句柄（Model/System/Simulation）同一时刻只能被一个线程使用（C++ 内部 State/求解器无锁），文档明确"一 sim 一线程"，ABI 不加锁。ABI 无 C→Python 回调（载荷在两次调用之间由 Python 算），因此没有 GIL 重入问题——这是选 C ABI 的额外收益。

## 打包与 CI

- **CMake**：`project(libgebt VERSION 0.1.0)`；`GNUInstallDirs`；`set_target_properties(gebt PROPERTIES VERSION 0.1.0 SOVERSION 0)`（当前 SONAME 无版本，升级会静默换 ABI）；`install(TARGETS gebt EXPORT gebtTargets ...)` + `install(DIRECTORY include/gebt ...)` + `gebtConfig.cmake`（C++/Julia 使用者需要）；`-fvisibility=hidden` + `GEBT_API` 导出宏（现状 81 个 `gebt::` 符号外泄；验收时 `nm -D --defined-only | grep -v ' gebt_'` 应只剩标准库/弱符号）。
- **C 头**：`include/gebt/gebt_c.h` 只含 `<stddef.h>`；整型字段与整型参数一律 `size_t`（唯一例外是状态返回 `int`），另只用 `double`/不透明指针，不出现 `bool`/STL/异常；v1 只承诺 64 位平台（`sizeof(size_t)==8`）。C99 也能编译（`_Static_assert` 块按 C11 保护），C11 下由 `_Static_assert` 钉死布局。ctypes 运行时**不需要**这个头，但 install 与 C/Julia 编译期需要；不放进 wheel。
- **wheel**：`pyproject.toml` + scikit-build-core（CMake 已是构建系统，手工 `bdist_wheel` 要复刻 install 逻辑）；`wheel.py-api = "py3"` + `wheel.platlib = true` 得到 `py3-none-linux_x86_64`（纯 Python 代码 + 随包 `.so`，绝不能落到 `none-any`），manylinux 标签由 manylinux 容器内构建 + `auditwheel repair` 得到（本库只依赖 libstdc++/libm/libgcc，repair 只重打标签）；包布局 `gebt/__init__.py`（内含 ctypes 层）+ `gebt/_libs/libgebt.so.0`；默认 wheel = Release + `BUILD_SHARED_LIBS=ON` + 纯 Eigen（Kokkos 关闭），GPU/Kokkos 变体单独 tag。
- **查找顺序**：`GEBT_LIB` → 包内 `_libs/`（相对 `__file__`）→ `<repo>/build/libgebt.so`（开发树）→ `find_library("gebt")` → 找不到时 `ImportError` 并提示构建命令与 `GEBT_LIB`；加载后立刻校验 `gebt_abi_version()`（`restype = ctypes.c_size_t`）的 major 与 Python 侧期望一致（开发树里的旧 `.so` 是最常见的误加载源）。
- **CI**：Linux GitHub Actions：Release shared 构建 + `ctest`（现有 14 xval 是正确性 gate）→ `cmake --install /tmp/gebt` → **从 install 前缀（而非 build 树）**跑 `pytest` → `pip wheel` 后在干净 venv 安装再跑一遍；macOS arm64 一条；Windows MSVC 可选（C ABI 只用 `stddef.h`/显式 cdecl 即可支持，需 64 位工具链）；导出符号检查；可选 Julia job 用 `ccall((:gebt_abi_version, lib), Csize_t, ())` 证明 ABI 可移植。
- **pytest 三层**：①契约层（loader 查找顺序、ABI 版本拒绝、状态码→异常类、closed/double-close、`with`）；②数值层（Python 驱动 case，与 `xval/golden/*.tsv` 比对，解析规则同 `xval/golden.hpp`：`#` 元数据顺序无关、`# tol`/`# columns`/`# step_gap`/`# vector`，行数/列数严格对齐且步号按 `step_gap` 递增，四元数按 `q ~ -q` 归一，判据 `|Δ| ≤ atol + rtol|g|`）；③生命周期/性能层（1e4 步 RSS 不增、单次调用 <5 µs、总开销占墙钟 <5%）。
- **防漂移**：不为 14 个 case 各写第三份工况定义（现状已是 kynema 生成器与 `tests/xval_*.cpp` 各一份，见 `xval/README.md`）；Python 镜像一律照抄 C++ 测试的构造并复用同一批 golden。v1.3 镜像同步后 Python 严格覆盖 **14** 个 golden（含此前 skip 的两个旋转梁用例、v1.2 新增的四个与 v1.3 显式几何的 `xval_iea15mw`），跨语言 parity 覆盖 **23** 个静态/动态算例：22 个逐位一致（`0.0`），`xval_beam_damping` 差 1.6e-15（两套特征解）；`mirror_dynamic.SKIPPED` 为空。中期把工况参数抽到 `xval/cases/*.tsv` 由 C++/Python 共读，可进一步减少每 case 的构造副本。

## 与 kynema-fmb 的偏移

- 事实：kynema-fmb 仓库（main）根目录只有 `src/ tests/ docs/ recipes/ cmake/` 等，**无 bindings/python、无 C 头**（GitHub API 核对）；其对外边界是 C++ `interfaces/`（`BladeInterface`/`BeamBuilder`），`NodeData` 是带构造函数与方法的 C++ struct（本项目 `include/gebt/api/node_data.hpp:42-63` 因同样理由也不可直接当 C struct），两者都不能跨语言直接用。
- 本项目 `docs/archive/api_design.md`（以及 `docs/abi_overview.md`）已把"Python/Julia 读运动→算载荷→写载荷→步进"定为 C ABI 的职责划分，所以**自建 C ABI 是设计取向**，不是与 kynema 的 parity 缺口；数值语义由 14 个 golden 保证（判据 `|Δ| ≤ atol + rtol|g|`，见 `xval/README.md`）。
- 后果：Python 对象模型与 kynema 的 C++ 类不兼容——没有 `BladeInterface`/`Turbine` 镜像、没有 aero/controller/outputs（`docs/upstream_parity_audit.md:115-116` 的缺口），从 kynema 生态迁来的代码要重写驱动层而非换 import；但求解语义一致（同一 GEBT 离散、同一 generalized-alpha、同一约束形式）。
- 收益：绑定不被 C++ 重构打破（PIMPL/内部头演进只动 api/ 实现）；Julia 与 Python 共用一份 ABI；轮子与 CPython 版本解耦；C ABI 可被 C/Fortran 直接 `dlopen`。
- 风险与缓解：C ABI 会成为第二套公开表面 → 只做 `gebt::api` 的薄壳（同一校验、同一错误映射），并加"C ABI 与 api/ 同一 fixture 数值同源"回归；多体/aero 的能力缺口靠绑定层无法弥补，需保持文档明示。

## 验收清单

1. `gebt_c.h` 以 `gcc -std=c99 -fsyntax-only` 通过，无 C++/Eigen/异常类型；所有入口 `extern "C"` + `GEBT_API` + 内部 `catch(...)`。
2. `gebt_abi_version()` 返回 `GEBT_ABI_VERSION`（v1.3：0x00010003，`size_t`）；加载器拒绝 major 不匹配的 `.so`；`GEBT_LIB` 指向不存在路径时报错含构建命令。
3. `nm -D --defined-only libgebt.so` 只多出 `gebt_*` 导出，无新增 `gebt::` C++ 符号。
4. `cmake --install build --prefix /tmp/gebt` 产出 `lib/libgebt.so.0.1.0`+`.so.0`+`.so`、`include/gebt/gebt_c.h`、`lib/cmake/gebt/*.cmake`；从该前缀（非 build 树）`import gebt` 成功。
5. `pip wheel .` 得到 `py3-none-linux_x86_64`（`auditwheel repair` 后为 `py3-none-manylinux_2_28_x86_64`），内含 `gebt/_libs/libgebt.so.0`，不是 `none-any`；干净 venv 安装后 `pytest` 全绿。
6. cantilever 三个静载步经 Python 复现 `tests/cantilever.cpp` 的值（1e-6 判据）；curved 的 bisection 由 Python 驱动、`load_factor` 轨迹与 C++ 一致。
7. N=500 的 `read_nodes(out=...)` 与逐点 `GetNode` 抽查 3 点的 position/displacement/velocity 布局一致（列偏移 `POS=0, DISP=7, VEL=14, ACC=20, LOAD=26`），四元数符号按 `q ~ -q` 归一比较。
8. 1e4 步循环：稳态无新分配（同 `out` 数组复用），单次调用 <5 µs，RSS 不增长；总绑定开销 < 求解墙钟 5%。
9. 不收敛路径：静载过大时 `step()` 返回 `converged=False` 且状态回滚，无异常；`strict=True` 抛 `NotConvergedError`。
10. 错误路径：`dt<=0`、section `s` 越界、`AddConstraint` 在首步后调用 → 映射到 `InvalidArgumentError`/`OutOfRangeError`/`StateError`，`str(e)` 含 C 侧消息，进程不崩。
11. `with` 退出后所有方法抛 `RuntimeError`；`close()` 两次安全；`del sim` 后无 double-free（glibc/valgrind smoke 可选）。
12. 14 个 golden 仍由 ctest 门禁；Python xval 先覆盖 `iea15mw`（几何已在 `xval/data/iea15mw_beam.tsv`，数据驱动）+ 2 个解析用例（`spring_mass`/`precession`），其余不复制工况定义；"工况定义单一来源（`xval/cases/*.tsv` 供 C++/Python 共用）"作为后续重构项登记。
