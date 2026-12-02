# C ABI 错误模型设计
> 只读设计备忘（不改代码、不提交）。**入口命名与 handle 分层以 [abi_overview.md](abi_overview.md) 为准。**C ABI 头文件 `include/gebt/gebt_c.h`（v1.1 已实现，`GEBT_ABI_VERSION == 0x00010001`；`include/gebt/api/types.hpp:19`）是入口名的唯一依据；本文只定错误模型。事实基准：libgebt `dev`、kynema-fmb `be5bd1b`。

## 结论
- 采用 **方案 C（分层混合）**：可失败入口一律返回 `int` 状态码（`typedef int gebt_status`），详情写入 per-handle `last_error`（两段式长度查询 + 调用方缓冲）；回调只做诊断日志，**永不是错误通道**，可不注册。
- 符号约定：`0` 成功、`<0` 错误、`>0` 非错误状态；调用方只需 `rc < 0` 判错，C89 / Fortran `bind(C)` / ctypes / Julia `ccall` 都能直接表达。
- 双通道分离：`Step` 的返回码只表示"调用完成"，收敛与否走 out 结果结构；**不收敛不是错误**（`types.hpp:107-115`；kynema `blade_interface.hpp:42`）。
- 异常绝不跨 C 边界：每个 `extern "C"` 入口是 `noexcept` 薄壳，只有一处集中 catch→码 的转换；`catch(...)` 兜底 `GEBT_INTERNAL`。
- C++ `api/` 层保持现有异常策略、不新增检查；C ABI 只转码，不重新分类。
- 消息所有权归句柄：固定缓冲、错误路径零分配；下次失败写入或 `destroy` 时失效；`bad_alloc` 用静态串。
- 冻结：码值只增不删、不复用；`GEBT_ABI_VERSION` + 边界结构体首字段 `struct_size`。
- 相对 kynema 的必要偏离只有"把异常码化"这一层；`Step()` 的 bool、异常分类、POD 边界全部保持。

## 方案对比

| 维度 | A：状态码 + last_error | B：注册错误回调 | C：混合（码 + last_error + 诊断回调） |
|---|---|---|---|
| 可移植性 | 最好：`int` + `char*`，C89 / Fortran `bind(C)` / ctypes / `ccall` 直接可用 | 最差：函数指针 + 调用约定；Fortran 回调、Python ctypes 回调需保 GIL，易死锁/崩溃 | 同 A：回调是可选增强，最小调用面不变 |
| 线程安全 | per-handle 天然隔离；全局兜底才需 TLS | 注册表是全局可变状态，需原子/锁；回调也在任意线程触发 | per-handle + TLS 兜底；回调指针 atomic 发布 |
| 重入/嵌套 | 查询式，无重入问题 | 回调在出错栈上同步执行，禁止重入否则递归 | 回调禁止回调；`last_error` 可在任意点查询 |
| 消息所有权/生命周期 | 库持有到句柄销毁；调用方给缓冲，无分配 | 指针仅在回调期间有效，易悬垂；异步回调更糟 | 同 A |
| 可忽略错误继续 | 可（丢返回值即可，错误不推送） | 不可（回调必被调用，日志与错误耦合） | 可（不注册即退化为 A） |
| ABI 稳定性 | 高：签名不变，新增码值/函数兼容 | 中：回调签名与注册函数本身成为 ABI，行为随注册变化 | 高 |
| 无分配/嵌入式友好 | 是（两段式固定缓冲） | 是（但仍需全局注册存储） | 是 |
| 与 C++ 异常层映射成本 | 低：边界一个转换函数 | 中：catch 内调用回调，须保证不抛不分配 | 低：A + 一个可选 sink |

## 推荐方案（含枚举与函数契约表）

三层分工：**返回码**管错误分类与调用控制流；**结果结构**管数值结论（收敛、载荷因子、线性求解是否失败）；**可选诊断回调**只写日志（`typedef void (*gebt_diag_fn)(gebt_status code, const char* msg, void* user);`，`gebt_set_diag_callback(h, fn, user)` 注册，不注册不影响任何返回码）。C 侧不用 `enum` 类型本身（`-fshort-enums` 与编译器差异会改宽度），用 `typedef int` + 匿名枚举常量：

```c
typedef int gebt_status;                        /* ABI 宽度固定为 C int */
enum {
    GEBT_OK                  =  0,  /* 调用完成；数值结论见 out 参数 */
    GEBT_NOT_CONVERGED       =  1,  /* 非错误状态：求解完成但未收敛（当前 ABI 不返回，见下） */
    GEBT_INVALID_ARGUMENT    = -1,  /* 输入自相矛盾：无参考轴点/无截面/element_order<1/退化铰轴 */
    GEBT_OUT_OF_RANGE        = -2,  /* 索引或数值域越界：node id、非正 time_step/tolerance */
    GEBT_INVALID_STATE       = -3,  /* 时序/对象状态：Step 后 AddConstraint、无存档 Restore、moved-from */
    GEBT_SIZE_MISMATCH       = -4,  /* 调用方缓冲不足：消息被截断或数组写不下 */
    GEBT_LINEAR_SOLVE_FAILED = -5,  /* Assembler::Solve 返回 false（因子化/回代失败） */
    GEBT_OOM                 = -6,  /* std::bad_alloc；错误路径不再分配 */
    GEBT_INTERNAL            = -7,  /* 其它 std::exception / catch(...) 兜底 */
    GEBT_MODEL_FROZEN        = -8   /* finalize 之后的 model_add_*（追加码，向后兼容） */
};
```

- 冻结与未知码：`0` 与 `-1..-8` 永不变义、不复用；新错误从 `-9` 起追加，新非错误状态从 `+2` 起追加，作废码留空不回收；未知负码一律按 `rc < 0` 判失败并用通用错误兜底（Python → `RuntimeError`）。
- ABI 版本：`gebt_abi_version()` 返回 `GEBT_ABI_VERSION`；跨边界结构体（`gebt_step_result`、`gebt_node_data`、`gebt_version`）首字段 `size_t struct_size`，库端按调用方给的长度解释，新增字段只追加。
- `GEBT_NOT_CONVERGED` 与 `Step` 的 bool 共存：`gebt_step` 固定返回 `OK`，收敛走 `out->converged`（与 kynema 一致）；`+1` 保留给二期"只能返回一个整数"的便捷入口，语义冻结为"求解完成但未收敛、静态步已回滚到上次收敛构型"（`step.cpp:254-261`），并让调用方可用 `rc>0` 做三分法。
- `GEBT_LINEAR_SOLVE_FAILED`：对应 `Assembler::Solve` 的三处 `return false`（`assembler.cpp:328,332,336`）；现状 `NewtonIterations` 把"因子化失败"与"迭代耗尽"都折叠成 `converged=false`（`step.cpp:82-85`），C ABI 无法区分；一期由 `gebt_step_result.linear_solve_failed` 标志报告（需 C++ `StepResult` 增一个 bool，属观测性改动），码本身保留给二期显式线性求解入口与严格模式。

下表只列各入口**可能返回**的码（`-1..-7` 含义见上）；未列出的码不会出现。

| 入口类（示例名） | 可返回码 | 依据 / 说明 |
|---|---|---|
| 创建、构建 `gebt_create*` | OK、-1、-3、-6、-7 | 唯一大分配点；`Build()` 抛 invalid_argument/runtime_error（`builders.hpp:347-348`） |
| 销毁 `gebt_destroy` | 无返回（`void`） | NULL 安全，不产生错误 |
| 添加约束 `gebt_add_constraint` | OK、-1、-2、-3、-6 | `interface.hpp:300-303`：节点越界 -2、退化铰轴 -1（`constraints.cpp:63-65`）、Step 之后 -3 |
| 运行期 prescribed 位移 `gebt_set_root_displacement` | OK、-2、-3 | `interface.hpp:316-319`；无 prescribed root 即 `blade_interface.cpp:106` 语义 → -3 |
| 步进 `gebt_step` | OK、-3、-6、-7 | 不收敛仍 OK；moved-from/空模型 -3（`interface.hpp:161`）；因子化失败见结果结构 |
| 存档/恢复 `gebt_save_state` / `gebt_restore_state` | OK、-3、-6 | 未 SaveState 即 Restore → -3（`interface.hpp:180`） |
| 单点读取 `gebt_get_node/body/root_node/tip_node/node_at/beam_input` | OK、-2、-6 | `interface.hpp:195,206,212,217-234` |
| 批量写入调用方数组 `gebt_get_nodes`、`gebt_get_constraint_loads` | OK、-2、-4、-6 | 先查 `gebt_num_nodes` / `gebt_num_constraint_dofs`；容量不足 -4 |
| 载荷 `gebt_set_node_load/add_node_load/set_load/add_load/set_tip_load/clear_loads` | OK、-1、-2 | 节点/分量越界 -2（`interface.hpp:243,249,276`）；s∉[0,1] 或 body 不存在 -1（`interface.hpp:264`） |
| 求解参数 `gebt_set_time_step/damping_factor/static_load_retries/...` | OK、-1、-2 | 非正 time_step、rho∉[0,1] → -2（`builders.hpp:247-256`）；retries==0 → -1（`builders.hpp:280`） |
| 纯查询与错误/版本查询 `gebt_num_*/gebt_time/gebt_last_error*`（`noexcept` 源） | OK、-4 | 纯查询无错误通道（moved-from 返回 0/0.0）；只有 `gebt_last_error` 因截断返回 -4，见下节 |

**分类不重排**：`NodeAt` 对 s∉[0,1] 按 `interface.hpp:232` 是 OUT_OF_RANGE，而 `SetLoad` 对同一输入是 INVALID_ARGUMENT（`interface.hpp:264`）——C ABI 按 C++ 实际异常 1:1 转码，不自行统一；该不一致应在 C++ `api/` 层修正，修正前以现行为准（验收固化两例）。

**Python 侧映射（ctypes）**：`errcheck` 中 `rc < 0` 立即读 `last_error` 再抛；`rc > 0` 返回状态对象。

| 码 | Python 异常 |
|---|---|
| OK | 返回结果（`Step` 另带 `.converged`） |
| NOT_CONVERGED（当前不返回） | `NotConverged(RuntimeError)`，仅 strict 模式由 wrapper 从 `converged == 0` 抛出 |
| INVALID_ARGUMENT | `ValueError` |
| OUT_OF_RANGE | `IndexError`（数值域错误也走这里；可用 `GebtRangeError(IndexError, ValueError)` 双继承改善可读性） |
| INVALID_STATE | `RuntimeError` |
| SIZE_MISMATCH | `GebtSizeError(RuntimeError)`，调用方扩容重试 |
| LINEAR_SOLVE_FAILED | `GebtLinearSolveError(RuntimeError)` |
| OOM | `MemoryError` |
| INTERNAL | `RuntimeError`（保留 C 侧消息） |

读取时机：`rc < 0` 后**立刻、同线程、同句柄**读取；此后任何失败调用会覆盖；成功调用不写也不清（避免无谓分配，也便于事后诊断）。Python 不要注册 C 诊断回调（跨语言回调需 GIL，`ctypes` 下易崩溃），一律靠 `last_error` 取消息。

## last_error 语义

- 归属与存储：句柄内固定 `char msg[GEBT_ERROR_MESSAGE_MAX]`（建议 1024）+ `size_t len`；错误路径只做 `memcpy`，不分配。句柄为不透明类型 `typedef struct gebt_handle gebt_handle;`，首字段 `size_t magic`（实现内部字段，不属于 ABI 布局；整型统一 `size_t`）。
- 写入时机：仅 `rc < 0` 的调用写入；成功调用不清空（读的人必须在判错分支里读）。首次失败前为空串。
- 两段式 API：`size_t gebt_last_error_size(const gebt_handle* h)` 返回所需字节数（含 NUL；0 = 无消息）；`gebt_status gebt_last_error(const gebt_handle* h, char* buf, size_t cap, size_t* out_len)` 复制消息。
- 截断语义：最多写 `cap-1` 字节且**总是** NUL 结尾；`*out_len` 返回完整长度（不含 NUL）；`cap == 0` 且 `buf == NULL` 时只查询；截断返回 `GEBT_SIZE_MISMATCH`（缓冲仍可安全打印），完整复制返回 `OK`。库端自身把超长消息截到 `GEBT_ERROR_MESSAGE_MAX`，故 `last_error_size` 是准确值。
- 句柄销毁后：消息随句柄释放，**不得再查询**（悬垂指针为 UB）；`gebt_destroy(NULL)` 无操作。
- 未知/空句柄兜底：入口先校验 magic cookie，NULL 或 cookie 不符 → `GEBT_INVALID_ARGUMENT`（不进入对象）；此时消息写入 **thread-local 兜底槽**，同一对 API 用 `h == NULL` 读写它。这同时覆盖"还没有句柄的创建失败"。
- 已释放句柄无法可靠检测（内存可能复用），头文件明确"destroy 后句柄失效"；debug 构建用 cookie 提高检出率，release 不承诺。
- 多线程：**同一句柄不是线程安全的**（内部状态 + `last_error` 都会写）；不同句柄跨线程并发安全；TLS 兜底按线程独立。回调在触发线程同步执行，禁止在回调内调用任何库函数（重入），且 sink 不得抛出。

## C++ 异常到状态码的映射

C++ `api/` 层继续按 `types.hpp:92-115` 抛异常；C ABI 的每个入口只包一层 `Guard`，转换只写在这一处：

```cpp
template <class F>
static gebt_status Guard(gebt_handle* h, F&& body) noexcept {
    try {
        body();
        return GEBT_OK;
    } catch (const std::invalid_argument& e) {   // 输入自相矛盾
        return h->Fail(GEBT_INVALID_ARGUMENT, e.what());
    } catch (const std::out_of_range& e) {      // 索引/数值域越界（含非正 time_step）
        return h->Fail(GEBT_OUT_OF_RANGE, e.what());
    } catch (const std::runtime_error& e) {     // 时序/状态错误
        return h->Fail(GEBT_INVALID_STATE, e.what());
    } catch (const std::bad_alloc&) {           // 必须先于 std::exception
        return h->Fail(GEBT_OOM, "out of memory");
    } catch (const std::exception& e) {         // 未预料的标注异常
        return h->Fail(GEBT_INTERNAL, e.what());
    } catch (...) {                             // 兜底，异常绝不外泄
        return h->Fail(GEBT_INTERNAL, "unknown exception");
    }
}
```

- 捕获顺序：`invalid_argument` 与 `out_of_range` 是 `logic_error` 的两个兄弟（彼此无继承），顺序无所谓，但都必须排在 `std::exception` 之前；`bad_alloc` 也必须在 `std::exception` 之前。将来若加 `logic_error` 兜底，须放在这两个派生类之后。
- `e.what()` 在 catch 内立即复制进句柄缓冲，异常对象销毁后消息仍有效——消息生命周期在边界一次解决。`Fail()` 必须 `noexcept`，缓冲写满即截断。
- 不重新分类：C++ 层用 `out_of_range` 同时表达"索引越界"与"非正 time_step"（`builders.hpp:247-248`，对齐 kynema `solution_builder.cpp:38`），C 侧 `GEBT_OUT_OF_RANGE` 注释照抄该语义，不拆成两个码。
- 前提：库必须有异常支持（`types.hpp:38` 引入 `<stdexcept>`），不承诺 `-fno-exceptions` 构建。
- 纯 `noexcept` 的 C++ getter 不经过 try；`Step` 与 `Assembler::Solve` 的 bool 不参与转码，只进结果结构。

## 与 kynema-fmb 的偏移

| 项 | kynema-fmb（be5bd1b） | libgebt 决定 | 判定 |
|---|---|---|---|
| C++ interface 错误风格 | 异常：`interfaces/components/beam.cpp:35,66,69,72,75`、`beam_input.hpp:56` 为 invalid_argument；`solution_builder.cpp:38,46` 为 out_of_range；`interfaces/blade/blade_interface.cpp:106` 为 runtime_error | `api/` 层保持同三类异常、同场景（`types.hpp:92-115`） | 保持 |
| C ABI | **没有库级 C ABI**；唯一 `extern "C"` 是 Bladed 控制器插件（`utilities/controllers/discon.hpp:5-25`） | 新增 `gebt_c.h`：异常必须码化，否则跨边界 UB | 必要偏离 |
| 数值失败通道 | `Step()` 返回 bool（`interfaces/blade/blade_interface.hpp:42`），线性求解失败也折叠为 false | C++ `Step()` 仍返回 bool（`interface.hpp:163`）；C 侧 = `OK` + out `converged` + `linear_solve_failed` | 保持 + 显式化 |
| 错误码/消息先例 | 插件 ABI 自己就是 `int* aviFAIL`（0 成功/>0 警告/<0 失败）+ `char* avcMSG` 调用方缓冲（`discon.hpp:13-23`） | 采用同构的"符号约定 + 调用方消息缓冲"，不与 kynema 生态冲突 | 与既有先例一致 |
| `runtime_error` 语义 | 除状态错误外还承担文件 I/O 失败（`interfaces/turbine/turbine_interface.cpp:652,663`） | libgebt 无 Outputs/文件 I/O，`runtime_error` 只剩"时序/状态" → `INVALID_STATE` 无损 | 必要收窄 |
| 错误处置风格 | 可选组件失败时 catch 后降级继续（controller，`interfaces/turbine/turbine_interface.cpp:80-91`） | libgebt 无可选组件；C ABI **不静默降级**，一律码 + `last_error` | 有意偏离 |

结论：必要偏离只有"新增 C 边界并把异常码化"一处；C++ 层的异常类型、`Step()` 的 bool、POD 边界（`types.hpp:5-34`）都保持，使 C 侧与 C++ 侧、libgebt 与 kynema 可以逐条对照。

## 验收清单

- [ ] 无异常逃逸：每个 `extern "C"` 入口做一次必然抛异常的调用（`element_order=0`、node id 越界、Step 后 AddConstraint），断言精确负码 + `last_error` 非空 + 进程不终止；确认每个入口都经 `Guard`。
- [ ] 映射矩阵单测：invalid_argument→-1、out_of_range→-2、runtime_error→-3、bad_alloc→-6、未知 `std::exception`→-7 各一例；另固化 `SetLoad`/`NodeAt` 对 s 的分类差异（先按现行为断言，C++ 层修正后同步更新）。
- [ ] 非收敛 ≠ 错误：高载 curved beam 场景（`tests/curved_bending.cpp`）`gebt_step` 返回 OK、`converged==0`、`load_factor<1`、`last_error` 为空，状态回滚与 `step.cpp:254-261` 一致。
- [ ] `last_error` 两段式：cap=0 得到 needed；cap=needed-1 返回 -4 且 NUL 结尾；cap=needed 返回 OK；成功调用不清消息；destroy 后不再查询（文档 + 负例）。
- [ ] 线程与回调：两线程各持一句柄并发失败/Step，消息互不串；同句柄并发在头文件明确禁止（TSAN 例外记录）；不注册回调时行为逐字节等价，注册后每失败恰一次、在调用线程，且回调内调用库被文档禁止。
- [ ] ABI 冻结：`GEBT_ABI_VERSION`/`struct_size` 的旧头+新库、新头+旧库 smoke 通过；码值 diff 仅允许追加。
- [ ] Python：`errcheck` 按上表抛异常；非收敛默认 `return False` 不抛；strict 模式抛 `NotConverged`；`rc<0` 后立即读 `last_error`。
