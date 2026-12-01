# 文档索引

本目录是 libgebt 的文档入口。按主题分三块：ABI 与绑定决策、数值对照审计、历史归档。
仓库根目录的 [README](../README.md) 负责项目概览与构建/测试，本索引负责"要深入时读哪一份"。

## 当前文档

### ABI 与绑定

- [abi_overview.md](abi_overview.md) — **C ABI 唯一权威决策表**：v1 范围（梁 + 4 种约束）、两级 handle、状态码、结构体/函数族、实现状态；各份备忘与本文冲突时以本文为准。
- [abi_handle_design.md](abi_handle_design.md) — 两级 handle（`gebt_model` / `gebt_system`）的取舍论证、生命周期与所有权规则。
- [abi_error_model.md](abi_error_model.md) — 状态码 + per-handle `last_error` 两段式错误模型，以及 C++ 异常跨 C 边界的单点转码。
- [abi_array_layout.md](abi_array_layout.md) — 6×6 行主序、节点 AoS、`stride_bytes` 批量接口与 numpy 映射规则。
- [python_binding_options.md](python_binding_options.md) — Python 绑定选型：ctypes over C ABI，含打包与 CI 路径；Python 封装本身尚未实现。

### 数值对照

- [upstream_parity_audit.md](upstream_parity_audit.md) — 对 kynema-fmb `be5bd1b` 的汇总审计：A/B/C/D/E 判定、9 条 C 类处置、14 个动态交叉验证用例实测、后续移植顺序。
- [intentional_deviations.md](intentional_deviations.md) — 两处有意偏离的数学论证与实测：不实现 Bottasso 乘子缩放；约束旋转残差用 principal log 而非 `sinθ·a`。
- [audit/README.md](audit/README.md) — 五份切片审计的导读、判定分类与上游源码获取说明（上游源码不在本仓）。
- [audit/01_driver.md](audit/01_driver.md) — generalized-α 驱动与状态更新（`step`、`state`）。
- [audit/02_kernels.md](audit/02_kernels.md) — 梁单元/质量/弹簧内核与 math 工具对照。
- [audit/02b_dd1_check.md](audit/02b_dd1_check.md) — `D_D1` 刚度切线缺项的中心差分实验：撤销该 C 类，证明刚度块是精确 Jacobian。
- [audit/03_solver.md](audit/03_solver.md) — 装配、约束、dof 编号与线性求解。
- [audit/04_api.md](audit/04_api.md) — 公共 API / 数据模型形态对照（写于 `api/` 层实现之前）。
- [audit/05_tests.md](audit/05_tests.md) — kynema-fmb 测试盘点与 dynamic 用例移植清单。

> `audit/04_api.md` 与四份 ABI/绑定备忘写于实现之前，其中"api 层未实现""C ABI 尚未实现"等陈述是
> 当时的事实基线；当前实现状态以 [abi_overview.md](abi_overview.md) §2 与 `include/gebt/gebt_c.h` 为准。

## 历史与归档

- [archive/README.md](archive/README.md) — 归档目录说明与三份历史文档一览。
- [archive/api_design.md](archive/api_design.md) — 最初的 C ABI 设计草案，已被 `abi_overview.md` 与已实现的 `gebt_c.h` 取代。
- [archive/api_compile_proof.txt](archive/api_compile_proof.txt) — 声明期（无实现）的编译证明，历史记录。
- [archive/numerical_tangent_audit.md](archive/numerical_tangent_audit.md) — 修补前的切线数值基线，结论已被 `audit/02b_dd1_check.md` 与 `upstream_parity_audit.md` §5 更新。

## 建议阅读顺序

- **新人上手**：[README](../README.md) → [abi_overview.md](abi_overview.md) → `include/gebt/api/*.hpp` + `src/api/*.cpp`（C++ 门面）→ `include/gebt/gebt_c.h`（C ABI）。
- **数值对照 / 复现**：[upstream_parity_audit.md](upstream_parity_audit.md) → [audit/README.md](audit/README.md) 及 `audit/*` → [xval/README.md](../xval/README.md)（golden、判据与再生成）。
- **历史沿革**：[archive/README.md](archive/README.md)。
