# 归档文档

本目录保存**已被取代**的历史文档：它们记录的是写实现之前的设计草案、声明期的编译证明和修补前的
数值基线，不再描述当前仓库状态，也不作为接口或数值结论的依据。保留它们是为了回溯设计沿革、
复现当时的证据链。

当前文档见 [../README.md](../README.md)（文档索引）。

| 文件 | 是什么 | 状态 |
|---|---|---|
| [api_design.md](api_design.md) | 最初的 C ABI 设计草案：v1 范围取舍（先梁 + 固定/预给边界条件，气动留在 Python/Julia 侧）、操作清单与验收思路 | 已被 [abi_overview.md](../abi_overview.md)（权威决策）和已实现的 `include/gebt/gebt_c.h` + `src/api/c_api.cpp` 取代 |
| [api_compile_proof.txt](api_compile_proof.txt) | 声明期（`include/gebt/api/*.hpp` 只有声明、尚无实现）的语法检查记录，证明 POD-at-the-boundary 约定可编译 | 历史记录；门面与 C ABI 现已实现，该编译证明不再是接口状态的依据 |
| [numerical_tangent_audit.md](numerical_tangent_audit.md) | 修补前的梁单元切线与离散残差数值核对：误差定位、材料阻尼/偏心质量切线问题、探针数据 | 结论已被 [../audit/02b_dd1_check.md](../audit/02b_dd1_check.md)（FD 证明当前刚度块是精确 Jacobian，2.3e-10）与 [../upstream_parity_audit.md](../upstream_parity_audit.md) §5 更新 |

归档规则：

- 只移动、不删除；每份归档文件顶部都有一段中文头注，说明历史状态、被谁取代与保留原因。
- 归档文档内部指向 `src/`、`tests/` 的相对链接已按新位置修正，内容本身不改写。
- 新增归档时请同时更新本表与 [../README.md](../README.md) 的"历史与归档"一节。
