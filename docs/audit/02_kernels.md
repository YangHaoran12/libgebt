> 状态（2026-12-01）：本文是 2026-11-30 审计快照；文中"刚度块 `D_D1` 疑似缺项（C）"已由
> `02b_dd1_check.md` 实测撤销（libgebt 切线是自身残差的精确 Jacobian，降为 B）。

# 梁单元数值内核对照

只读审计。libgebt 侧：`src/system/beam_kernels.cpp`、`src/elements/beams.cpp`、`src/math/*`、对应头文件；上游：固定 commit `be5bd1b` 镜像 `.refsrc/kynema-fmb-be5bd1b-src/`（下文简写 `kn/`）。行号全部自 read 核对，旧报告未当作证据。符号：A 等价｜B 有意偏离·已论证｜C 未论证/疑似错误｜D 未移植｜E API 形态差异。

## 结论摘要

- [高] **A** 残差链路逐式一致：QP 插值、归一化、`eps/kappa/eps_dot/kappa_dot`、`FC/FD/FD1/FD2`、`FI/FG`、`C*/M*/D*` 与上游对应函数同式；`qp_Fe`/`node_FX` 上游恒为 0（`kn/elements/beams/create_beams.hpp:126-127` 清零后无人写），libgebt 省去不改变数值。
- [高] **A** 惯性/阻尼切线块逐项一致：`c1*D + c2*G_D1 + c3*D_D2 + c4*(G_I+G_D2)` 被正确复现；陀螺阵 `G_I` 已合入阻尼块（`omega~rho - tilde(rho omega)` 与 `-tilde(...) - omega~tilde(...)` 的符号/转置逐项核对）。
- [高] **D** 未移植：`elements/masses/*`（单节点刚体）、`elements/springs/*`、`GenerateStiffnessMatrix/GenerateMassMatrix`、`HollowCircle`、`least_squares_fit`。含点质量/弹簧/工程常数截面的 dynamic 模型无法复现。
- [中] **C 疑似** 刚度切线块：libgebt 用残差解析导数融合实现，上游用 17 个 QP 矩阵四族分解；c2/c3/c4 族可逐块对应，但上游 `D_D1`（`D12 tilde(omega)`/`D22 tilde(omega)`，`kn/system/beams/calculate_D_D1.hpp:35-41`）在 c1 族没有对应（libgebt c1 族只含 `C`，`src/system/beam_kernels.cpp:256`）。需实测，见末节。
- [中] **B/需实测** 不能声称整链逐位一致：旋转截面矩阵为 6x6 乘积（`beam_kernels.cpp:57-63`）而非上游四个 3x3 Gemm（`kn/system/masses/rotate_section_matrix.hpp:47-50`）；`FI` 头 3 行结合顺序不同；融合切线标量因子重结合；`qp_r0` 走上游 setup 的 `NormalizeQuaternion` 短接路径（`kn/math/quaternion_operations.hpp:146-153`）。
- [低] **B** 防御性偏离：零长四元数返回 identity（上游逐分量直除无零检查，`kn/system/beams/interpolate_to_quadrature_point_for_stiffness.hpp:37-40`）、`eta` 的 `|m|>1e-12` 守卫（上游不守卫，`kn/system/masses/calculate_mass_matrix_components.hpp:13-17`）、`J<=0`/`n_nodes<2` 抛异常、Newton 未收敛静默返回（上游抛异常，`kn/math/interpolation.hpp:213-218`）。只影响退化输入。
- [低] **A/E** math 工具：quaternion 全部表达式、4x3/3x4 约定、w-首序逐项相同；`tilde/axial/AX` 相同；GL/GLL 由 Newton 生成而非上游 1–20 硬编码表（上游 >20 抛异常，`kn/math/gl_quadrature.hpp:180-181`、`gll_quadrature.hpp:377-378`）。

## 对照表

| 主题 | libgebt | kynema-fmb | 判定 | 影响 | 建议 |
|---|---|---|---|---|---|
| QP 状态插值 | `beam_kernels.cpp:129-153`（`phi` 插值 r/r0/ω/u_ddot/ω_dot，`shape_deriv/J` 插值 u′/r′/u_dot′/ω′） | `kn/system/beams/interpolate_to_quadrature_point_for_{stiffness,inertia,damping}.hpp:25-46`、`kn/elements/beams/interpolate_QP_state.hpp:91-136` | A｜高 | 逐分量同式同序 | 保持 |
| r 归一化 | `beam_kernels.cpp:154-157` 直除，零长→identity | 同上三文件 `:37-40/:36-39/:43-46` 直除无守卫；setup 路径 `kn/elements/beams/interpolation_operations.hpp:48-63` 有 identity 兜底 | B｜低 | 退化输入（r_sum=0）改行为 | 注释改引 `interpolation_operations.hpp` 而非 setup 路径 |
| 应变 ε/κ | `beam_kernels.cpp:184-188`（`x0′+u′−R(r)x0′`，`2E(r)r′`，r′ 原始未归一化） | `kn/system/beams/calculate_strain.hpp:27-46` | A｜高 | 同式；上游 `-(Rx0'−u'−x0')` 的结合差 | 可接受（ulp 级） |
| 应变率 | `beam_kernels.cpp:192-194`（`u_dot′−ω~R(r)x0′`，`ω′+ω~κ`） | `kn/system/beams/calculate_strain_dot.hpp:31-47` | A｜高 | 同式同序 | 保持 |
| 参考线 J、x0′ | `elements/beams.cpp:92-99`（`J=|ΣdN/dξ·x0|`，`x0′=ΣdN/dξ·x0/J` 单位切向） | `kn/elements/beams/calculate_jacobian.hpp:56-75`、`create_beams.hpp:131-157` | A｜高 | `sqrt(pow,2)` vs Eigen `norm` 可能 1ulp | 逐位断言需实测 |
| 基函数、xi 映射 | `elements/beams.cpp:75,81-87`，`math::Lagrange*Weights` | `kn/elements/beams/populate_element_views.hpp:36-78` | A｜高 | 同式；`2s−1` 映射一致 | 保持 |
| 截面→QP `C*/M*` | `elements/beams.cpp:101-118`（`2s−1`、`LinearInterpWeights` 线性插值） | `kn/elements/beams/populate_element_views.hpp:81-141` | A｜高 | 同式同权重 | 保持 |
| 截面属性生成 | 无（用户直接给 `Mat6 C_star/M_star`，`include/gebt/model/model.hpp:28-32`） | `kn/elements/beams/generate_sectional_properties.hpp:41-103,128-172`、`hollow_circle_properties.hpp:94-123` | D｜中 | EA/EI/GA/GKt、偏心和空心圆截面无法由输入生成 | 补 `Generate*` 助手；仅影响建模层 |
| `FC/FD/FD1/FD2` 符号/转置 | `beam_kernels.cpp:197-213`（`FD(3:6)=x0pup~^T FC(0:3)`，`FD2(3:6)=x0pup~^T FD1(0:3)`，arm 见 `:200`） | `kn/system/beams/calculate_force_{FC,FD,FD1,FD2}.hpp`（`:22`、`:25-28`、`:22`、`:51-56`）、`calculate_temporary_variables.hpp:23-27` | A｜高 | 同式；`D` 全阵时 `FD2`≡`D11 eps+D12 kap` | 保持 |
| `FI/FG` | `beam_kernels.cpp:231-242` | `kn/system/masses/calculate_{inertial,gravity}_force.hpp:38-52,25-27` | A｜高 | `FI` 头 3 行因子结合顺序不同（`mass*(...)*eta` vs `mass*ω~²+mass*ω̇~`） | 若要逐位需照抄上游结合顺序 |
| `Dstar` 与零阻尼短路 | `beam_kernels.cpp:65-72,166-179`（`mu_i*Cstar_ij`，全零短路） | `kn/system/beams/calculate_quadrature_point_damping_values.hpp:70-83,159-164` | A｜高 | 等价（含 `-0.0==0.0` 语义）；`gamma′=0` 时 libgebt 另加短路，结果同 0 | 保持 |
| 惯性/阻尼切线块 | `beam_kernels.cpp:390-408,429-434` | `kn/system/beams/integrate_inertia_matrix.hpp:90-92` + `calculate_G_D1.hpp:44-54`/`calculate_G_D2.hpp:57-63`/`calculate_D_D2.hpp:41-47` | A｜高 | `c1D+c2G_D1+c3D_D2+c4(G_I+G_D2)`、`beta′*Muu` 全对上 | 保持 |
| 陀螺阵并入 | `beam_kernels.cpp:395-398,404-405` | `kn/system/masses/calculate_gyroscopic_matrix.hpp:45-59`、`calculate_G_D2.hpp:57-63` | A｜高 | 正确合入阻尼块（`G_I` 两族 + `arm^T*VD` 的 `G_D2`） | 保持 |
| 刚度切线块 | `beam_kernels.cpp:250-306,415-437`（融合解析导数） | `kn/system/beams/{calculate_Ouu,calculate_Puu,calculate_Quu,calculate_D_D1,calculate_K_D1,calculate_K_D2,calculate_P_D2}.hpp` + `integrate_stiffness_matrix.hpp:67-101`（调用处 `qp_K_E1/qp_K_E2` 实为 Ouu/Quu，`calculate_quadrature_point_values.hpp:154-159`） | C 疑似｜中 | c2/c3/c4 族可对应；`D_D1` 无对应项 | 见末节差分测试；若确认缺项需补 `D_D1` 型刚度贡献 |
| `T^T` 后乘/装配 | `beam_kernels.cpp:419-422`；`include/gebt/state/state.hpp:9-10` 存 `T^T` | `kn/system/beams/calculate_system_matrix.hpp:49-61`、`kn/system/calculate_tangent_operator.hpp:49-64` | A｜高 | 位置/条件一致（stiffness∧tangent 才后乘），mass/damping 不后乘 | 保持 |
| 残差求和顺序 | `beam_kernels.cpp:331-350`（先算全部 core，仍 node 外层/qp 内层） | `kn/system/beams/integrate_residual_vector.hpp:36-52`（node 外层/qp 内层） | A｜高 | 提 core 不改变累加序；去掉的 `-Fe/-node_FX` 是精确 0，`x−0.0=x` | 残差可称逐位一致，但前提 QP 值一致（见旋转矩阵/FI 行） |
| 切线累加/结合 | `beam_kernels.cpp:410-440`（mass/damping/stiffness 分三个累加器，装配时相加） | `integrate_stiffness_matrix.hpp:99-100`、`integrate_inertia_matrix.hpp:90-92`（`beta′Mij+gamma′Gij+S` 同一累加器逐 qp 加） | B｜中 | 同一 (i,j) 逐 qp 顺序同，但分组/结合不同 → ulp 级差，不能声称逐位 | 可以接受；若要逐位需复刻上游四系数 A/B/C/D 的乘序 |
| quaternion_operations | `src/math/quaternion.cpp:12-153` | `kn/math/quaternion_operations.hpp:15-188` | A｜高 | 表达式、常数（`1e-12`/`1e-16`）、`[w,x,y,z]`、E 的 3x4、`exp/log` 一致 | 保持 |
| vector/matrix_operations | `include/gebt/math/types.hpp:24-39` | `kn/math/vector_operations.hpp:10-20`、`kn/math/matrix_operations.hpp:17-31,44-49,51-83` | A（`RotateMatrix6` 除）｜高 | `tilde`、`axial`（含 1/2）、`AX` 一致；`RotateMatrix6` 未移植但 `RotateSectionMatrix` 等价 | 保持 |
| GL/GLL/interpolation | `src/math/quadrature.cpp:70-198`（Newton 任意阶） | `kn/math/{gl,gll}_quadrature.hpp`（1–20 表，>20 throw）、`kn/math/interpolation.hpp:70-156,169-224`（GLL Newton） | E｜低 | 数值 ~1e-16 相对差；上游阶数上限 | 保留 Newton，但补 >=20 阶的浮点回归 |
| 点质量元素 | 无 | `kn/elements/masses/masses.hpp:16-56`、`kn/system/masses/calculate_quadrature_point_values.hpp:42-161` | D｜高 | 残差 `Fi−Fg`、矩阵 `beta′Muu+gamma′Guu+Kuu*T` 缺；dynamic 总质量/惯量与响应偏差 | 不实现，但对照用例须排除带 `M_star` 点质量的模型 |
| 弹簧元素 | 无 | `kn/elements/springs/springs.hpp:13-61`、`kn/system/springs/calculate_quadrature_point_values.hpp:30-90`（`c1=k(l_ref/l−1)`，`A=(c1−c2l²)I−c2 r~²`） | D｜中 | 2 节点仅平移 dof，弹簧力/刚度缺；teeter/拉索类模型不可比 | 同上，用例层面排除 |
| API/形态 | `BeamElementData`+`std::vector<Mat6>`；无 `qp_x`、无 `qp_Fe` | Kokkos View/SIMD；有 `qp_x`/`qp_Fe` | E｜低 | 数值不变；分布式载荷/状态快照能力缺失 | `qp_Fe` 若要外部载荷请走 `State::f` 并记录 |
| least_squares_fit/RotateMatrix6 | 无（builder 用输入 keypoint） | `kn/math/least_squares_fit.hpp` 仅 `interfaces/components/beam.cpp:97,106` 使用 | D/E｜低 | 不影响单元内核；影响由点云拟合参考轴的建模 | 记入建模层缺口 |

## 需要实测/待确认

1. **刚度块 `D_D1` 缺项（C 疑似，优先级最高）**：单单元、`mu≠0`、`ω≠0`、`r≠1`，用中心差分（对节点 `r_j` 做 `Exp(δ)⊗r_j`）求 `IntegrateResidual` 的 Jacobian，与 `IntegrateTangent` 的 `stiffness` 块比；再与上游 S 的 17 块拼装值比。判据：两者差 ≤1e-10·|K| 即无缺项；若 libgebt 自洽而上游 S 不一致，则属上游分块近似，降为 B。
2. **整链逐位**：固定同一组 `e/s`，dump 每 QP 的 `r/r′/C/M/D/FC/FI` 与残差 6 分量，逐 hex 比较；预计 `C/M/D`（6x6 乘积 vs Gemm）与 `FI(0:3)` 出现 1–2 ulp。
3. **`qp_r0` 归一化**：构造使 `|Σφ q0|²` 与 1 差 <1e-16 的节点姿态，比较上游（不除）与 libgebt（直除）的 `qp_r0` 差值是否 ≤1e-16。
4. **GL/GLL**：`order=1..20` 比较 loc/weights 的 hex；`order>20` 确认 libgebt 正常而上游 throw（记录为有意的能力扩展）。
5. **切线参数化自洽**：比较 `s.tangent`（`T^T`，`include/gebt/state/integrator.hpp:55-56` 的 `UpdateTangentOperator`）与上游 `calculate_tangent_operator.hpp:49-64` 在 `rv≠0` 的分量，并确认 `CalculateDisplacement`（`kn/state/calculate_displacement.hpp:36-50`）与 libgebt `r←Exp(ψ)⊗r_prev` 完全同式；否则 `T^T` 与更新不自洽会改变迭代路径（不改收敛解）。
