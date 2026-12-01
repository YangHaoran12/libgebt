# 上游测试盘点与 dynamic 移植清单

> 上游 = kynema-fmb `be5bd1b`；测试镜像 `.refsrc/kynema-fmb-be5bd1b-tests/`（内容 = 上游 `tests/`），下文行号均指镜像内文件。libgebt 能力取自 `libgebt/include/gebt/model/model.hpp`（无 Mass/Spring 元素，约束仅 FixedBC/PrescribedBC/RigidJoint/RevoluteJoint/RotationControl）与 `state/integrator.hpp`（Lie 群 generalized-α index-3）。本次只读，未构建、未运行。

> **状态更新（2026-12-01）**：写作时列出的缺口（`MassElement`、`SpringElement`、3 行球铰、
> revolute 扭矩）此后已补齐，14 个 dynamic 用例已与 kynema-fmb 交叉验证通过；本文的"缺口 A/B"
> 与移植顺序是当时的盘点，当前进度见 [../upstream_parity_audit.md](../upstream_parity_audit.md) §8。

## 结论摘要
- 上游主测试集 = `unit_tests`（16 目录、约 369 个 TEST 宏，全部单点/装配级，`Step(` 零出现）+ `regression_tests`（`regression/` 14 个用例文件+`test_utilities`、`verification/` 7、`interfaces/` 8、`external/` 4）；`documentation_tests/` 是 6 个独立 CMake 教程程序，不进主构建。
- dynamic 用例共 11 个 regression 文件（33 case，含 6 个 TEST_P）+ 3 个 verification + interfaces/external/documentation 中依赖 aero/controller 的一批。
- libgebt 已移植 2 个 dynamic：`cantilever`（= `test_cantilever_beam.cpp`，3 步，1e-6）与 `dynamic_composite`（= `dynamic_composite_beam_bending.cpp`，20 时间点，20%），均内联上游数值（`tests/cantilever.cpp:41-46,116`；`tests/dynamic_composite.cpp:16-23`）。
- 缺口 A：无 `MassElement`/`SpringElement` → heavy_top×2、precession、spring_mass×3、masses.ExternalForce、netcdf 共 8 个 dynamic case 无法移植。
- 缺口 B：无 interface/aero/controller/输出层 → `interfaces/`、`external/`、`documentation_tests/` 全部不适用（`three_blade_rotor` 纯梁但零断言）。
- 最优先 3 个：`test_rotating_beam` 内联 golden 子用例（0 行库代码）→ `dynamic_IEA15MW_blade_bending`（非均匀截面/扭转/segmented 求积，上游 1001 点 CSV 可作 golden）→ `test_beam_damping`（mu 阻尼已接线但无 golden）。
- 交叉验证选 A（golden 入仓库，ctest 只读本地文件）；B（live 双跑）仅作可选开发者开关。

## 全量测试清单

### unit_tests（按目录归类，全部 static/装配级）
| 目录 | TEST 数 | 元素/对象 | libgebt 可移植性 |
|---|---|---|---|
| constraints / dof_management / solver | 41 / 27 / 12 | 约束残差+梯度、dof 表、CSR | 已由 constraint_jacobian+model_check 覆盖要点，不逐条移植 |
| elements/{beams,masses,springs} / system/{beams,masses,springs} | 30/2/4 / 54/6/10 | 单元核、装配矩阵、积分 | beams 已由 kernels 覆盖；masses/springs 不适用（无元素） |
| math / state / model | 52 / 8 / 32 | 四元数·求积·插值；积分器分步公式；节点/网格 | 公式类作移植参考（已由 kernels/smoke/cantilever 间接验证） |
| interfaces / interfaces/components / utilities/netcdf | 2 / 44 / 45 | 组件输出、netcdf 写出 | 不适用（无 interface/output 层） |
| step | 0（CMakeLists 无源文件） | — | — |

### regression_tests/regression（逐个）
| 文件 | case | 类型 | 元素 | 外部数据 | libgebt 可移植性 |
|---|---|---|---|---|---|
| test_beams.cpp | 3 | static | beams | 无 | 部分已由 kernels/model_check 覆盖 |
| test_cantilever_beam.cpp | 1 | dynamic | beams | 无 | ✅ 已移植 |
| test_controller.cpp | 4 | 控制器（无求解） | 需 `./DISCON.dll` | 仓内无 DLL | 不适用 |
| test_heavy_top.cpp | 1 | dynamic | masses + 6→3 球铰 | 无 | 需先补 Mass + 3 行球铰 |
| test_masses.cpp | 4（1 dynamic） | dynamic | masses | 无 | 需先补 Mass |
| test_precession.cpp | 1 | dynamic | masses（自由刚体） | 无 | 需先补 Mass |
| test_rotating_beam.cpp | 9 | dynamic | beams + 无质量节点 + 4 类约束 | 无 | ✅ 可直接移植（golden 内联） |
| test_rotor.cpp | 4 | dynamic | beams + joints（IEA15 数据头） | `iea15_rotor_data.hpp`（807 行，仓内）；控制器 `.dll` | 3 case 可移植但 1e-13 过紧；控制器 case 不适用 |
| test_solver.cpp | 3 | dynamic（求解器内部） | beams | 无 | 不适用（内部 CSR/迭代向量布局） |
| test_springs.cpp | 4 | static | springs | 无 | 不适用（无 spring） |
| test_spring_mass_system.cpp | 3 | dynamic | masses + springs | 无 | 需先补 Mass+Spring |
| test_netcdf_outputs_writer.cpp | 1 | dynamic | masses+springs+netcdf | 无 | 不适用（无输出层） |
| test_beam_damping.cpp | 6（TEST_P） | dynamic | beams + mu 阻尼 | 无 | 可移植（需自建参考） |
| test_beam_system_matrices.cpp | 3 | dynamic | beams + mu | 无 | 部分可（缺 ExtractSystemMatrices） |
| test_utilities.cpp | 0（辅助） | — | — | — | — |

### regression_tests/regression/verification（逐个）
| 文件 | 类型 | 元素 | 外部数据 | libgebt 可移植性 |
|---|---|---|---|---|
| dynamic_composite_beam_bending.cpp | dynamic | beams 5 节点 | 无（`dynamic_beam_5nodes_0pt005s_beamdyn.csv` 仅注释引用） | ✅ 已移植 |
| dynamic_IEA15MW_blade_bending.cpp | dynamic | beams 11 节点 | `regression_tests/interfaces/interfaces_test_files/IEA-15-240-RWT.yaml`（CMake 拷到 exe 目录） | 可移植，需驱动侧 YAML + segmented 截面/求积 |
| dynamic_heavy_top.cpp | dynamic | masses + 6→3 球铰 | `heavy_top_kynema_material_0pt000002s.csv`（4 行，仅注释引用） | 需先补 Mass + 球铰 |
| static_composite_beam_bending.cpp | static | beams 15 节点 | 无 | ✅ 已移植 |
| static_curved_composite_beam_bending.cpp | static | beams 15 节点 | 无 | ✅ 已移植 |
| static_twisted_composite_beam_bending.cpp | static | beams 15 节点 | 无 | ✅ 已移植 |
| static_isotropic_beam_rollup.cpp | static | beams 15 节点 | 无 | ✅ 已移植 |

### interfaces / external / documentation（归类）
| 组 | case | 类型 | 依赖 | libgebt 可移植性 |
|---|---|---|---|---|
| regression_tests/interfaces（blade 13、aero 2、cfd 3、turbine 1、controller 1） | 20 | dynamic 为主 | `interfaces_test_files/*.yaml`、`external/5MW_Baseline/*` | 不适用（无 interface 层） |
| regression_tests/external（4 文件） | 38 | 混合 | ROSCO/OpenFAST ADI 外部库、`DISCON.IN`、`*.dat` | 不适用（条件编译，需 ROSCO/ADI） |
| documentation_tests（6 程序） | 0 断言 | dynamic | heavy_top/spring_mass 用 masses；其余 turbine/cfd 层 + YAML/DISCON | 仅 three_blade_rotor 纯梁可跑（无断言），其余不适用 |

## dynamic 用例配方提取

`expect_kokkos_view_*` 的 epsilon 是**绝对**容差（`test_utilities.cpp:53-70`，默认 1e-6）。下表期望值均带 `路径:行号`；interfaces/ 与 documentation/ 的 dynamic 程序不列配方（依赖 aero/controller/interface 层，判据不适用）。

| # | 用例 | 模型/几何 | 截面 | BC/约束/载荷/初值 | 步进参数 | 内联期望值与容差 |
|---|---|---|---|---|---|---|
| D1 | dynamic_composite（`verification/dynamic_composite_beam_bending.cpp:14-170`） | 5 GLL 节点，直线 (0,0,0)→(10,0,0)；WholeBeam+GaussLegendre，refinement=4（:32-52） | M=diag{8.538e-2×3,1.4433e-2,0.4097e-2,1.0336e-2}；C 6×6 含耦合（:59-76） | 根 PrescribedRootMotion=true（:38）；tip Fz=150（:92-93）；零初值 | dt=0.005，200 步，ρ∞=0，max_iter=15，atol=1e-7，rtol=1e-5（:14-22） | 20 个 uz@0.05..1.0（:98-119，0.05→7.6836577300452E-01）；`max(0.20*|ref|,1e-5)`（:158-163,169） |
| D2 | dynamic_IEA15MW（`verification/dynamic_IEA15MW_blade_bending.cpp:15-196`） | 11 GLL 节点；参考轴/扭角/截面读 YAML（:47-106）；Segmented+GL，refinement=1（每段 2 点，:33-42） | 分段 6×6 M/C 由 YAML 展开并含参考轴扭转（:64-106） | 根固定（:42）；tip Fz=−200e3（:115）；零初值 | dt=0.001，1000 步，ρ∞=0.4，max_iter=15，atol=1e-5，rtol=1e-5（:15-23） | 20 个 −uz@0.05..1.0（:122-143，0.05→3.2152402220957）；`max(0.10*|ref|,1e-5)`（:184-195）；CSV 1001 行 `time,u3` 同值 |
| D3 | dynamic_heavy_top（`verification/dynamic_heavy_top.cpp:14-118`） | 1 mass 节点 x=(0,1,0) + ground(0,0,0)（:30-68） | Mass：m=15，J=diag{0.234375,0.46875,0.234375}（:26-27,56-65） | gravity(0,0,−9.81)（:42）；球铰（3 行）+PrescribedBC3DOFs(ground)（:72-73）；ω0=(0,150,−4.61538)，v0=ω×x，ω̇=(−692.307,0,0)，ẍ=(0,0,−0.654)（:30-36） | dt=2e-4，10000 步(2 s)，ρ∞=0.9，max_iter=15，atol=1e-7，rtol=1e-6（:14-20） | 2 s 时 q=[−0.150416985652933,−1.724164450779749,−0.673023460701136,0.122947275600560,−0.491079359219981,0.350430794926147,−0.787986857972906]（:97-105），abs 5e-4（:109） |
| D4 | test_heavy_top（`regression/test_heavy_top.cpp:57-83`） | 同 D3（:8-55） | 同 D3 | 同 D3，但 ω̇=(661.346169…,0,0)，ẍ=(0,−21.3017325444,−30.9608307692)（:18-21） | dt=0.002，400 步(0.8 s)，ρ∞=0.9，max_iter=10，atol=1e-5，rtol=1e-3（:57-64） | q=[−0.42217802273894345,−0.09458263530050703,−0.04455460488952848,−0.17919607435565366,0.21677896640311572,−0.9594776960853596,−0.017268392381761217]（:77-83），abs 1e-10 |
| D5 | test_precession（`regression/test_precession.cpp:11-49`） | 单 mass 节点，默认位置/姿态 | Mass：m=1，J=diag{1,1,0.5}（:14-24） | 无约束无重力；ω0=(0.5,0.5,1.0)（:11） | dt=0.01，500 步，ρ∞=1.0，max_iter=6，默认 atol=1e-5/rtol=1e-3（:27-31） | q=(0,0,0,−0.63053045128590757,0.60556039120583116,−0.30157681970585326,−0.38049886257377241)，abs 1e-12（:43-49） |
| D6 | test_spring_mass_system（`regression/test_spring_mass_system.cpp:24-94`） | 2 节点 (0,0,0)-(2,0,0)；弹簧 k=10,l0=0（:28-53） | Mass：m=1,J=diag{1,1,1}（:34-45） | FixedBC(左端)（:48） | T=2π√(m/k)≈1.9869；dt=T/1000，1000 步，ρ∞=0，max_iter=6（:57-65） | t=T/2: qx=−3.9999199193098396（:80-83）；t=T: qx=−8.1226588438437419e-05（:88-91），abs 1e-12；链式 10 mass/11 spring 全 qx=0（:163-170，abs 1e-14） |
| D7 | RotatingBeam.StepConvergence（`regression/test_rotating_beam.cpp:265-340`） | 6 GLL 节点（:71-73），梁长 10 平移到 x0=2（:271-288） | M/C 见 :31-58（0.40972e-2 版）；7-pt GL（:76-81）；section 0/1（:83-86） | PrescribedBC(root)（:291）；初速 ω=0.1 rad/s 绕 z（:286-288）；每步 root 刚体位移（:307-314） | dt=0.01，10 步，ρ∞=0.9，max_iter=5（:298-302） | 6×7 state.q（:319-339），abs 1e-6 |
| D8 | MasslessConstraints（:426-497） | D7 梁 + hub(0,0,0) | 同 D7 | RigidJoint(hub→root)+PrescribedBC(hub)（:451-453）；每步 hub 旋转 ω·dt·(i+1)（:467-474） | dt=0.01，10 步，ρ∞=0.9，max_iter=5（:456-460） | 7×7 state.q（:479-496），abs 1e-6 |
| D9 | RotationControlConstraint（:499-567） | D7 梁 + hub | 同 D7 | RotationControl(hub→root, axis x, &pitch)+FixedBC(hub)（:518-523）；pitch=t·π/2（:538-540） | dt=0.01，10 步，ρ∞=0.9，max_iter=5（:526-530） | 7×7 state.q（:546-566），abs 1e-6 |
| D10 | CompoundRotationControlConstraint（:569-629） | 同 D9 | 同 D7 | RotationControl + PrescribedBC(hub)：pitch=t·π/2、azimuth=0.5t·π/2（:604-615） | dt=0.01，100 步，ρ∞=0.9，max_iter=5（:594-598） | root axis-angle=(1.482189821649821,0.61394312430788889,0.61394312416734476)（:626-628），abs 1e-8 |
| D11 | RevoluteJointConstraint（:631-709） | D7 梁 + hub(0,0,0) + ground(0,0,−1) | 同 D7 | FixedBC(ground)+RevoluteJoint(ground→hub, axis **{0,0,0}**, &torque=0)+RigidJoint(hub→root)（:660-669）；初速 ω=0.1（:651-653） | dt=0.01，5 步，ρ∞=0.9，max_iter=5（:672-676） | 8×7 state.q（:688-708），abs 1e-6 |
| D12 | GeneratorTorque_Tilt0/Tilt90（:711-726） | D7 梁平移到 hub=2；shaft_base/azimuth/hub(0,sinθ,cosθ)（:202-205） | 同 D7 | FixedBC(shaft_base)+RevoluteJoint(shaft→azimuth, axis=(0,sinθ,cosθ), &torque=100)+RigidJoint(azimuth→hub)+RigidJoint(hub→root)（:208-221）；θ=0°/90° | dt=0.01，10 步，ρ∞=0，max_iter=5（:223-238） | 各档 3 组：azimuth q、azimuth v、joint output（:712-726），abs 1e-6 |
| D13 | CantileverBeamSineLoad（`regression/test_cantilever_beam.cpp:34-141`） | 5 GLL 节点（:53），梁长 10 | M/C :36-50；7-pt GL（:77-86） | FixedBC(root)（:89）；每步 tip Fz=100·sin(10t)（:108-133） | dt=0.005，3 步，ρ∞=0，max_iter=5（:92-98） | 3×3 节点 4 位移（:116,127,139），abs 1e-6（例 −8.15173937e-08,−1.86549248e-07,6.97278045e-04） |
| D14 | DynamicBeamTest.Damping（`regression/test_beam_damping.cpp:21-249`，6 TEST_P） | 5 GLL 节点，梁长 10（:38-58） | M :23-27；C 对角（:31-35）；mu={1e-4,4e-4,2e-4,3e-4,2e-4,4e-4}（:60）；7-pt GL（:62-69） | FixedBC(root)（:82）；初速=特征向量×1e-3（:169-175） | 256 步/周期 ×1.5 周期=384 步；dt 由 ω_eig 反算（:87-91,179-181）；ρ∞=1.0，max_iter=5 | 无内联绝对值：ζ_num vs ζ_eig 相对 4e-4、ω_num vs ω_eig 相对 1e-6（:229-230）；参考量由上游自己的 `ExtractSystemMatrices`+特征求解得到（:105-167） |
| D15 | test_solver（`regression/test_solver.cpp:17-234,236-606`） | D7 的 6 节点梁，x0=2（:41-60） | M/C :19-33 | PrescribedBC(root)（:81）；初速 (0,x·0.1,0,0,0,0.1)（:58） | dt=0.01，ρ∞=0.9；max_iter=10/1/2（:84-88,302-306,493-497） | 内部 state.v/vd/a/q_delta/q、constraints.lambda/residual_terms、solver.b/x 全向量（:117-233 等）+ `convergence_err=1669.0477021697936`（:343），abs 1e-6 |
| D16 | MassesTest.ExternalForce（`regression/test_masses.cpp:77-142`） | 单 mass 节点，原点，无重力（:79-104） | Mass：m=1,J=diag{1,1,1}（:90-99） | 无约束；state.f 施加 fx=5、torque_y=3（:119-124） | dt=0.001，1000 步，ρ∞=0.0，max_iter=5，默认 tol（:110-111,127） | v=(4.9975,0,0,0,2.9985,0)（:136-141），abs 1e-12 |

两点易错：D1 期望值对应 CSV 的 `u0` 列而非 `u2`（`dynamic_beam_5nodes_...csv` t=0.05 行 = 7.6836577300452E-01），测试按 z 位移比较（:96-97,169）；D2 用 `−uz` 对 CSV 的 `u3`（:118-121,195）。D11 的 revolute axis 上游写死 `{0,0,0}`（:665），语义需实测确认。

## 可移植性与缺口

| 缺口 | 受影响用例 | 建议与工作量 |
|---|---|---|
| `MassElement`（6×6 质量阵）+重力 | D3,D4,D5,D6,D16；netcdf | 最划算：一个 6×6 质量阵+节点力/重力项，~0.5–1 天；先解锁 D5（最便宜） |
| 3 行球铰（`RigidJoint6DOFsTo3DOFs`） | D3,D4 | libgebt 约束恒为 5/6 行、节点恒 6 dof。无需引入 3-DOF 节点：新增 `SphericalJoint`（3 行，只读 target 平移；target 用 FixedBC 固定），~0.5–1 天 |
| `SpringElement`（k,l0） | D6 + documentation spring_mass | 轴向弹簧 1 核+装配，~0.5 天（与 Mass 共用工作量） |
| `ExtractSystemMatrices` | D14,D15、test_beam_system_matrices | libgebt 无矩阵导出；D14 可改为"对 golden 轨迹做对数衰减率"，D15 不可移植（内部实现） |
| interface/aero/controller/输出层 | interfaces/、external/、documentation/ | 不移植（能力边界明确） |

## 移植清单（排序）

排序依据：覆盖价值 / 工作量 / 与现有 21 测试的重复度。

| 顺位 | 用例 | 为何值得 | 需要的新代码（只描述） | 期望断言（上游数值） | 风险 |
|---|---|---|---|---|---|
| 1 | `test_rotating_beam`：D7+D8+D9+D11+D12（+D10） | 覆盖 prescribed 旋转根、无质量节点+joint、RotationControl、revolute 扭矩/输出；libgebt 已有拓扑 smoke 但**无一有上游 golden** | 1 个 driver：6 GLL 节点梁 + 每步 `SetPrescribedDisplacement`/旋转 control 指针；4 类约束用现有 API，0 行库代码 | D7 :319-339、D8 :479-496、D9 :546-566、D10 :626-628、D11 :688-708、D12 :712-726（abs 1e-6/1e-8） | 低；仅 dynamic+无质量节点首次 golden 对比未经证实（bearing_chain 已验证 KKT 满秩） |
| 2 | `dynamic_IEA15MW_blade_bending`（D2） | 唯一真实叶片非均匀截面+参考轴扭转+segmented 求积+ρ∞=0.4；golden 有 1001 点 CSV 可整段比 | 驱动侧（非库）：yaml-cpp（libgebt 已可选找到）读 YAML；复刻 `BuildBeamSections_SegmentedGL`+`CreateGaussLegendreQuadrature`（上游 `interfaces/components/beam.cpp:120-160,335-360`、`elements/beams/beam_quadrature.hpp:86-114`），生成每段 2 点的 `{xi,w}` 与 `BeamSection{s,M,C}` | 20 个 −uz（:122-143，10% rel+1e-5 abs）或 CSV 全 1001 点 | 中：截面/求积复刻易偏；先用 t=0.05 单点对标，再放开全程 |
| 3 | `test_beam_damping`（D14） | 唯一测刚度比例阻尼 mu；libgebt 的 `mu` 已接线（`src/system/beam_kernels.cpp:172`）但无 golden | 库无需改；driver 用 kynema 侧跑出 tip 位移历史作 golden；断言改为对数衰减率 | ζ、ω 相对 4e-4/1e-6（:229-230），参考值由 golden 反算 | 中：参考值非上游内联，需 kynema 二进制生成一次（B 类依赖） |
| 4 | `test_precession`（D5） | 自由刚体转动（无约束）→ 最便宜的 Mass 验证；500 步、golden 1e-12 | 库：`MassElement`；driver：1 节点+Mass+初速 | q 四元数 4 值，abs 1e-12（:43-49） | 低（Mass 正确前提）；1e-12 或受舍入限制，必要时 1e-10 |
| 5 | `dynamic_heavy_top`（D3；D4 可后补） | 经典刚体基准，独立于 BeamDyn；验证重力+球铰+质心惯量 | 库：Mass + 3 行 SphericalJoint；driver：1 mass+ground+初始 v/vd | 7 值 q，abs 5e-4（:97-109）；D4 版 abs 1e-10 | 中高：2 s×1e4 步+球铰；5e-4 宽松，成功率高 |
| 6 | `test_spring_mass_system`（D6） | 弹簧+质量解析解（T/2、T 精确），可标定时间积分精度 | 库：Mass + Spring；driver：2 节点/链式 | qx(T/2)、qx(T)（:80-91），链式全 0（:163-170） | 低-中：弹簧核简单，但 3 case×1000 步 |
| 7 | `RotorTest.IEA15RotorHub`（`test_rotor.cpp:198-249`） | 3 叶片+hub rigid joint+重力+prescribed 轮毂旋转，覆盖多体装配 | 复用第 1 项 driver 骨架；807 行数据头需随 golden 拷入 | 上游 q 值 1e-13（:148-195）— **必须放宽到 1e-6** | 高：1e-13 是同实现对自身判据，跨实现易超差 |
| 8 | 已移植 `cantilever`/`dynamic_composite` | 保留为回归基线 | 无 | 现状 | 低（重复度已有，不再扩展） |

## 交叉验证机制方案（A/B 对比 + 推荐）

| 维度 | A：golden 文件（离线生成入仓库，ctest 只读） | B：live 双跑（ctest 调 kynema 二进制，找不到则 skip） |
|---|---|---|
| 可复现性 | 强：只依赖 libgebt+仓库内 CSV/JSON | 弱：依赖 kynema 安装树、Kokkos 运行库、ABI/编译器匹配 |
| 环境依赖 | 无 | spack prefix、`libkynema_fmb_library.a`、`libkokkoscore` 等（`/tmp/ftest/build.sh` 整条链接线） |
| CI | 直接进 ctest，快 | 通常找不到→skip，等于无覆盖；且求解跑两遍 |
| 真值新鲜度 | kynema 升级时需重生成 | 永远对当前 kynema |
| 适用 | 仓库长期回归（主路径） | 开发者本机抽查、golden 生成 |

**推荐 A（主）+ B（可选开关）**：同一 driver 源码支持 `--emit <csv>` 与 `--compare <csv>`；CMake 仅在 `-DGEBT_KYNEMA_FMB_ROOT=...` 找到库时编译。日常 ctest 只跑 A。

- **golden 格式**：`libgebt/tests/golden/kynema_<case>.csv`（数据）+ `...<case>.json`（provenance）。CSV 首行 `# case kynema_commit dt rho_inf atol rtol max_iter steps`，其后 `step,time,node,ux,uy,uz,qw,qx,qy,qz`，`%.17g`；JSON 记 `upstream_commit=be5bd1b`、`upstream_file`、`upstream_lines`（断言来源）、`driver_sha256`、`build_cmd`（`/tmp/ftest/build.sh` 等价）、`kokkos_backend`（Serial/HostSpace）、生成日期、`tol:{rel,abs}`。
- **容差（混合判据）**：逐分量 `|a−g| ≤ max(abs_tol, rel_tol·|g|)`；整体场另做 `max_ij|Δ| ≤ max(abs_floor, rel·max|g|)`，避免近零分量噪声主导。建议：轨迹类（D1/D2）沿用上游对 BeamDyn 的 `rel=0.20/0.10, abs=1e-5`；状态类（D5,D7–D13）首版 `rel=1e-6, abs=1e-9`，达标后收紧到 `rel=1e-9, abs=1e-12`（cantilever 已证明 1e-12 可达）；D3/D4 用上游 abs 5e-4/1e-10。禁止放宽超过上游自身判据。
- **provenance**：每份 golden 必记 kynema commit（be5bd1b）、driver 源码 sha256、编译命令、Kokkos 后端与版本、安装前缀、上游断言 `文件:行号`；golden 与 driver 同 PR 提交，`tests/golden/README.md` 写再生成步骤。
- **driver 放哪**：`libgebt/tests/kynema_drivers/`（不进 ctest，仅在找到 kynema 时编译）。已移植的 cantilever/dynamic_composite 的 golden 已内联，可不动。

## 现有 21 测试与上游映射

| libgebt 测试 | 上游对应 | 判据来源 | 结论 |
|---|---|---|---|
| cantilever / dynamic_composite / composite_bending / curved_bending / twisted_bending / rollup | `test_cantilever_beam.cpp`、`verification/dynamic_composite_beam_bending.cpp`、`verification/static_*.cpp` | 上游内联值逐字转录 | ✅ 严格对应，保留为基线 |
| bearing_chain / hub_multi_blade / two_beam_joint / revolute_joint / constraint_output / prescribed_pitch_static / pitch_package_equivalence / uniform_aero_load | 拓扑/语义来自 `test_rotating_beam.cpp`、`unit_tests/constraints/test_calculate_revolute_joint_output.cpp`、aero-interface 契约 | **无上游数值**（自定判据） | ⚠ 拓扑移植、非 conformance；保留但标注"非上游判据" |
| constraint_jacobian | 上游 unit_tests/constraints 的残差/梯度概念 | libgebt FD 自检 | ⚠ 内部验证，保留 |
| smoke / kernels / model_check / joint_rank_rule / static_load_bisection / revolute_rank_warning | 无（libgebt 自造） | libgebt 内部不变量 | 建议**保留**：冒烟、核性质、模型校验、revolute 奇异性规则、load stepping、rank 警告都是移植质量护栏，是"以 kynema 测试为准"的补集；但文档须与上游用例分开，**不得**作 cross-validation 证据 |
