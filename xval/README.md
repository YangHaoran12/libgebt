# xval —— 与 kynema-fmb 本体的交叉验证

## 为什么需要它

`tests/` 里的 static/dynamic 测试复现的是 kynema-fmb **自己**的断言（多数是 BeamDyn 参考值 + 20% 容差）。
这类测试能证明"落点大致正确"，但证不了一件事：**libgebt 与 kynema-fmb 在同一工况下是否给出同一个解**。
一个自洽地偏了几成的实现，照样能通过 20% 容差的 BeamDyn 比对。

这里存放的是**kynema-fmb 本体跑出来的轨迹**（golden），以及把 libgebt 在同一工况下逐步结果与之比对
的测试。判据不是"像不像 BeamDyn"，而是"和 kynema-fmb 差多少"。

参考侧**只走 kynema-fmb 的公共库 API**（`interfaces/blade/blade_interface.hpp`、
`interfaces/components/beam_builder.hpp`），不使用它的内部头。这样参考值就是用户实际拿到的 API
算出来的，而不是我们挑选内部函数拼出来的。

## 目录

```
xval/
├── golden.hpp                    # golden 文件读取 + 混合判据比较（libgebt 侧测试共用）
├── golden/<case>.tsv             # 检入仓库的 kynema-fmb 轨迹（元数据头 + 每步一行）
├── kynema/
│   ├── gen_<case>.cpp            # kynema-fmb 侧生成器（只调公共库 API）
│   ├── build.sh                  # 用已安装的 kynema-fmb 编译生成器
│   └── regenerate.sh             # 编译 + 运行 + 合并元数据头 → golden/<case>.tsv
└── bin/                          # 生成器的构建产物（可随时删除）
```

用例的**工况定义写两遍**（`kynema/gen_<case>.cpp` 一遍、`tests/xval_<case>.cpp` 一遍），
因为两套 API 不同，无法共用一份定义。两份文件都在注释里标注上游测试的出处
（`路径:行号`），改动任一份都必须重新生成 golden 并更新下面的实测表。

## 现有用例

| case | 上游用例出处 | 步数 × 列 | 实测 max&#124;Δ&#124; | 判据 (atol, rtol) | 余量 |
|---|---|---|---|---|---|
| `dynamic_composite` | `verification/dynamic_composite_beam_bending.cpp:13-93` | 200 × 7 | 5.33e-10 | 1e-8, 1e-6 | 19× |
| `rotating_beam_step_convergence` | `test_rotating_beam.cpp:265-340` | 10 × 42 | 4.67e-16 | 1e-12, 1e-9 | 2000× |
| `rotating_beam_rotation_control` | `test_rotating_beam.cpp:499-567` | 10 × 49 | 1.38e-12 | 1e-10, 1e-8 | 70× |
| `rotating_beam_massless` | `test_rotating_beam.cpp:426-497` | 10 × 49 | 1.28e-15 | 1e-10, 1e-8 | 78000× |
| `rotating_beam_revolute_joint` | `test_rotating_beam.cpp:631-709` | 5 × 56 | 5.97e-16 | 1e-12, 1e-9 | 1700× |
| `rotating_beam_compound_rotation` | `test_rotating_beam.cpp:569-629` | 100 × 49 | 6.54e-9 | 1e-7, 1e-5 | 15× |
| `rotating_beam_generator_torque` | `test_rotating_beam.cpp:711-716` | 10 × 72 | 4.65e-14 | 1e-10, 1e-8 | 2000× |
| `precession` | `test_precession.cpp:8-48` | 500 × 7 | 1.11e-16 | 1e-12, 1e-9 | ~9000× |
| `mass_external_force` | `test_masses.cpp:77-142` | 1000 × 6 | 5.55e-17 | 1e-12, 1e-9 | ~18000× |
| `heavy_top` | `verification/dynamic_heavy_top.cpp:9-121` | 1000 采样 × 7 | 2.52e-13 | 1e-9, 5e-7 | ~4000× |
| `spring_mass` | `test_spring_mass_system.cpp:24-94` | 100 采样 × 14 | 1.89e-15 | 1e-12, 1e-9 | ~500000× |
| `heavy_top_regression` | `test_heavy_top.cpp:8-83` | 40 采样 × 7 | 1.58e-14 | 1e-10, 1e-6 | ~6000× |
| `beam_damping` | `test_beam_damping.cpp:21-249` | 384 × 1 | 2.86e-16 | 1e-10, 1e-6 | ~350000× |
| `iea15mw` | `verification/dynamic_IEA15MW_blade_bending.cpp:12-196` | 100 采样 × 77 | 1.29e-9（相对求解容差） | 1e-9, 1e-6 | 3.9× |

`rotating_beam_*` 六个纯梁用例共用同一套梁（6 节点、7 点 GL、uniform composite section，见
`tests/rotating_beam_fixture.hpp`），差别只在约束与激励：prescribed 旋转根、固定 hub 上的
`RotationControl`、无质量 hub + rigid joint、零轴 revolute joint（kynema 的 axis=0 → 归一化 X0 回退）、
以及 RotationControl 与 prescribed azimuth 的复合。参考侧由
`xval/kynema/gen_rotating_beam_*.cpp` 用上游测试自身的内部 `Model` 路径生成（该测试本身不使用
公共 interface 层），工况参数逐行照抄上游。

十四个用例的差异量级不同，这不是"哪个实现更好"，而是**判据里放进了多少非刚性自由度**：

- `rotating_beam_step_convergence` 是刚体旋转 + prescribed BC，Newton 每步几乎一次到位，
  所以差在 1e-16 量级；
- `rotating_beam_generator_torque` 带 nodal 力矩与零质量节点链，仍到 1e-14；
- `heavy_top` 是 2 s / 10000 步的长时积分（球铰 + 重力），累积到 2.5e-13；`spring_mass`
  是单自由度振子，到 1.9e-15；`beam_damping` 的初始速度由 `ExtractSystemMatrices` 导出的
  M/K 解广义特征值得到（kynema 同法），其 `# vector initial_velocity:` 也可独立校验——两条
  轨迹到 2.9e-16，说明阻尼项 `mu` 与矩阵导出一致；
- `rotating_beam_compound_rotation` 有 RotationControl（pitch）与 prescribed azimuth 的复合，
  100 步里每步收敛容差是 1e-5/1e-3（上游默认值），两侧的 Newton 路径不同（libgebt 的约束残差
  用 principal log，上游用 `sinθ·axis`；上游的约束块相对其自身残差是准 Newton，libgebt 是精确
  Jacobian），因此每步停在略不同的点，100 步累积到 ~1e-8。**判据按这个实测值定，不按"应该很小"定**；
- `dynamic_composite` 是纯梁，差异来自两个直接求解器的主元/舍入，1 s 轨迹累积到 5e-10。

这条也说明为什么不能拿"迭代数"或"残差历史"做跨实现判据：它们会比状态量先失配。

`iea15mw` 的几何来自 kynema 自己的 `BeamBuilder`（windIO 参考轴拟合 + 扭转 + 非均匀截面 +
每段 2 点 GL 求积），由 `xval/kynema/gen_iea15mw.cpp` 逐值导出到 `xval/data/iea15mw_beam.tsv`，
libgebt 侧直接读取同一份几何——这样验证的是求解器而不是 windIO 管线。它的初始 Newton 容差
被双方统一收紧到 `atol=1e-10, rtol=1e-8, max_iter=20`（上游测试为对 BeamDyn 的 1e-5/1e-5，
用于机器级对比时会成为误差下限）。

> **构建配置**：本仓库的 `ctest` 应在 `-DCMAKE_BUILD_TYPE=Release` 下运行。此前的 build tree
> 未设 build type（默认 `-O0`），整套测试要 5 分钟以上；Release 下 **2.3 秒**。这不是算法问题，
> 是编译选项问题（实测单次迭代的单元/矩阵装配从 ~80 ms 降到 ~1 ms）。

`precession` 与 `mass_external_force` 是**点质量/刚体单元**（`MassElement`）的用例：单节点
6×6 质量阵、无梁单元。它们的差在 1e-16~1e-17，说明旋转后的质量阵 `Muu`、陀螺阵 `Guu`、
惯性刚度 `Kuu` 与外部节点载荷路径都与 kynema 一致；若这三项有误，进动锥会明显走样。

列含义见各 golden 的 `# columns:` 行；`qw qx qy qz` 是四元数，比较前按点积符号归一
（`q` 与 `-q` 是同一个旋转，不能判为错误）。

## 判据

与求解器自身的收敛范数同形：

```
|libgebt - kynema| <= atol + rtol * |kynema|
```

`atol`/`rtol` 写在每个 golden 的 `# tol:` 头部，由**实测最坏值 × 余量**定，不是拍的：

- `rtol` 只在大位移上起作用，`atol` 是近零穿越处的底。`dynamic_composite` 的 1 s 轨迹里，
  最大偏差 5.3e-10 出现在中间步，故 `atol=1e-8` 留了约 19 倍余量；
  若把它压到 1e-9，余量只剩 ~1.9 倍，换编译器/Kokkos 后端就可能假报警。
- 步数越长、时间越久，两个实现的舍入分歧会累积放大。新用例必须**实测后再定容差**，
  并把结果补进上表。

## 如何生成 / 重新生成

前置：STATUS.md 里那套已编译安装的 kynema-fmb（含 `patches/README.md` 的 KokkosBatched
rank 补丁；`build.sh` 依赖其中的 Kokkos 5.0.2 / Eigen 5.0.1 / netcdf-c 4.9.3 / yaml-cpp 0.8.0 /
suite-sparse 7.8.3）。

```sh
cd libgebt
./xval/kynema/regenerate.sh dynamic_composite        # 默认 rtol=1e-6 atol=1e-8
./xval/kynema/regenerate.sh <case> <rtol> <atol>     # 新用例：实测后再定容差
```

可覆盖的环境变量：

| 变量 | 默认 | 作用 |
|---|---|---|
| `KYNEMA_FMB_PREFIX` | `/home/yhr/spack/opt/spack/linux-skylake/kynema-fmb-main-local` | kynema-fmb 安装前缀 |
| `GEBT_SPACK_TPL_ROOT` | `/home/yhr/spack/opt/spack/linux-skylake` | TPL 根目录（**不要**用 `SPACK_ROOT`，那是 spack 自身的安装根） |
| `CXX` | `g++` | 编译器 |

> 注意：libgebt 的 `build.sh` 必须**按版本锁定** TPL（`kokkos-5.0.2-*` 等）。
> 本机还装着 Kokkos 4.6/4.7 的旧树，未锁版本的 `kokkos-*` 通配会匹配到它们，
> 而那些树没有 `libkokkosalgorithms.so`，链接会失败。

## golden 文件格式

```
# case: dynamic_composite                 <- 用例名
# upstream: kynema-fmb be5bd1b            <- 上游 commit（vendor/kynema-fmb-be5bd1b.tar.gz）
# generator: xval/kynema/gen_<case>.cpp sha256=...   <- 生成器源码指纹
# compile: ...                             <- 编译方式
# kynema install: ...                      <- 参考库是哪份安装
# date: ...                                <- 生成时间
# tol: rtol=1e-6 atol=1e-8                 <- 判据（必需）
# backend: Serial                          <- 生成时的 Kokkos 后端
# columns: ux uy uz qw qx qy qz            <- 数据列名（必需）
step ux uy ...
1 2.09e-2 ...
```

- 数值用 `%.17g` 写出（可无损往返）；`step` 必须是 1,2,3,… 连续。
- 加载器（`golden.hpp`）拒绝缺列、列数不符、步号跳号的 golden——参考少跑一步，
  不能被"比对了前缀"掩盖过去。

## 为什么不在 ctest 里现场跑 kynema-fmb

ctest 只依赖 libgebt 自身与该 golden 文件，任何机器上都能跑、结果可复现。
现场双跑（live）会把整套 Kokkos + spack 安装变成测试依赖：换机器即失败，
而后端不同（Serial/OpenMP/CUDA）带来的舍入差异又会污染"是否通过"的信号。
需要现场复核时，直接重跑 `regenerate.sh` 再 `ctest -R xval_`，等价且更可控。
