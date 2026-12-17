# 回归测试（tests）

本目录保存三个基于 `data/` 网格的基准算例，用于回归验证 `AddedMassSolver`。
修改求解器后重新编译并运行本测试，
将当前结果与 `tests/reference/` 中保存的基线逐项比较，用于发现非预期的数值变化。
回归脚本 `run_tests.sh` 只运行 `AddedMassSolver`；`LaplaceSolver` 的默认示例 `normal.x`
由下文的工作流测试与 `Phi_Tx` 基线对照验证。

## 三个算例

| 算例 | 网格 | 节点数 | 面元数 | 空间场参数（xmin dx xmax ymin dy ymax zmin dz zmax） |
| --- | --- | ---: | ---: | --- |
| `sphere` | `data/meshSphere.msh` | 1027 | 1030 | `2 1 4 -1 1 1 -1 1 1` |
| `torus` | `data/meshTorus.msh` | 4593 | 9186 | `4 1 6 0 1 2 0 1 2` |
| `wing` | `data/meshWing.msh` | 16040 | 31424 | `2 1 4 -1 1 1 -1 1 1` |

说明：

- `meshTorus.msh` 实际包含两个闭合环面（外环面 R=10、r=2 和内环面 R=2、r=1），
  程序把它们作为同一组表面面元一起计算。`torus` 的场网格取在两个环面之间的流体
  间隙内；不要使用会落在内环面外缘上的格点（例如 `(3,0,0)`），那里是边界积分核的
  奇异位置，会得到 `NaN`。
- 每个算例都传入一组 3×3×3 的空间场参数，用于同时覆盖边界势、附加质量和空间场
  三条计算路径。场点都远离物面。
- `data/meshWing.msh` 存在局部面元绕序不一致（2828 条边），求解器会输出警告。当前
  wing 基线由该原始网格计算得到；若先用 `MeshPreprocess` 修复网格，求解结果会改变，
  需要重新生成 wing 基线。

## 运行

先按主 README 加载 oneAPI 并编译（必须使用默认双精度）：

```bash
module load oneapi/2024.0.0
cmake -S . -B build
cmake --build build --target release
```

然后运行全部算例：

```bash
bash tests/run_tests.sh
```

也可以只运行指定算例：

```bash
bash tests/run_tests.sh sphere torus
```

脚本默认使用 `build/AddedMassSolver`（按 README 用 CMake 编译生成）；可以用环境变量
`PANEL_BIN` 指定其它路径：

```bash
PANEL_BIN=/path/to/AddedMassSolver bash tests/run_tests.sh
```

线程数通过 OpenMP/MKL 环境变量控制，例如：

```bash
OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 bash tests/run_tests.sh
```

不同线程数只会带来末位舍入差异，应在下面给出的容差范围内。

运行结果写入 `tests/work/<case>/`（已被 `.gitignore` 忽略），包含求解器输出和
`stdout.txt`。`wing` 算例需要保存一个 31424×31424 的双精度偶极影响矩阵，峰值内存约 8 GiB，
需要较长时间。

## 完整工作流测试

两个脚本分别演示两个求解器从 CMake 编译、网格预处理到运行和结果检查的完整流程：

```bash
bash tests/test_added_mass_solver.sh
bash tests/test_laplace_solver.sh
```

每个脚本在仓库根目录运行，内部就是普通的构建和运行命令：

```bash
mkdir -p build
cd build
cmake -DPRECISION=double ..
make
cd ..

rm -rf tests/work/added_mass_workflow
mkdir -p tests/work/added_mass_workflow
./build/MeshPreprocess data/meshSphere.msh 0 0 10 -o tests/work/added_mass_workflow/mesh.msh

cd tests/work/added_mass_workflow
../../../build/AddedMassSolver mesh 2 1 4 -1 1 1 -1 1 1
cd ../../..

python3 tests/compare.py sphere tests/work/added_mass_workflow tests/reference/sphere
```

`test_added_mass_solver.sh` 与上面流程相同，最后用 `compare.py` 比较附加质量、边界势、
法向量、连接关系和空间场。

`test_laplace_solver.sh` 使用 `tests/work/laplace_workflow`、`build/LaplaceSolver` 和
`compare_laplace.py`：它假设默认边界条件 `normal.x` 未被修改，将 `Phi` 与
`tests/reference/sphere` 的 `Phi_Tx` 比较（边界势和空间场均比较）。

两个脚本都不会修改 `data/` 下的原始网格，结果保存在 `tests/work/`。脚本中的命令可以直接
复制出来逐行执行，方便按自己的网格、外部点或场参数修改。`LaplaceSolver` 的工作流测试假设
默认边界条件 `normal.x` 未被修改。

## 比较内容与容差

`compare.py` 逐项比较：

- `added_mass.dat`：6×6 附加质量矩阵，共 36 个值；
- `potential.dat`：节点坐标、6 个边界速度势、3 个单位法向量；单元连接关系要求完全一致；
- `field_potential0.plt`：空间场 TDV112 二进制文件中的 9 个变量（坐标和 6 个势函数）。

对每个数值要求

```text
|current - reference| <= atol + rtol * |reference|
```

默认容差为 `rtol = 1e-8`、`atol = 1e-10`。可用环境变量临时调整：

```bash
PANEL_TEST_RTOL=1e-7 PANEL_TEST_ATOL=1e-9 bash tests/run_tests.sh
```

若网格输出尺寸（N/E）或空间场网格尺寸与基线不同，会直接报错。

## 基线说明

- 基线结果由重构前的 Fortran 实现（提交 `ea8e647`）以默认双精度计算得到，
  生成日期 2026-12-17。当前分支的 C++ 重写保持了相同算法，要求复现这些结果。
- 生成环境没有 `ifx`/MKL，因此使用了 `gfortran` + `-fdefault-real-8` 编译源码，
  `dgesv` 链接到 SciPy 自带的 OpenBLAS，而矩阵乘使用简单正确实现；核心源码未做改动。
  球算例与朴素 LU 求解的结果一致到约 1e-12 相对误差，预期与 `icpx`/MKL 的差异远小于
  上述容差。若在目标集群上使用 `icpx`/MKL 后发现某项差异超出容差，应先确认差异来源再
  决定是否更新基线，不要直接覆盖。
- 参考文件：`tests/reference/<case>/added_mass.dat`（文本）、
  `potential.dat.gz`、`field_potential0.plt.gz`（gzip 压缩，便于版本管理）。

## 有意修改结果后更新基线

只有在确认新的数值结果正确（例如修复了物理/几何错误、修改了离散格式）后，才更新基线：

```bash
bash tests/run_tests.sh --update            # 全部三个算例
bash tests/run_tests.sh --update sphere     # 只更新指定算例
```

更新后应检查 `git diff --stat tests/reference` 并审阅差异，再把新的基线一起提交。
