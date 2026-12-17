# AddedMassSolver / LaplaceSolver 使用说明

本仓库提供两个采用三维面元法的 C++17 求解器，另有一个网格前处理程序：

- `AddedMassSolver`：计算刚体六个单位自由度对应的边界速度势、六自由度附加质量矩阵，
  以及一个或多个笛卡尔点阵上的速度势；
- `LaplaceSolver`：求解外域 Laplace 方程，固体边界上的 Neumann 边界条件（`∂φ/∂n`）由
  用户修改代码中的函数给定；
- `MeshPreprocess`：拆分显著翘曲的四边形，修复闭合网格的局部绕序和朝外法向。

两个求解器共享同一套源/偶极影响系数、线性求解和 Tecplot 输出代码，均支持单精度、双精度
以及 OpenMP 并行。

AddedMassSolver 六个自由度的顺序始终为：

```text
Tx  Ty  Tz  Rx  Ry  Rz
```

其中 `T` 表示沿相应坐标轴的单位平移，`R` 表示绕经过全局原点的相应坐标轴的单位转动。
程序在面积形心配置边界方程，自影响的跳跃项由矩阵对角元给出。四边形按投影面积计算形心，
转动法向速度按围绕顶点均值划分的子三角形积分，再除以投影面积。

## 1. 计算模型

两个程序均采用常源强、常偶极强度面元法求解不可压、无黏、无旋势流。输入为闭合刚体表面
网格，支持三节点三角形和四节点四边形面元。

- `AddedMassSolver` 求解六个单位刚体运动（`Tx Ty Tz Rx Ry Rz`）对应的边界势，并根据
  边界势积分得到六自由度附加质量矩阵。程序没有单独输入流体密度，附加质量矩阵按单位密度
  计算；用于其他密度时，将输出矩阵整体乘以实际流体密度。
- `LaplaceSolver` 求解一个标量势函数的边值问题。固体表面的 Neumann 边界条件
  `∂φ/∂n = g` 由 `src/laplaceBoundaryCondition.cpp` 中的
  `laplaceBoundaryNeumannValue(point, normal)` 函数给出，其中 `point` 是面元等效点
  （面元中心）坐标，`normal` 是面元单位外法向量。程序将 `g` 转换为源强并求解一个右端项，
  得到边界势和可选的空间场势。三维外域 Neumann 问题不要求 `∮ ∂φ/∂n dS = 0`：总通量
  非零时，远场会出现按 `1/r` 衰减的单极子项（`φ ~ -Q/(4πr)`，其中
  `Q = ∮ ∂φ/∂n dS`），势函数仍然趋于零；总通量为零时远场衰减更快。程序在总通量非零时
  输出 `NOTE` 提示。

主要计算量包括：

- 全局源影响矩阵和偶极影响矩阵的构造；
- 右端项的构造和线性方程求解（AddedMassSolver 为六个，LaplaceSolver 为一个）；
- AddedMassSolver 的附加质量矩阵积分；
- 可选的空间场速度势计算。

影响矩阵是稠密矩阵，面元数量为 `N` 时，矩阵存储量和构造计算量约为 `O(N²)`。空间点数为
`M` 时，空间场计算量约为 `O(MN)`。

## 2. 环境要求

程序使用以下编译环境（编译方式参考 `../ptspostprocessing/`）：

- Intel oneAPI 2024.0.0 或更新版本；
- Intel C++ 编译器 `icpx`（C++17）；
- Intel MKL；
- OpenMP；
- CMake 3.20 或更新版本和 `make`。

参考 `../ptspostprocessing/` 的做法，用 CMake 生成 Makefile 后编译。CMake 在未显式指定
编译器且环境变量 `CXX` 未设置时，会优先寻找并使用 `icpx`。编译前需要在当前终端自行加载
oneAPI，例如：

```bash
module load oneapi/2024.0.0
```

如果 CMake 没有选中 `icpx`，可显式指定：

```bash
CXX=icpx cmake -S . -B build
```

或：

```bash
cmake -S . -B build -DCMAKE_CXX_COMPILER=icpx
```

## 3. 编译

### 3.1 默认双精度

推荐按参考项目的方式生成 Makefile 并编译：

```bash
mkdir -p build
cd build
cmake ..
make release
```

也可以在仓库根目录执行：

```bash
cmake -S . -B build
cmake --build build --target release
```

生成的可执行文件位于 `build/`：

```text
build/AddedMassSolver   六自由度势函数与附加质量求解器
build/LaplaceSolver     Laplace 方程求解器（Neumann 边界条件由代码给定）
build/MeshPreprocess    网格绕向修复前处理程序
```

`make release` 和 `make debug` 是 CMake 自定义目标，会切换 `CMAKE_BUILD_TYPE` 并重新
编译全部目标；直接执行 `make` 时默认也使用 Release 配置。

### 3.2 单精度

```bash
CXX=icpx cmake -S . -B build -DPRECISION=single
cmake --build build -j
```

也可以进入 `build/` 后执行 `cmake -DPRECISION=single ..` 再 `make release`。
`MeshPreprocess` 始终使用双精度几何计算。

### 3.3 显式指定双精度

```bash
CXX=icpx cmake -S . -B build -DPRECISION=double
cmake --build build -j
```

### 3.4 清理编译文件

```bash
rm -rf build
```

程序启动时会打印当前浮点精度，例如：

```text
Floating-point precision: 64-bit (15 decimal digits)
```

## 4. 网格要求

输入文件采用 Gmsh MSH 2.2 ASCII 格式，运行时传入不带 `.msh` 后缀的文件名。

例如，网格文件为：

```text
data/meshSphere.msh
```

命令中应写为：

```text
data/meshSphere
```

当前网格读取器的要求如下：

- 节点编号必须从 `1` 开始连续排列；
- 支持 Gmsh 类型2的三角形和类型3的四边形；
- 文件可以包含体单元，但求解器只提取表面三角形和四边形；
- 刚体表面必须闭合，并具有一致的面元绕序。

程序在内存中按连通分量通过有向体积检查表面方向。如果检测到面元法向朝内，会输出：

```text
Inward surface orientation detected; reversing panels in memory...
```

随后程序会在内存中反转该分量内面元的连接关系，使法向朝外。原始 `.msh` 文件不会被修改。如果有向体积接近零、无法判断方向，程序会报错并停止。

程序还会检查表面拓扑：每条边必须恰好被两个面元共享（水密性），否则报错并停止；
若相邻面元绕序不一致，两个求解器都会报错并停止。请先用 `MeshPreprocess` 修复局部绕序。
仓库中的 `data/meshWing.msh` 已经过该前处理器修复。

### 4.1 四边形拆分与网格绕向修复：MeshPreprocess

`MeshPreprocess` 是独立的前处理程序，用于统一闭合表面网格的面元绕序，并确保每个闭合
连通分量的外法向朝外。调用时必须指定一个位于所有物体外部的点：

```bash
./build/MeshPreprocess <网格文件> <x> <y> <z> [--warp-tol <相对阈值>] [-o <输出网格文件>]
```

- `<网格文件>` 可以带 `.msh` 后缀；如果不带且文件不存在，程序会尝试补上 `.msh`；
- `<x> <y> <z>` 为物体外部的一点，程序会检验它确实位于每个闭合分量外部，否则报错；
- 不指定 `-o` 时原地修改输入文件（先写临时文件再原子替换）；指定 `-o` 时写入新文件；
- 程序会检查网格水密性，沿共享边传播一致绕序以修复局部反向的三角形/四边形，并用给定
  外部点通过射线和环绕数测试确定每个连通分量的朝外方向；
- 拆分和绕序修复只改表面单元，节点和体单元保持不变。两个三角形继承原标签，第一个沿用原编号，
  第二个从文件中所有单元的最大编号之后顺序分配。程序不插值或复制单元场数据。

程序先检查四边形翘曲度，再对最终网格检查水密性和绕序。参考平面通过四个顶点的平均位置，
法向取两条对角线的叉积方向。翘曲度是顶点到该平面的最大距离除以任意两顶点间的最大距离。
超过 `--warp-tol`（默认 `0.01`，即 1%）时，程序比较两条对角线，在投影方向一致且无退化的方案中
选择最小内角较大的方案。无有效方案时报错，不写入文件。两个求解器直接使用输入网格，不执行拆分。

例如用 0.5% 的阈值处理网格并写到新文件：

```bash
./build/MeshPreprocess input.msh 0 0 10 --warp-tol 0.005 -o output.msh
```

例如修复 wing 网格：

```bash
./build/MeshPreprocess data/meshWing.msh 0 0 10 -o data/meshWing_fixed.msh
```

修复绕序会改变网格的实际朝向，从而改变求解结果；修复后应重新生成相应的回归基线。

## 5. 运行方法

两个求解器的命令行格式相同：

```text
AddedMassSolver <网格文件名，不带.msh> [场块0的9个参数] [场块1的9个参数] ...
LaplaceSolver   <网格文件名，不带.msh> [场块0的9个参数] [场块1的9个参数] ...
```

每个空间场块由9个浮点数定义：

```text
xmin dx xmax  ymin dy ymax  zmin dz zmax
```

对应点阵：

```text
[xmin, dx, xmax] × [ymin, dy, ymax] × [zmin, dz, zmax]
```

三个步长必须为正数，并且每个最大值应落在相应的等间距点列上。每个方向的点数为：

```text
n = nint((max-min)/d) + 1
```

网格文件名之后的浮点数数量必须是9的整数倍。每个场块依次计算、写出并释放场数据，因此多个
场块不会同时占用全部空间场内存。

### 5.1 AddedMassSolver

`AddedMassSolver` 不提供场块时只计算边界势和附加质量：

```bash
./build/AddedMassSolver data/meshSphere
```

输出 `potential.dat` 和 `added_mass.dat`，不生成空间场文件。

计算一个空间场块：

```bash
./build/AddedMassSolver data/meshSphere \
    -5 0.5 5 \
    -5 0.5 5 \
    -5 0.5 5
```

输出附加的 `field_potential0.plt`。计算多个空间场块：

```bash
./build/AddedMassSolver data/meshSphere \
    -5 0.5 5  -5 0.5 5  -5 0.5 5 \
    -2 0.1 2  -2 0.1 2  -2 0.1 2
```

输出 `field_potential0.plt`、`field_potential1.plt`，可继续增加任意多组参数，文件编号
依次为 `2`、`3`、`4` 等。

### 5.2 LaplaceSolver

`LaplaceSolver` 求解带用户给定 Neumann 边界条件的外域 Laplace 问题。边界条件函数位于
`src/laplaceBoundaryCondition.cpp`：

```cpp
Real laplaceBoundaryNeumannValue(const Vec3& point, const Vec3& normal) {
    // 修改这里的返回值，给出 d(phi)/dn
    static_cast<void>(point);
    return normal.x;
}
```

- `point`：面元等效点（面元中心）的全局坐标；
- `normal`：面元单位外法向量，指向流体；
- 返回值：固体边界上的 `∂φ/∂n`。

默认示例 `normal.x` 对应沿 +x 方向的单位平移，因此可以和 `AddedMassSolver` 的 `Phi_Tx`
结果对照。修改函数后需要重新编译：

```bash
cmake --build build -j
```

运行方式与 `AddedMassSolver` 相同，例如：

```bash
./build/LaplaceSolver data/meshSphere
./build/LaplaceSolver data/meshSphere \
    -5 0.5 5  -5 0.5 5  -5 0.5 5
```

`LaplaceSolver` 输出 `potential.dat`（势函数变量为单个 `Phi`）和可选的
`field_potential<N>.plt`，不输出 `added_mass.dat`。三维外域 Neumann 问题并不要求
`∮ ∂φ/∂n dS = 0`：总通量非零时远场会出现 `1/r` 单极子项，仍然衰减到零；总通量为零时
远场衰减更快。程序在总通量非零时会输出
`NOTE: Neumann boundary condition has a non-zero net flux...` 提示。

### 5.3 完整流程：编译、预处理、求解

仓库提供两个可运行的完整工作流测试脚本：

```bash
bash tests/test_added_mass_solver.sh
bash tests/test_laplace_solver.sh
```

每个脚本都会依次演示：

1. 用 `mkdir build`、`cd build`、`cmake -DPRECISION=double ..`、`make` 编译工程；
2. 用 `MeshPreprocess` 指定外部点、修复 `data/meshSphere.msh` 到测试目录；
3. 进入测试目录运行 `AddedMassSolver` 或 `LaplaceSolver`；
4. 用 `tests/compare.py` 或 `tests/compare_laplace.py` 与 `tests/reference/sphere` 基线比较结果。

脚本在仓库根目录运行，里面就是普通的 `cd`、`cmake`、`make` 和求解器命令，可以直接复制出来
逐行执行或按自己的需要修改。详细说明见 `tests/README.md`。

## 6. OpenMP 并行

两个求解器都可以通过环境变量控制线程数量：

```bash
OMP_NUM_THREADS=8 \
MKL_NUM_THREADS=8 \
OMP_PLACES=cores \
OMP_PROC_BIND=close \
./build/AddedMassSolver data/meshSphere \
    -5 0.5 5  -5 0.5 5  -5 0.5 5
```

当前并行计算包括：

- 全局影响矩阵构造的 OpenMP 并行；
- 空间场中每个点对应的面元累加 OpenMP 并行；
- MKL 线性代数运算的多线程并行。

线程归约会使不同线程数的结果在最后若干位出现正常的浮点舍入差异。

## 7. 输出文件

### 7.1 `potential.dat`

边界速度势的 Tecplot ASCII 有限元文件。

- `AddedMassSolver` 包含变量：

  ```text
  X Y Z
  Phi_Tx Phi_Ty Phi_Tz
  Phi_Rx Phi_Ry Phi_Rz
  Normal_X Normal_Y Normal_Z
  ```

- `LaplaceSolver` 包含变量：

  ```text
  X Y Z
  Phi
  Normal_X Normal_Y Normal_Z
  ```

坐标位于节点，速度势和单位外法向量位于面元中心。Tecplot Zone 类型为
`FEQUADRILATERAL`；三角形通过重复第三个节点表示。

### 7.2 `added_mass.dat`

六自由度附加质量矩阵的文本文件，仅由 `AddedMassSolver` 输出。程序独立积分全部 36 个元素，
记录平均前的最大互易性偏差 `max |Mij-Mji|`，再输出 `(M + Mᵀ)/2`。日志给出对称化后的最小
特征值，显著负值会触发警告。行和列的顺序均为：

```text
Tx Ty Tz Rx Ry Rz
```

### 7.3 `field_potential<N>.plt`

每个空间场块对应一个 Tecplot TDV112 二进制有序结构网格文件，例如：

```text
field_potential0.plt
field_potential1.plt
```

- `AddedMassSolver` 变量为：

  ```text
  X Y Z Phi_Tx Phi_Ty Phi_Tz Phi_Rx Phi_Ry Phi_Rz
  ```

- `LaplaceSolver` 变量为：

  ```text
  X Y Z Phi
  ```

数据采用 BLOCK 方式存储，X方向索引变化最快。二进制数据精度自动跟随编译精度。

空间点不应恰好位于面元内部、边或顶点上，因为边界积分核在这些位置具有奇异性。边界上的势
函数应使用 `potential.dat` 中的结果。

旧版本生成的无编号文件 `field_potential.plt` 不再更新。如果目录中仍存在该文件，它是
以前运行留下的结果。

### 7.4 日志文件

程序在网格文件名后添加 `.log` 作为日志名称。例如：

```text
data/meshSphere.log
```

日志记录主要计算阶段和任务完成状态。

注意：程序会覆盖本次运行涉及的输出文件，但不会自动删除编号大于当前场块数量的旧
`field_potential<N>.plt` 文件。查看结果时应注意区分本次输出和历史文件。

## 8. 源代码结构

```text
CMakeLists.txt                CMake 构建配置（参考 ../ptspostprocessing/）
src/addedMassMain.cpp        AddedMassSolver 入口和附加质量输出
src/addedMassSolver.hpp/.cpp 六自由度边界条件、势函数求解和附加质量
src/laplaceMain.cpp          LaplaceSolver 入口
src/laplaceSolver.hpp/.cpp   Laplace 边界条件和单右端项求解
src/laplaceBoundaryCondition.hpp/.cpp  用户可修改的 Neumann 边界条件函数
src/panelSystem.hpp/.cpp     通用稠密源/偶极线性系统组装和求解
src/solverDriver.hpp/.cpp    公共参数解析、网格读取流程和空间场循环
src/mesh.hpp, src/mesh.cpp   网格读取、方向修正和面元几何构建
src/panel.hpp                面元基类及三角形/四边形面元接口
src/panelGeometry.cpp        面元几何、面积、法向量和局部坐标系
src/panelInfluence.cpp       源和偶极影响系数
src/field.hpp/.cpp           空间场速度势计算（支持 1 个或 6 个势变量）
src/tecplot.hpp              边界势和空间场输出接口
src/tecplotAscii.cpp         potential.dat 输出
src/tecplotBinary.cpp        field_potential<N>.plt 的 TDV112 二进制输出
src/mkl.hpp, src/mkl.cpp     单/双精度 MKL/LAPACK 接口封装
src/logger.hpp/.cpp          消息和日志输出
src/types.hpp                实数精度、向量和公共常量
src/meshPreprocess.hpp/.cpp  网格文件读写和绕向修复主体
src/meshPreprocessOrientation.cpp 绕序一致化、外部点校验和朝外判断
src/meshPreprocessMain.cpp   MeshPreprocess 入口
tests/run_tests.sh           AddedMassSolver 数值回归测试
tests/test_added_mass_solver.sh  AddedMassSolver 完整工作流测试
tests/test_laplace_solver.sh     LaplaceSolver 完整工作流测试
tests/compare.py             AddedMassSolver 结果比较
tests/compare_laplace.py     LaplaceSolver 默认边界条件比较
```

## 9. 常见问题

### 程序提示找不到 `icpx`

确认已经在当前终端加载 oneAPI：

```bash
module load oneapi/2024.0.0
```

CMake 默认会尝试寻找 `icpx`；如果它选中了其他编译器，请使用
`CXX=icpx cmake -S . -B build` 或 `-DCMAKE_CXX_COMPILER=icpx` 重新配置。

### 空间场文件没有生成

只有提供至少一组完整的9个场参数时才会生成 `field_potential<N>.plt`。只提供网格名称表示
0个场块。

### 程序提示场参数无效

检查以下条件：

- 参数总数是否为9的整数倍；
- `dx`、`dy`、`dz` 是否大于0；
- `xmax >= xmin`、`ymax >= ymin`、`zmax >= zmin`；
- 最大值是否与步长定义的点列对齐。

### 表面附近的空间势与边界势差异较大

首先确认程序已经识别并修正面元方向。不要用恰好落在面元上的结构网格点验证边界极限；
边界势应直接读取 `potential.dat`。对于球体等具有解析解的模型，可以选择稍微离开表面的
场点进行检查。

### LaplaceSolver 输出非零净通量提示

`NOTE: Neumann boundary condition has a non-zero net flux` 不是错误。三维外部 Laplace 解
在总通量非零时仍存在且仍趋于零，只是远场由 `1/r` 单极子项主导；总通量为零时远场衰减更快。
例如默认示例 `normal.x` 的总通量为零，而常数 `1` 会产生单极子项。对于不可压缩、无源的
外部势流，如果要求远场没有单极子（衰减更快），应使边界条件满足 `∮ ∂φ/∂n dS = 0`。

## 10. 回归测试

`tests/` 目录保存了基于 `data/` 中三个网格（`meshSphere`、`meshTorus`、`meshWing`）
的基准算例和本次计算结果，用于回归验证 `AddedMassSolver`。修改代码并重新编译后，可运行：

```bash
bash tests/run_tests.sh
```

脚本默认使用 `build/AddedMassSolver`，会重新运行三个算例，并将附加质量矩阵、边界速度势/
法向量、空间场速度势与 `tests/reference/` 中的基线逐项比较。默认容差为相对误差 `1e-8`、
绝对误差 `1e-10`。也可以只运行指定算例，例如
`bash tests/run_tests.sh sphere torus`。完整流程测试见 `tests/test_added_mass_solver.sh` 和
`tests/test_laplace_solver.sh`，它们分别演示两个求解器从 CMake 编译、`MeshPreprocess` 预处理
到运行和结果检查的过程。测试流程、场网格参数、容差及基线更新方法详见
`tests/README.md`。

## 11. 代码规范

### 11.1 命名规则

C++ 代码统一采用驼峰命名：

- 类型名使用大驼峰（PascalCase）：`Panel`、`QuadPanel`、`PanelSystem`、`AddedMassSolver`、
  `LaplaceSolver`、`FieldBlock`；
- 函数、变量、成员和常量使用小驼峰（camelCase）：`buildGeometry`、`panelCount`、
  `localX`、`errorTolerance`；
- 成员变量和常量不使用结尾下划线或 `k` 前缀；成员名需要带完整语义并避免与访问函数
  同名，例如 `panelArea`、`panelNormal`、`nodeIds`、`sideLength`；
- 源文件名使用小驼峰：`panelGeometry.cpp`、`addedMassSolver.cpp`、`tecplotBinary.cpp`；
- 宏保持全大写（C/C++ 惯例），例如 `PANEL_SINGLE_PRECISION`；
- 已有的命令行参数、输出文件名等固定接口保持原样，例如 `potential.dat`、
  `added_mass.dat`、`field_potential0.plt`；`LaplaceSolver` 的输出文件名也保持一致。

### 11.2 格式化

使用 `clang-format-18`，格式规则由仓库根目录的 `.clang-format` 统一约定：基于 LLVM
风格，4 空格缩进，行宽上限 100，指针/引用左对齐，大括号 `Attach` 风格，include 保留
分组并在组内排序。

格式化全部 C++ 源文件：

```bash
clang-format-18 -i src/*.cpp src/*.hpp
```

只检查格式是否一致（不改动文件）：

```bash
clang-format-18 --dry-run --Werror src/*.cpp src/*.hpp
```

提交代码前应确保上述检查没有报错。
