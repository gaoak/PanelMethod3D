# PanelMethod3D 使用说明

PanelMethod3D 是一个采用三维面元法求解刚体势流问题的 C++ 程序。当前版本专注于以下功能：

- 计算刚体六个单位自由度对应的边界速度势；
- 计算六自由度附加质量矩阵；
- 在一个或多个笛卡尔结构点阵上计算六个速度势；
- 输出 Tecplot 可读取的边界有限元数据和空间场二进制数据；
- 支持单精度、双精度以及 OpenMP 并行。

六个自由度的顺序始终为：

```text
Tx  Ty  Tz  Rx  Ry  Rz
```

其中 `T` 表示沿相应坐标轴的单位平移，`R` 表示绕相应坐标轴的单位转动。

## 1. 计算模型

程序采用常源强、常偶极强度面元法求解不可压、无黏、无旋势流。输入为闭合刚体表面网格，支持三节点三角形和四节点四边形面元。

程序没有单独输入流体密度，附加质量矩阵按单位密度计算。用于其他密度时，应将输出矩阵整体乘以实际流体密度。

主要计算量包括：

- 全局源影响矩阵和偶极影响矩阵的构造；
- 六个右端项的构造和线性方程求解；
- 边界速度势的积分，得到附加质量矩阵；
- 可选的空间场速度势计算。

影响矩阵是稠密矩阵，面元数量为 `N` 时，矩阵存储量和构造计算量约为 `O(N²)`。空间点数为 `M` 时，空间场计算量约为 `O(MN)`。

## 2. 环境要求

程序使用以下编译环境：

- Intel oneAPI 2024.0.0 或更新版本；
- Intel C++ 编译器 `icpx`（C++17）；
- Intel MKL；
- OpenMP。

`build.sh` 不会自动执行 `module load`。编译前需要在当前终端自行加载 oneAPI，例如：

```bash
module load oneapi/2024.0.0
```

`build.sh` 默认使用 `icpx`。如有需要，可以通过环境变量 `CXX`、`OPT_FLAGS`、`OPENMP_FLAGS`
和 `MKL_FLAGS` 覆盖编译器与编译选项（默认 `-O3` 优化）。

## 3. 编译

### 3.1 默认双精度

```bash
bash build.sh
```

生成可执行文件：

```text
PanelMethod3D      势流求解器
MeshPreprocess     网格绕向修复前处理程序
```

### 3.2 单精度

```bash
PRECISION=single bash build.sh
```

### 3.3 显式指定双精度

```bash
PRECISION=double bash build.sh
```

### 3.4 清理编译文件

```bash
bash build.sh clean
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
若相邻面元绕序不一致，则输出 `WARNING: Mesh panels do not have consistent orientation
across shared edges (...)` 并继续计算，但结果可能不准确。仓库中的 `data/meshWing.msh`
目前就会触发这一警告（2828 条边），因此在把它用于生产计算前应先修复网格绕序。

### 4.1 网格绕向修复：MeshPreprocess

`MeshPreprocess` 是独立的前处理程序，用于统一闭合表面网格的面元绕序，并确保每个闭合
连通分量的外法向朝外。调用时必须指定一个位于所有物体外部的点：

```bash
./MeshPreprocess <网格文件> <x> <y> <z> [-o <输出网格文件>]
```

- `<网格文件>` 可以带 `.msh` 后缀；如果不带且文件不存在，程序会尝试补上 `.msh`；
- `<x> <y> <z>` 为物体外部的一点，程序会检验它确实位于每个闭合分量外部，否则报错；
- 不指定 `-o` 时原地修改输入文件（先写临时文件再原子替换）；指定 `-o` 时写入新文件；
- 程序会检查网格水密性，沿共享边传播一致绕序以修复局部反向的三角形/四边形，并用给定
  外部点通过射线和环绕数测试确定每个连通分量的朝外方向；
- 只重写需要翻转的面元连接关系，其余节点、体单元和物理组标签保持不变。

例如修复 wing 网格：

```bash
./MeshPreprocess data/meshWing.msh 0 0 10 -o data/meshWing_fixed.msh
```

修复绕序会改变网格的实际朝向，从而改变求解结果；修复后应重新生成相应的回归基线。

## 5. 运行方法

命令格式为：

```text
PanelMethod3D <网格文件名，不带.msh> [场块0的9个参数] [场块1的9个参数] ...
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

### 5.1 不计算空间场：0个场块

```bash
./PanelMethod3D data/meshSphere
```

此时计算边界势函数和附加质量，但不生成空间场文件。

### 5.2 计算一个空间场块

```bash
./PanelMethod3D data/meshSphere \
    -5 0.5 5 \
    -5 0.5 5 \
    -5 0.5 5
```

输出：

```text
field_potential0.plt
```

### 5.3 计算多个空间场块

```bash
./PanelMethod3D data/meshSphere \
    -5 0.5 5  -5 0.5 5  -5 0.5 5 \
    -2 0.1 2  -2 0.1 2  -2 0.1 2
```

输出：

```text
field_potential0.plt
field_potential1.plt
```

可以继续增加任意多组参数，文件编号依次为 `2`、`3`、`4` 等。网格文件名之后的浮点数数量必须是9的整数倍。

每个场块依次计算、写出并释放场数据，因此多个场块不会同时占用全部空间场内存。

## 6. OpenMP 并行

可以通过环境变量控制线程数量：

```bash
OMP_NUM_THREADS=8 \
MKL_NUM_THREADS=8 \
OMP_PLACES=cores \
OMP_PROC_BIND=close \
./PanelMethod3D data/meshSphere \
    -5 0.5 5  -5 0.5 5  -5 0.5 5
```

仓库中的 `run.sh` 给出了相同形式的运行示例：

```bash
bash run.sh
```

当前并行计算包括：

- 全局影响矩阵构造的 OpenMP 并行；
- 空间场中每个点对应的面元累加 OpenMP 并行；
- MKL 线性代数运算的多线程并行。

线程归约会使不同线程数的结果在最后若干位出现正常的浮点舍入差异。

## 7. 输出文件

### 7.1 `potential.dat`

边界速度势的 Tecplot ASCII 有限元文件，包含：

```text
X Y Z
Phi_Tx Phi_Ty Phi_Tz
Phi_Rx Phi_Ry Phi_Rz
Normal_X Normal_Y Normal_Z
```

坐标位于节点，六个速度势和单位外法向量位于面元中心。Tecplot Zone 类型为 `FEQUADRILATERAL`；三角形通过重复第三个节点表示。

### 7.2 `added_mass.dat`

六自由度附加质量矩阵的文本文件。行和列的顺序均为：

```text
Tx Ty Tz Rx Ry Rz
```

### 7.3 `field_potential<N>.plt`

每个空间场块对应一个 Tecplot TDV112 二进制有序结构网格文件，例如：

```text
field_potential0.plt
field_potential1.plt
```

变量为：

```text
X Y Z Phi_Tx Phi_Ty Phi_Tz Phi_Rx Phi_Ry Phi_Rz
```

数据采用 BLOCK 方式存储，X方向索引变化最快。二进制数据精度自动跟随编译精度。

空间点不应恰好位于面元内部、边或顶点上，因为边界积分核在这些位置具有奇异性。边界上的势函数应使用 `potential.dat` 中的结果。

旧版本生成的无编号文件 `field_potential.plt` 不再更新。如果目录中仍存在该文件，它是以前运行留下的结果。

### 7.4 日志文件

程序在网格文件名后添加 `.log` 作为日志名称。例如：

```text
data/meshSphere.log
```

日志记录主要计算阶段和任务完成状态。

注意：程序会覆盖本次运行涉及的输出文件，但不会自动删除编号大于当前场块数量的旧 `field_potential<N>.plt` 文件。查看结果时应注意区分本次输出和历史文件。

## 8. 源代码结构

```text
src/main.cpp                 主程序、参数解析和计算流程
src/mesh.hpp, src/mesh.cpp   网格读取、方向修正和面元几何构建
src/panel.hpp                面元基类及三角形/四边形面元接口
src/panelGeometry.cpp        面元几何、面积、法向量和局部坐标系
src/panelInfluence.cpp       源和偶极影响系数
src/panelSolver.hpp/.cpp     影响矩阵组装、六自由度右端项、线性求解和附加质量
src/field.hpp/.cpp           空间场速度势计算
src/tecplot.hpp              边界势和空间场输出接口
src/tecplotAscii.cpp         potential.dat 输出
src/tecplotBinary.cpp        field_potential<N>.plt 的 TDV112 二进制输出
src/mkl.hpp, src/mkl.cpp     单/双精度 MKL/LAPACK 接口封装
src/logger.hpp/.cpp          消息和日志输出
src/types.hpp                实数精度、向量和公共常量
src/meshPreprocess.hpp/.cpp  网格文件读写和绕向修复主体
src/meshPreprocessOrientation.cpp 绕序一致化、外部点校验和朝外判断
src/meshPreprocessMain.cpp   MeshPreprocess 入口
build.sh                     icpx/MKL 编译脚本（PanelMethod3D 和 MeshPreprocess）
run.sh                       OpenMP 运行示例
```

## 9. 常见问题

### 程序提示找不到 `icpx`

确认已经在当前终端加载 oneAPI：

```bash
module load oneapi/2024.0.0
```

### 空间场文件没有生成

只有提供至少一组完整的9个场参数时才会生成 `field_potential<N>.plt`。只提供网格名称表示0个场块。

### 程序提示场参数无效

检查以下条件：

- 参数总数是否为9的整数倍；
- `dx`、`dy`、`dz` 是否大于0；
- `xmax >= xmin`、`ymax >= ymin`、`zmax >= zmin`；
- 最大值是否与步长定义的点列对齐。

### 表面附近的空间势与边界势差异较大

首先确认程序已经识别并修正面元方向。不要用恰好落在面元上的结构网格点验证边界极限；边界势应直接读取 `potential.dat`。对于球体等具有解析解的模型，可以选择稍微离开表面的场点进行检查。

## 10. 回归测试

`tests/` 目录保存了基于 `data/` 中三个网格（`meshSphere`、`meshTorus`、`meshWing`）
的基准算例和本次计算结果。修改代码并重新编译后，可运行：

```bash
bash tests/run_tests.sh
```

脚本会重新运行三个算例，并将附加质量矩阵、边界速度势/法向量、空间场速度势与
`tests/reference/` 中的基线逐项比较。默认容差为相对误差 `1e-8`、绝对误差 `1e-10`。
也可以只运行指定算例，例如 `bash tests/run_tests.sh sphere torus`。测试流程、
场网格参数、容差及基线更新方法详见 `tests/README.md`。

## 11. 代码规范

### 11.1 命名规则

C++ 代码统一采用驼峰命名：

- 类型名使用大驼峰（PascalCase）：`Panel`、`QuadPanel`、`PanelSolver`、`FieldBlock`；
- 函数、变量、成员和常量使用小驼峰（camelCase）：`buildGeometry`、`panelCount`、
  `localX`、`errorTolerance`；
- 成员变量和常量不使用结尾下划线或 `k` 前缀；成员名需要带完整语义并避免与访问函数
  同名，例如 `panelArea`、`panelNormal`、`nodeIds`、`sideLength`；
- 源文件名使用小驼峰：`panelGeometry.cpp`、`panelSolver.hpp`、`tecplotBinary.cpp`；
- 宏保持全大写（C/C++ 惯例），例如 `PANEL_SINGLE_PRECISION`；
- 已有的命令行参数、输出文件名等固定接口保持原样，例如 `potential.dat`、
  `added_mass.dat`、`field_potential0.plt`。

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
