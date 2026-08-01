# Tecplot 曲面加厚与 Gmsh 面网格流程

本目录将无厚度 Tecplot 四边形条带重建为光滑三维曲面，使用 FreeCAD 沿局部法向膨胀为闭合实体，再通过 Gmsh 2.14.1 生成适合 APAME 势流面元法的闭合表面网格。

## 适用输入

输入文件应满足：

- Tecplot ASCII、`DATAPACKING=POINT`、`ZONETYPE=FEQUADRILATERAL`；
- 单元组成一条连通、无分叉、无闭环的一单元宽四边形链；
- 每个截面由两个端点定义，截面在展向上为直线；
- 两条边界线和截面中轴线可以是平面曲线或任意平滑三维曲线；
- 不允许孔洞、自交、非流形边或多条互不连通的曲面。

解析器同时接受 Tecplot 的 `N/E` 和 `Nodes/Elements` 节点、单元计数写法。仓库中的 `wing1.dat` 是三维曲线中轴线案例。

## 几何处理

`build_wing_freecad.py` 的处理顺序为：

1. 从单元共享边关系自动排序四边形链，不依赖节点编号的固定排列；
2. 提取并一致定向所有两节点直线截面；
3. 使用相同的弧长参数分别插值两条三维 B 样条边界；
4. 在两条同步边界之间创建直纹面，使展向截面保持直线；
5. 调用 FreeCAD/OpenCASCADE 的 `makeOffsetShape(..., fill=True)`，沿曲面局部法向膨胀并封闭边缘；
6. 输出 BREP 和 FreeCAD FCStd 实体。

默认厚度为 `0.02`。膨胀是单侧局部法向偏置，方向由输入曲面的定向决定。不执行 CAD 倒圆角。

## 表面网格

`wing.geo` 与 Gmsh 2.14.1 兼容，并采用：

- 最大/基准尺寸 `0.015`；
- 根据 B 样条曲率自动细化，完整圆周至少 12 段；
- Frontal 二维网格算法；
- Blossom 三角形重组，尽量生成四边形；
- `Surface "*"` 动态发现全部 CAD 面，不依赖固定面号或边号；
- 单一二维物理组 `wing`，编号为 1；
- MSH 2.2 ASCII 输出。

`check_surface_mesh.py` 检查：

- 只含三角形或四边形表面单元；
- 所有单元属于物理组 1；
- 面元数量不超过 30,000；
- 每条表面边恰好被两个面元共享；
- 相邻面元方向一致；
- Euler 特征数为 2，即单个闭合、无孔洞的 genus-0 表面。

## 运行

默认处理 `wing1.dat`：

```bash
./make_wing_mesh.sh
```

生成：

```text
wing1_thickened.brep
wing1_thickened.FCStd
wing1.msh
```

处理其他同类型输入：

```bash
WING_INPUT=other.dat ./make_wing_mesh.sh
```

覆盖厚度或输出路径：

```bash
WING_INPUT=other.dat \
WING_THICKNESS=0.03 \
WING_OUTPUT=other_surface.msh \
./make_wing_mesh.sh
```

脚本加载 `freeCAD` 和 `gmsh/2.14.1` 模块。由于本机没有 FUSE 设备，FreeCAD AppImage 使用 `--appimage-extract-and-run` 启动；该兼容处理已包含在脚本中。

## 文件职责

- `build_wing_freecad.py`：Tecplot 解析、截面排序、B 样条直纹面和 FreeCAD 膨胀；
- `run_freecad_console.py`：在 FreeCAD AppImage 控制台中执行建模脚本；
- `wing.geo`：Gmsh 2.14.1 曲率尺寸和四边形重组设置；
- `check_surface_mesh.py`：MSH2 表面拓扑及面元数量检查；
- `make_wing_mesh.sh`：完整自动流程；
- `wing1.dat`：三维曲线中轴线测试输入。

## 当前验证结果

对 `wing1.dat`：

- 122 个直线截面；
- 中轴线折线长度约 `0.9999809184`；
- 展向长度约 `0.3333333333`；
- FreeCAD 实体有效，6 个面、12 条边；
- 3,977 个面元，其中 3,975 个四边形、2 个三角形；
- 网格闭合、方向一致、无非流形边。
