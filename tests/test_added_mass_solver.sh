#!/bin/bash
#
# AddedMassSolver 完整流程测试：
#   1. CMake 编译
#   2. 用 MeshPreprocess 修复网格
#   3. 运行 AddedMassSolver
#   4. 与 sphere 回归基线比较
#
# 在仓库根目录运行：
#   bash tests/test_added_mass_solver.sh
#
# 编译前请先加载 oneAPI，例如：
#   module load oneapi/2024.0.0
#
set -e

# 1. 编译（生成 build/AddedMassSolver 和 build/MeshPreprocess）
mkdir -p build
cd build
# 也可以把下一行换成 ccmake .. 交互配置
cmake -DPRECISION=double ..
make
cd ..

# 2. 用外部点 (0, 0, 10) 修复球体网格，修复结果放到测试目录
rm -rf tests/work/added_mass_workflow
mkdir -p tests/work/added_mass_workflow
./build/MeshPreprocess data/meshSphere.msh 0 0 10 -o tests/work/added_mass_workflow/mesh.msh

# 3. 在修复后的网格上运行 AddedMassSolver
#    mesh 指向 tests/work/added_mass_workflow/mesh.msh
#    场网格参数为：x 2 1 4，y -1 1 1，z -1 1 1
cd tests/work/added_mass_workflow
../../../build/AddedMassSolver mesh 2 1 4 -1 1 1 -1 1 1
cd ../../..

# 4. 与 sphere 回归基线比较
python3 tests/compare.py sphere tests/work/added_mass_workflow tests/reference/sphere \
    --rtol 1e-8 --atol 1e-10

echo "AddedMassSolver workflow test passed."
