#!/bin/bash
#
# LaplaceSolver 完整流程测试：
#   1. CMake 编译
#   2. 用 MeshPreprocess 修复网格
#   3. 运行 LaplaceSolver（默认 Neumann 条件 normal.x）
#   4. 将 Phi 与 sphere 的 Phi_Tx 基线比较
#
# 在仓库根目录运行：
#   bash tests/test_laplace_solver.sh
#
# 编译前请先加载 oneAPI，例如：
#   module load oneapi/2024.0.0
#
# 注意：本测试假设 src/laplaceBoundaryCondition.cpp 中的
# laplaceBoundaryNeumannValue() 保持默认的 normal.x；如果修改了边界条件，
# 这个测试的结果需要相应调整。
#
set -e

# 1. 编译（生成 build/LaplaceSolver 和 build/MeshPreprocess）
mkdir -p build
cd build
# 也可以把下一行换成 ccmake .. 交互配置
cmake -DPRECISION=double ..
make
cd ..

# 2. 用外部点 (0, 0, 10) 修复球体网格，修复结果放到测试目录
rm -rf tests/work/laplace_workflow
mkdir -p tests/work/laplace_workflow
./build/MeshPreprocess data/meshSphere.msh 0 0 10 -o tests/work/laplace_workflow/mesh.msh

# 3. 在修复后的网格上运行 LaplaceSolver
#    mesh 指向 tests/work/laplace_workflow/mesh.msh
#    场网格参数为：x 2 1 4，y -1 1 1，z -1 1 1
cd tests/work/laplace_workflow
../../../build/LaplaceSolver mesh 2 1 4 -1 1 1 -1 1 1
cd ../../..

# 4. 将 LaplaceSolver 的 Phi 与 AddedMassSolver 的 Phi_Tx 基线比较
python3 tests/compare_laplace.py tests/work/laplace_workflow tests/reference/sphere \
    --rtol 1e-8 --atol 1e-10

echo "LaplaceSolver workflow test passed."
