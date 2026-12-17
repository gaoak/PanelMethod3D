#!/usr/bin/env bash
#
# End-to-end workflow testcase for LaplaceSolver:
#   1. configure and build the project with CMake
#   2. repair the sample sphere mesh with MeshPreprocess
#   3. run LaplaceSolver with its default Neumann condition (normal.x)
#   4. compare the resulting Phi with the sphere baseline Phi_Tx
#
# Usage:
#   bash tests/test_laplace_solver.sh [--no-build]
#
# Environment:
#   BUILD_DIR   CMake build directory (default: <repo>/build)
#   BUILD_JOBS  parallel build jobs (default: nproc)
#
# The comparison assumes the default laplaceBoundaryNeumannValue() returning
# normal.x; if the boundary condition in src/laplaceBoundaryCondition.cpp has
# been changed, update the expectation or skip this testcase.
#
set -euo pipefail

usage() {
    sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'
}

run_build=1
for argument in "$@"; do
    case "$argument" in
        --no-build)
            run_build=0
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "ERROR: unknown argument: $argument" >&2
            usage >&2
            exit 2
            ;;
    esac
done

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build_dir="${BUILD_DIR:-$repo_root/build}"
jobs="${BUILD_JOBS:-$(nproc 2>/dev/null || echo 1)}"

if [ "$run_build" -eq 1 ]; then
    echo "=== Step 1: configure and build with CMake ==="
    echo "    cmake -S . -B $build_dir -DPRECISION=double"
    echo "    cmake --build $build_dir -j $jobs"
    cmake -S "$repo_root" -B "$build_dir" -DPRECISION=double
    cmake --build "$build_dir" -j "$jobs"
fi

solver="$build_dir/LaplaceSolver"
preprocessor="$build_dir/MeshPreprocess"
for executable in "$solver" "$preprocessor"; do
    if [ ! -x "$executable" ]; then
        echo "ERROR: executable not found: $executable" >&2
        echo "Build the project first or run this script without --no-build." >&2
        exit 2
    fi
done

work="$repo_root/tests/work/laplace_workflow"
rm -rf "$work"
mkdir -p "$work"

echo "=== Step 2: repair the sample mesh with MeshPreprocess ==="
echo "    MeshPreprocess data/meshSphere.msh 0 0 10 -o tests/work/laplace_workflow/mesh.msh"
"$preprocessor" "$repo_root/data/meshSphere.msh" 0 0 10 -o "$work/mesh.msh" \
    > "$work/preprocess.txt" 2>&1
cat "$work/preprocess.txt"

echo "=== Step 3: run LaplaceSolver on the repaired mesh ==="
(cd "$work" && "$solver" mesh 2 1 4 -1 1 1 -1 1 1 > stdout.txt 2>&1)
if grep -q "Inward surface orientation detected" "$work/stdout.txt" ||
    grep -q "WARNING: Mesh panels do not have consistent orientation" "$work/stdout.txt" ||
    grep -q "NOTE: Neumann boundary condition has a non-zero net flux" "$work/stdout.txt"; then
    echo "ERROR: unexpected orientation or net-flux message from LaplaceSolver" >&2
    cat "$work/stdout.txt" >&2
    exit 1
fi

echo "=== Step 4: compare Phi with the sphere Phi_Tx baseline ==="
python3 "$repo_root/tests/compare_laplace.py" "$work" "$repo_root/tests/reference/sphere" \
    --rtol 1e-8 --atol 1e-10

echo "LaplaceSolver workflow test passed."
