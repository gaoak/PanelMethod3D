#!/bin/bash
set -e

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
build_dir="${BUILD_DIR:-$repo_root/build}"

case "${1:-build}" in
    clean)
        rm -rf "$build_dir"
        rm -f "$repo_root"/potential.dat "$repo_root"/added_mass.dat "$repo_root"/*.log
        ;;
    build|"")
        precision="${PRECISION:-double}"
        case "$precision" in
            single|double)
                ;;
            *)
                echo "ERROR: PRECISION must be 'single' or 'double'." >&2
                exit 1
                ;;
        esac
        cmake -S "$repo_root" -B "$build_dir" -DPRECISION="$precision" ${CMAKE_ARGS:-}
        cmake --build "$build_dir" -j "${BUILD_JOBS:-$(nproc 2>/dev/null || echo 1)}"
        ;;
    *)
        echo "Usage: bash build.sh [build|clean]" >&2
        exit 2
        ;;
esac
