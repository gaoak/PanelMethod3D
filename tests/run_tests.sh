#!/usr/bin/env bash
#
# Regression tests for AddedMassSolver.
#
# Usage:
#   bash tests/run_tests.sh [--update] [case ...]
#
# Cases: sphere, torus, wing (default: all three).
# The solver must be built separately (see README). Set PANEL_BIN to use an
# executable outside the repository build directory, for example
#   PANEL_BIN=/path/to/AddedMassSolver bash tests/run_tests.sh sphere
#
# --update runs the cases and overwrites tests/reference/<case> with the new
# results instead of comparing.  Only use it after verifying an intentional
# change to the numerical results.
#
set -u -o pipefail

usage() {
    sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'
}

update_reference=0
cases=()
for argument in "$@"; do
    case "$argument" in
        --update) update_reference=1 ;;
        -h|--help) usage; exit 0 ;;
        sphere|torus|wing) cases+=("$argument") ;;
        *)
            echo "ERROR: unknown argument: $argument" >&2
            usage >&2
            exit 2
            ;;
    esac
done
if [ "${#cases[@]}" -eq 0 ]; then
    cases=(sphere torus wing)
fi

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
solver="${PANEL_BIN:-$repo_root/build/AddedMassSolver}"
if [ ! -x "$solver" ]; then
    echo "ERROR: solver executable not found: $solver" >&2
    echo "Build it first (see README; cmake -S . -B build && cmake --build build)" >&2
    echo "or set PANEL_BIN to the AddedMassSolver executable." >&2
    exit 2
fi
solver="$(cd "$(dirname "$solver")" && pwd)/$(basename "$solver")"

rtol="${PANEL_TEST_RTOL:-1e-8}"
atol="${PANEL_TEST_ATOL:-1e-10}"

failures=0
for case_name in "${cases[@]}"; do
    case "$case_name" in
        sphere)
            mesh="meshSphere"
            field_args=(2 1 4 -1 1 1 -1 1 1)
            ;;
        torus)
            # meshTorus.msh contains two closed tori (R=10,r=2 and R=2,r=1).
            # This grid sits in the fluid gap between them.
            mesh="meshTorus"
            field_args=(4 1 6 0 1 2 0 1 2)
            ;;
        wing)
            mesh="meshWing"
            field_args=(2 1 4 -1 1 1 -1 1 1)
            echo "NOTE: the wing case has 31424 panels; the dense doublet influence matrix needs roughly 8 GiB of memory." >&2
            ;;
    esac

    work="$repo_root/tests/work/$case_name"
    rm -rf "$work"
    mkdir -p "$work"
    ln -sf "$repo_root/data/$mesh.msh" "$work/mesh.msh"

    echo "=== running $case_name ($mesh) ==="
    ( cd "$work" && "$solver" mesh "${field_args[@]}" > stdout.txt 2>&1 )
    status=$?
    if [ "$status" -ne 0 ]; then
        echo "ERROR: solver exited with status $status" >&2
        cat "$work/stdout.txt" >&2
        failures=$((failures + 1))
        continue
    fi
    if ! grep -q "Floating-point precision: 64-bit" "$work/stdout.txt"; then
        echo "ERROR: reference results are double precision; build with PRECISION=double" >&2
        sed -n '1p' "$work/stdout.txt" >&2
        failures=$((failures + 1))
        continue
    fi

    if [ "$update_reference" -eq 1 ]; then
        reference="$repo_root/tests/reference/$case_name"
        mkdir -p "$reference"
        cp "$work/added_mass.dat" "$reference/added_mass.dat"
        gzip -9 -n -c "$work/potential.dat" > "$reference/potential.dat.gz"
        gzip -9 -n -c "$work/field_potential0.plt" > "$reference/field_potential0.plt.gz"
        echo "reference updated: $reference"
        continue
    fi

    python3 "$repo_root/tests/compare.py" \
        "$case_name" "$work" "$repo_root/tests/reference/$case_name" \
        --rtol "$rtol" --atol "$atol"
    status=$?
    if [ "$status" -ne 0 ]; then
        failures=$((failures + 1))
    fi
done

if [ "$update_reference" -eq 1 ]; then
    if [ "$failures" -ne 0 ]; then
        echo "reference update FAILED" >&2
        exit 1
    fi
    echo "Reference update finished."
    exit 0
fi
if [ "$failures" -eq 0 ]; then
    echo "ALL TESTS PASSED"
    exit 0
fi
echo "$failures case(s) FAILED"
exit 1
