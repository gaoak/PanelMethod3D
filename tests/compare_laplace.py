#!/usr/bin/env python3
"""Compare a LaplaceSolver run against the AddedMassSolver Phi_Tx reference.

The default boundary condition in src/laplaceBoundaryCondition.cpp returns
normal.x, i.e. the Neumann condition d(phi)/dn = n_x, which corresponds to
unit translation along +x.  A LaplaceSolver run with that condition should
reproduce the Phi_Tx solution in an AddedMassSolver reference directory.

Usage:
    compare_laplace.py <current-dir> <reference-dir> [--rtol RTOL] [--atol ATOL]
"""

import argparse
import re
import sys

from compare import (
    DEFAULT_ATOL,
    DEFAULT_RTOL,
    compare_group,
    find_output,
    flat_arrays,
    parse_field_tecplot,
    read_text,
)


def parse_potential(path, potential_count):
    """Parse a Tecplot FE boundary file with potential_count cell potentials."""
    lines = read_text(path).splitlines()
    zone_index = None
    for index, line in enumerate(lines):
        if line.strip().upper().startswith("ZONE"):
            zone_index = index
            break
    if zone_index is None:
        raise ValueError("potential.dat does not contain a ZONE line")
    zone_line = lines[zone_index]
    node_match = re.search(r"\bN\s*=\s*(\d+)", zone_line)
    elem_match = re.search(r"\bE\s*=\s*(\d+)", zone_line)
    if not node_match or not elem_match:
        raise ValueError("cannot read N/E from ZONE line: %r" % zone_line)
    node_count = int(node_match.group(1))
    elem_count = int(elem_match.group(1))

    values = []
    for line in lines[zone_index + 1:]:
        for token in line.split():
            try:
                values.append(float(token))
            except ValueError:
                raise ValueError("non-numeric token in potential data: %r" % token)
    expected = 3 * node_count + (potential_count + 7) * elem_count
    if len(values) != expected:
        raise ValueError(
            "potential.dat has %d numeric values, expected %d"
            % (len(values), expected)
        )

    position = 0

    def take(count):
        nonlocal position
        chunk = values[position:position + count]
        position += count
        return chunk

    nodal = [take(node_count) for _ in range(3)]
    phi = [take(elem_count) for _ in range(potential_count)]
    normals = [take(elem_count) for _ in range(3)]
    connectivity = [int(round(value)) for value in take(4 * elem_count)]
    return {
        "node_count": node_count,
        "element_count": elem_count,
        "nodal": nodal,
        "phi": phi,
        "normals": normals,
        "connectivity": connectivity,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("current_dir")
    parser.add_argument("reference_dir")
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--atol", type=float, default=DEFAULT_ATOL)
    args = parser.parse_args()

    try:
        reference_potential = parse_potential(
            find_output(args.reference_dir, "potential.dat"), 6
        )
        current_potential = parse_potential(
            find_output(args.current_dir, "potential.dat"), 1
        )
        if (
            reference_potential["node_count"] != current_potential["node_count"]
            or reference_potential["element_count"] != current_potential["element_count"]
        ):
            raise ValueError(
                "mesh output size differs: reference N=%d E=%d, current N=%d E=%d"
                % (
                    reference_potential["node_count"],
                    reference_potential["element_count"],
                    current_potential["node_count"],
                    current_potential["element_count"],
                )
            )
        reference_field = parse_field_tecplot(
            find_output(args.reference_dir, "field_potential0.plt")
        )
        current_field = parse_field_tecplot(
            find_output(args.current_dir, "field_potential0.plt")
        )
        if reference_field["dimensions"] != current_field["dimensions"]:
            raise ValueError(
                "field grid dimensions differ: reference %s, current %s"
                % (reference_field["dimensions"], current_field["dimensions"])
            )
        groups = [
            compare_group(
                "boundary_phi",
                reference_potential["phi"][0],
                current_potential["phi"][0],
                args.rtol,
                args.atol,
            ),
            compare_group(
                "boundary_normal",
                flat_arrays(reference_potential["normals"]),
                flat_arrays(current_potential["normals"]),
                args.rtol,
                args.atol,
            ),
            compare_group(
                "boundary_coordinates",
                flat_arrays(reference_potential["nodal"]),
                flat_arrays(current_potential["nodal"]),
                args.rtol,
                args.atol,
            ),
            compare_group(
                "field_phi",
                reference_field["variables"][3],
                current_field["variables"][3],
                args.rtol,
                args.atol,
            ),
            compare_group(
                "field_coordinates",
                flat_arrays(reference_field["variables"][0:3]),
                flat_arrays(current_field["variables"][0:3]),
                args.rtol,
                args.atol,
            ),
        ]
        connectivity_ok = (
            reference_potential["connectivity"] == current_potential["connectivity"]
        )
    except Exception as error:
        print("ERROR: %s" % error, file=sys.stderr)
        return 1

    print(
        "Case laplace default (normal.x vs Phi_Tx, rtol=%.3g, atol=%.3g)"
        % (args.rtol, args.atol)
    )
    print(
        "  mesh: %d nodes, %d panels; field grid %d x %d x %d"
        % (
            current_potential["node_count"],
            current_potential["element_count"],
            current_field["dimensions"][0],
            current_field["dimensions"][1],
            current_field["dimensions"][2],
        )
    )
    all_ok = True
    for group in groups:
        if group.length_mismatch:
            print(
                "  [FAIL] %-21s length mismatch: reference %d, current %d"
                % (group.name, group.ref_length, group.cur_length)
            )
            all_ok = False
            continue
        status = "PASS" if group.passed else "FAIL"
        if not group.passed:
            all_ok = False
        print(
            "  [%s] %-21s max_abs=%.3e  max_ref=%.3e  max_scaled=%.3e"
            % (status, group.name, group.max_abs, group.max_abs_ref, group.max_scaled)
        )
    if connectivity_ok:
        print("  [PASS] connectivity         identical")
    else:
        print("  [FAIL] connectivity         differs")
        all_ok = False
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
