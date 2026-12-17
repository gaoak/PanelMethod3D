#!/usr/bin/env python3
"""Compare one solver run against a stored reference result.

Usage:
    compare.py <case-name> <current-output-dir> <reference-dir>
               [--rtol RTOL] [--atol ATOL]

Compared quantities:
  * added_mass.dat         6 x 6 matrix
  * potential.dat          nodal coordinates, six boundary potentials,
                           normals and connectivity (FE block format)
  * field_potential0.plt   TDV112 binary field (nine variables)

A value passes when
    |current - reference| <= atol + rtol * |reference|
for every compared value.  The reference files may be stored gzip-compressed
(name + ".gz"); plain files are accepted as well.
"""

import argparse
import gzip
import math
import os
import re
import struct
import sys

DEFAULT_RTOL = 1.0e-8
DEFAULT_ATOL = 1.0e-10


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def find_output(directory, name):
    for candidate in (name, name + ".gz"):
        path = os.path.join(directory, candidate)
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(
        "missing file %s in %s" % (name, directory)
    )


def read_text(path):
    with open_maybe_gz(path) as stream:
        return stream.read().decode("ascii", errors="replace")


def parse_added_mass(path):
    rows = []
    for line in read_text(path).splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        try:
            row = [float(value) for value in fields]
        except ValueError:
            continue
        if len(row) != 6:
            raise ValueError("unexpected added-mass row: %r" % line)
        rows.append(row)
    if len(rows) != 6:
        raise ValueError("expected 6 added-mass rows, found %d" % len(rows))
    return [value for row in rows for value in row]


def parse_potential(path):
    """Parse the ASCII FE block file written by write_potential."""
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
    expected = 3 * node_count + 9 * elem_count + 4 * elem_count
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
    phi = [take(elem_count) for _ in range(6)]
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


def parse_field_tecplot(path):
    """Parse the TDV112 ordered-zone binary file written by the solver."""
    with open_maybe_gz(path) as stream:
        data = stream.read()
    position = 0

    def read_format(fmt):
        nonlocal position
        size = struct.calcsize(fmt)
        if position + size > len(data):
            raise ValueError("unexpected end of Tecplot file")
        values = struct.unpack_from(fmt, data, position)
        position += size
        return values

    def read_i32():
        return read_format("<i")[0]

    def read_f32():
        return read_format("<f")[0]

    def read_f64():
        return read_format("<d")[0]

    def read_string():
        codes = []
        while True:
            code = read_i32()
            if code == 0:
                break
            codes.append(code)
        return "".join(chr(code) for code in codes)

    if len(data) < 8 or data[:8] != b"#!TDV112":
        raise ValueError("not a TDV112 Tecplot binary file")
    position = 8
    version = read_i32()
    byte_order = read_i32()
    if version != 1 or byte_order != 0:
        raise ValueError(
            "unsupported Tecplot header (version=%d, byte_order=%d)"
            % (version, byte_order)
        )
    read_string()  # data set title
    variable_count = read_i32()
    variable_names = [read_string() for _ in range(variable_count)]
    zone_marker = read_f32()
    if abs(zone_marker - 299.0) > 1.0e-6:
        raise ValueError("zone marker missing")
    zone_title = read_string()
    read_i32()
    read_i32()
    read_f64()
    read_i32()
    read_i32()
    read_i32()
    read_i32()
    read_i32()
    dimensions = read_format("<3i")
    read_i32()
    read_f32()
    read_f32()
    # The writer stores the data type of each of the nine variables.
    data_type_values = read_format("<" + "i" * variable_count)
    data_type = data_type_values[0]
    read_i32()
    read_i32()
    read_i32()
    range_values = read_format("<" + "d" * (2 * variable_count))
    point_count = dimensions[0] * dimensions[1] * dimensions[2]
    value_count = variable_count * point_count
    if data_type == 1:
        raw = read_format("<" + "f" * value_count)
    elif data_type == 2:
        raw = read_format("<" + "d" * value_count)
    else:
        raise ValueError("unsupported Tecplot data type %d" % data_type)
    if position != len(data):
        raise ValueError(
            "Tecplot file has %d trailing bytes" % (len(data) - position)
        )
    variables = [
        list(raw[index * point_count:(index + 1) * point_count])
        for index in range(variable_count)
    ]
    return {
        "dimensions": list(dimensions),
        "point_count": point_count,
        "variable_names": variable_names,
        "data_type": data_type,
        "ranges": list(range_values),
        "variables": variables,
    }


class GroupResult:
    def __init__(self, name):
        self.name = name
        self.count = 0
        self.max_abs = 0.0
        self.max_abs_ref = 0.0
        self.max_scaled = 0.0
        self.worst_index = None
        self.finite = True
        self.length_mismatch = False
        self.ref_length = 0
        self.cur_length = 0

    @property
    def passed(self):
        return (
            self.finite
            and not self.length_mismatch
            and self.max_scaled <= 1.0
        )


def compare_group(name, reference, current, rtol, atol, index_names=None):
    result = GroupResult(name)
    result.ref_length = len(reference)
    result.cur_length = len(current)
    if len(reference) != len(current):
        result.length_mismatch = True
        return result
    result.count = len(reference)
    for index, (ref_value, cur_value) in enumerate(zip(reference, current)):
        if not math.isfinite(ref_value) or not math.isfinite(cur_value):
            result.finite = False
            result.max_scaled = math.inf
            continue
        diff = abs(cur_value - ref_value)
        abs_ref = abs(ref_value)
        if abs_ref > result.max_abs_ref:
            result.max_abs_ref = abs_ref
        if diff > result.max_abs:
            result.max_abs = diff
        scale = atol + rtol * abs_ref
        scaled = diff / scale if scale > 0.0 else (0.0 if diff == 0.0 else math.inf)
        if scaled > result.max_scaled:
            result.max_scaled = scaled
            if index_names is not None:
                result.worst_index = index_names[index]
    return result


def flat_arrays(arrays):
    return [value for array in arrays for value in array]


def check_case(case, current_dir, reference_dir, rtol, atol):
    groups = []

    reference_added_mass = parse_added_mass(
        find_output(reference_dir, "added_mass.dat")
    )
    current_added_mass = parse_added_mass(
        find_output(current_dir, "added_mass.dat")
    )
    groups.append(
        compare_group(
            "added_mass",
            reference_added_mass,
            current_added_mass,
            rtol,
            atol,
        )
    )

    reference_potential = parse_potential(
        find_output(reference_dir, "potential.dat")
    )
    current_potential = parse_potential(
        find_output(current_dir, "potential.dat")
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
    groups.append(
        compare_group(
            "boundary_phi",
            flat_arrays(reference_potential["phi"]),
            flat_arrays(current_potential["phi"]),
            rtol,
            atol,
        )
    )
    groups.append(
        compare_group(
            "boundary_normal",
            flat_arrays(reference_potential["normals"]),
            flat_arrays(current_potential["normals"]),
            rtol,
            atol,
        )
    )
    groups.append(
        compare_group(
            "boundary_coordinates",
            flat_arrays(reference_potential["nodal"]),
            flat_arrays(current_potential["nodal"]),
            rtol,
            atol,
        )
    )
    reference_connectivity = reference_potential["connectivity"]
    current_connectivity = current_potential["connectivity"]
    if reference_connectivity != current_connectivity:
        connectivity_ok = False
    else:
        connectivity_ok = True

    reference_field = parse_field_tecplot(
        find_output(reference_dir, "field_potential0.plt")
    )
    current_field = parse_field_tecplot(
        find_output(current_dir, "field_potential0.plt")
    )
    if reference_field["dimensions"] != current_field["dimensions"]:
        raise ValueError(
            "field grid dimensions differ: reference %s, current %s"
            % (reference_field["dimensions"], current_field["dimensions"])
        )
    groups.append(
        compare_group(
            "field_phi",
            flat_arrays(reference_field["variables"][3:9]),
            flat_arrays(current_field["variables"][3:9]),
            rtol,
            atol,
        )
    )
    groups.append(
        compare_group(
            "field_coordinates",
            flat_arrays(reference_field["variables"][0:3]),
            flat_arrays(current_field["variables"][0:3]),
            rtol,
            atol,
        )
    )

    print("Case %s (rtol=%.3g, atol=%.3g)" % (case, rtol, atol))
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
    return all_ok


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("current_dir")
    parser.add_argument("reference_dir")
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--atol", type=float, default=DEFAULT_ATOL)
    args = parser.parse_args()
    try:
        ok = check_case(
            args.case,
            args.current_dir,
            args.reference_dir,
            args.rtol,
            args.atol,
        )
    except (ValueError, FileNotFoundError) as error:
        print("ERROR: %s" % error, file=sys.stderr)
        sys.exit(2)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
