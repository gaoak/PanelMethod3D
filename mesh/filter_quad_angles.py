#!/usr/bin/env python3
"""Split recombined MSH2 quads whose corner angles exceed quality limits."""

import argparse
import math
import os
import tempfile


def vector(first, second):
    return tuple(second[index] - first[index] for index in range(3))


def angle_between(first, second):
    first_norm = math.sqrt(sum(value * value for value in first))
    second_norm = math.sqrt(sum(value * value for value in second))
    if first_norm == 0.0 or second_norm == 0.0:
        return 0.0
    cosine = sum(first[index] * second[index] for index in range(3)) / (
        first_norm * second_norm
    )
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def polygon_angles(connectivity, nodes):
    angles = []
    for index, node_id in enumerate(connectivity):
        centre = nodes[node_id]
        previous = nodes[connectivity[index - 1]]
        following = nodes[connectivity[(index + 1) % len(connectivity)]]
        angles.append(
            angle_between(vector(centre, previous), vector(centre, following))
        )
    return angles


def triangle_min_angle(connectivity, nodes):
    return min(polygon_angles(connectivity, nodes))


def best_quad_split(connectivity, nodes):
    first, second, third, fourth = connectivity
    candidates = (
        ((first, second, third), (first, third, fourth)),
        ((first, second, fourth), (second, third, fourth)),
    )
    return max(
        candidates,
        key=lambda pair: min(triangle_min_angle(triangle, nodes) for triangle in pair),
    )


def read_msh2(path):
    with open(path, "r") as stream:
        lines = stream.readlines()

    nodes = {}
    element_marker = None
    element_end = None
    elements = []
    index = 0
    while index < len(lines):
        marker = lines[index].strip()
        if marker == "$Nodes":
            count = int(lines[index + 1])
            for line in lines[index + 2 : index + 2 + count]:
                fields = line.split()
                nodes[int(fields[0])] = tuple(map(float, fields[1:4]))
            index += count + 3
            continue
        if marker == "$Elements":
            element_marker = index
            count = int(lines[index + 1])
            elements = [
                list(map(int, line.split()))
                for line in lines[index + 2 : index + 2 + count]
            ]
            element_end = index + 2 + count
            break
        index += 1
    if element_marker is None or element_end is None:
        raise ValueError("MSH2 file does not contain an $Elements section")
    return lines, nodes, elements, element_marker, element_end


def filter_quads(path, minimum_angle, maximum_angle):
    lines, nodes, elements, marker, end = read_msh2(path)
    filtered = []
    kept_quads = 0
    split_quads = 0
    original_triangles = 0
    before_minimum = 180.0
    before_maximum = 0.0

    for fields in elements:
        element_type = fields[1]
        tag_count = fields[2]
        tags = fields[3 : 3 + tag_count]
        connectivity = fields[3 + tag_count :]
        if element_type != 3:
            filtered.append((element_type, tags, connectivity))
            if element_type == 2:
                original_triangles += 1
            continue

        angles = polygon_angles(connectivity, nodes)
        before_minimum = min(before_minimum, min(angles))
        before_maximum = max(before_maximum, max(angles))
        if min(angles) >= minimum_angle and max(angles) <= maximum_angle:
            filtered.append((3, tags, connectivity))
            kept_quads += 1
        else:
            for triangle in best_quad_split(connectivity, nodes):
                filtered.append((2, tags, list(triangle)))
            split_quads += 1

    output_elements = []
    for element_id, (element_type, tags, connectivity) in enumerate(filtered, 1):
        fields = [element_id, element_type, len(tags)] + tags + list(connectivity)
        output_elements.append(" ".join(map(str, fields)) + "\n")

    output_lines = (
        lines[: marker + 1]
        + [str(len(output_elements)) + "\n"]
        + output_elements
        + lines[end:]
    )
    directory = os.path.dirname(os.path.abspath(path))
    descriptor, temporary = tempfile.mkstemp(prefix=".quad-angle-", suffix=".msh", dir=directory)
    try:
        with os.fdopen(descriptor, "w") as stream:
            stream.writelines(output_lines)
        os.replace(temporary, path)
    except Exception:
        if os.path.exists(temporary):
            os.unlink(temporary)
        raise

    print(
        "quad angles before filtering: min=%.6g max=%.6g degrees"
        % (before_minimum, before_maximum)
    )
    print(
        "quad angle filter: kept=%d split=%d, original triangles=%d, limits=[%.6g, %.6g]"
        % (kept_quads, split_quads, original_triangles, minimum_angle, maximum_angle)
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mesh")
    parser.add_argument("--min-angle", type=float, default=45.0)
    parser.add_argument("--max-angle", type=float, default=135.0)
    args = parser.parse_args()
    if not 0.0 < args.min_angle < args.max_angle < 180.0:
        parser.error("angle limits must satisfy 0 < min < max < 180")
    filter_quads(args.mesh, args.min_angle, args.max_angle)


if __name__ == "__main__":
    main()
