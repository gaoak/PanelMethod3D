#!/usr/bin/env python3
"""Validate topology, panel count and quadrilateral angles of an MSH2 surface."""

import argparse
import math

from filter_quad_angles import polygon_angles


def main(path="wing.msh", minimum_quad_angle=45.0, maximum_quad_angle=135.0):
    nodes = {}
    triangles = []
    quads = []
    physical_tags = set()
    element_types = {}

    with open(path, "r") as stream:
        lines = iter(stream)
        for line in lines:
            marker = line.strip()
            if marker == "$Nodes":
                for _ in range(int(next(lines))):
                    fields = next(lines).split()
                    nodes[int(fields[0])] = tuple(map(float, fields[1:4]))
            elif marker == "$Elements":
                for _ in range(int(next(lines))):
                    fields = list(map(int, next(lines).split()))
                    element_type = fields[1]
                    tag_count = fields[2]
                    tags = fields[3 : 3 + tag_count]
                    connectivity = fields[3 + tag_count :]
                    element_types[element_type] = element_types.get(element_type, 0) + 1
                    if tags:
                        physical_tags.add(tags[0])
                    if element_type == 2:
                        triangles.append(connectivity)
                    elif element_type == 3:
                        quads.append(connectivity)
                        first, second, third, fourth = connectivity
                        triangles.extend(((first, second, third), (first, third, fourth)))

    edges = {}
    minimum_area = float("inf")
    maximum_area = 0.0
    referenced_nodes = set()
    for triangle in triangles:
        referenced_nodes.update(triangle)
        first, second, third = (nodes[index] for index in triangle)
        ab = tuple(second[i] - first[i] for i in range(3))
        ac = tuple(third[i] - first[i] for i in range(3))
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        area = 0.5 * math.sqrt(sum(value * value for value in cross))
        minimum_area = min(minimum_area, area)
        maximum_area = max(maximum_area, area)
        for start, end in zip(triangle, triangle[1:] + triangle[:1]):
            key = (start, end) if start < end else (end, start)
            count, balance = edges.get(key, (0, 0))
            edges[key] = (count + 1, balance + (1 if start < end else -1))

    nonmanifold = sum(count != 2 for count, _ in edges.values())
    inconsistent = sum(count == 2 and balance != 0 for count, balance in edges.values())
    euler = len(referenced_nodes) - len(edges) + len(triangles)
    panel_count = element_types.get(2, 0) + element_types.get(3, 0)
    quad_angles = [
        angle
        for connectivity in quads
        for angle in polygon_angles(connectivity, nodes)
    ]
    print("nodes: %d (%d referenced)" % (len(nodes), len(referenced_nodes)))
    print("element types: %s" % element_types)
    print("surface panels: %d / 30000 maximum" % panel_count)
    print("physical tags: %s" % sorted(physical_tags))
    print("triangle area: min=%.9g max=%.9g" % (minimum_area, maximum_area))
    if quad_angles:
        print(
            "quad angles: min=%.9g max=%.9g, allowed=[%.9g, %.9g] degrees"
            % (
                min(quad_angles),
                max(quad_angles),
                minimum_quad_angle,
                maximum_quad_angle,
            )
        )
    print("surface edges: %d, nonmanifold/boundary=%d, inconsistent=%d" % (len(edges), nonmanifold, inconsistent))
    print("Euler characteristic: %d" % euler)
    if set(element_types) - {2, 3} or physical_tags != {1}:
        raise SystemExit("ERROR: unexpected element type or physical tag")
    if panel_count > 30000:
        raise SystemExit("ERROR: surface panel count exceeds 30000")
    angle_tolerance = 1.0e-7
    if quad_angles and (
        min(quad_angles) < minimum_quad_angle - angle_tolerance
        or max(quad_angles) > maximum_quad_angle + angle_tolerance
    ):
        raise SystemExit("ERROR: quadrilateral angle is outside the allowed range")
    if minimum_area <= 0.0 or nonmanifold or inconsistent or euler != 2:
        raise SystemExit("ERROR: surface is not a closed, consistently oriented genus-0 mesh")
    print("PASS: closed, consistently oriented genus-0 surface mesh")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mesh", nargs="?", default="wing.msh")
    parser.add_argument("--min-quad-angle", type=float, default=45.0)
    parser.add_argument("--max-quad-angle", type=float, default=135.0)
    arguments = parser.parse_args()
    main(
        arguments.mesh,
        arguments.min_quad_angle,
        arguments.max_quad_angle,
    )
