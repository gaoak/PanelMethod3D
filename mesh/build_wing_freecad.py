#!/usr/bin/env python3
"""Build a thickened solid from a ruled Tecplot FE surface.

Run this script with FreeCADCmd (FreeCAD 0.20.1 in this project).  The input
surface must be a one-element-wide chain of quadrilaterals.  Each cross-section
is a straight segment; the two boundary rails and centreline may curve in 3D.
"""

import argparse
import math
import os
import re
import sys

import FreeCAD as App
import Part


def read_tecplot(path):
    with open(path, "r") as stream:
        lines = stream.readlines()

    header = "".join(lines[:20])
    node_match = re.search(r"\b(?:Nodes|N)\s*=\s*(\d+)", header, re.IGNORECASE)
    elem_match = re.search(r"\b(?:Elements|E)\s*=\s*(\d+)", header, re.IGNORECASE)
    zone_match = re.search(r"ZONETYPE\s*=\s*([^,\s]+)", header, re.IGNORECASE)
    if not node_match or not elem_match or not zone_match:
        raise ValueError("Tecplot ZONE must specify Nodes, Elements and ZONETYPE")

    node_count = int(node_match.group(1))
    elem_count = int(elem_match.group(1))
    zone_type = zone_match.group(1).upper()
    nodes_per_element = {
        "FETRIANGLE": 3,
        "FEQUADRILATERAL": 4,
    }.get(zone_type)
    if nodes_per_element is None:
        raise ValueError("unsupported Tecplot zone type: %s" % zone_type)

    data_start = None
    for index, line in enumerate(lines):
        if re.search(r"DT\s*=", line, re.IGNORECASE):
            data_start = index + 1
            break
    if data_start is None:
        for index, line in enumerate(lines):
            if re.search(r"DATAPACKING\s*=\s*POINT", line, re.IGNORECASE):
                data_start = index + 1
                break
    if data_start is None:
        raise ValueError("cannot locate Tecplot point data")

    points = []
    cursor = data_start
    while cursor < len(lines) and len(points) < node_count:
        fields = lines[cursor].split()
        cursor += 1
        if len(fields) < 3:
            continue
        try:
            points.append(App.Vector(float(fields[0]), float(fields[1]), float(fields[2])))
        except ValueError:
            continue
    if len(points) != node_count:
        raise ValueError("expected %d nodes, found %d" % (node_count, len(points)))

    elements = []
    while cursor < len(lines) and len(elements) < elem_count:
        fields = lines[cursor].split()
        cursor += 1
        if len(fields) < nodes_per_element:
            continue
        try:
            element = [int(value) - 1 for value in fields[:nodes_per_element]]
        except ValueError:
            continue
        if min(element) < 0 or max(element) >= node_count:
            raise ValueError("element contains a node index outside 1..%d" % node_count)
        elements.append(element)
    if len(elements) != elem_count:
        raise ValueError("expected %d elements, found %d" % (elem_count, len(elements)))
    return points, elements


def ordered_boundary(elements):
    edge_counts = {}
    for element in elements:
        for first, second in zip(element, element[1:] + element[:1]):
            key = tuple(sorted((first, second)))
            edge_counts[key] = edge_counts.get(key, 0) + 1
    boundary_edges = [edge for edge, count in edge_counts.items() if count == 1]
    adjacency = {}
    for first, second in boundary_edges:
        adjacency.setdefault(first, []).append(second)
        adjacency.setdefault(second, []).append(first)
    if not adjacency or any(len(neighbours) != 2 for neighbours in adjacency.values()):
        raise ValueError("input does not have one manifold closed boundary")

    start = min(adjacency)
    loop = [start]
    previous = None
    current = start
    while True:
        candidates = adjacency[current]
        following = candidates[0] if candidates[0] != previous else candidates[1]
        if following == start:
            break
        if following in loop:
            raise ValueError("boundary contains more than one loop")
        loop.append(following)
        previous, current = current, following
    if len(loop) != len(adjacency):
        raise ValueError("input contains holes or disconnected boundaries")
    return loop


def polygon_normal(points, loop):
    # Newell's method is stable for an arbitrarily oriented planar polygon.
    normal = App.Vector(0.0, 0.0, 0.0)
    for first_index, second_index in zip(loop, loop[1:] + loop[:1]):
        first = points[first_index]
        second = points[second_index]
        normal.x += (first.y - second.y) * (first.z + second.z)
        normal.y += (first.z - second.z) * (first.x + second.x)
        normal.z += (first.x - second.x) * (first.y + second.y)
    if normal.Length <= 1.0e-14:
        raise ValueError("boundary has zero area")
    normal.normalize()
    return normal


def remove_collinear(points, loop, tolerance):
    reduced = list(loop)
    changed = True
    while changed and len(reduced) > 3:
        changed = False
        kept = []
        for index, current in enumerate(reduced):
            previous = reduced[index - 1]
            following = reduced[(index + 1) % len(reduced)]
            first = points[current] - points[previous]
            second = points[following] - points[current]
            scale = max(first.Length * second.Length, 1.0)
            if first.cross(second).Length <= tolerance * scale and first.dot(second) > 0.0:
                changed = True
            else:
                kept.append(current)
        reduced = kept
    return reduced


def validate_planarity(points, normal, tolerance):
    origin = points[0]
    max_distance = max(abs((point - origin).dot(normal)) for point in points)
    if max_distance > tolerance:
        raise ValueError(
            "surface is not planar: maximum deviation %.9g exceeds %.9g"
            % (max_distance, tolerance)
        )
    return max_distance


def element_edges(element):
    return [tuple(sorted(edge)) for edge in zip(element, element[1:] + element[:1])]


def opposite_edge(element, edge):
    cyclic = list(zip(element, element[1:] + element[:1]))
    key = tuple(sorted(edge))
    for index, candidate in enumerate(cyclic):
        if tuple(sorted(candidate)) == key:
            return tuple(cyclic[(index + 2) % 4])
    raise ValueError("edge is not part of quadrilateral")


def ordered_cross_sections(points, elements):
    """Return consistently oriented two-node sections along a quad chain."""
    if not elements or any(len(element) != 4 for element in elements):
        raise ValueError("ruled-surface reconstruction requires quadrilateral elements")

    edge_owners = {}
    for element_index, element in enumerate(elements):
        for edge in element_edges(element):
            edge_owners.setdefault(edge, []).append(element_index)
    if any(len(owners) > 2 for owners in edge_owners.values()):
        raise ValueError("input contains a non-manifold edge")

    neighbours = {index: [] for index in range(len(elements))}
    shared_by_pair = {}
    for edge, owners in edge_owners.items():
        if len(owners) == 2:
            first, second = owners
            neighbours[first].append(second)
            neighbours[second].append(first)
            shared_by_pair[tuple(sorted((first, second)))] = edge
    if len(elements) == 1:
        edge_pairs = [(element_edges(elements[0])[0], element_edges(elements[0])[2]),
                      (element_edges(elements[0])[1], element_edges(elements[0])[3])]
        start_edge, end_edge = max(
            edge_pairs,
            key=lambda pair: 0.5 * sum((points[b] - points[a]).Length for a, b in pair),
        )
        raw_sections = [start_edge, end_edge]
    else:
        endpoints = [index for index, adjacent in neighbours.items() if len(adjacent) == 1]
        if len(endpoints) != 2 or any(len(adjacent) > 2 for adjacent in neighbours.values()):
            raise ValueError("elements must form one open, one-element-wide quadrilateral chain")
        order = [endpoints[0]]
        previous = None
        while len(order) < len(elements):
            candidates = [item for item in neighbours[order[-1]] if item != previous]
            if len(candidates) != 1:
                raise ValueError("quadrilateral chain is disconnected or branched")
            previous, following = order[-1], candidates[0]
            order.append(following)
        if len(set(order)) != len(elements):
            raise ValueError("quadrilateral chain contains a loop")

        first_shared = shared_by_pair[tuple(sorted((order[0], order[1])))]
        last_shared = shared_by_pair[tuple(sorted((order[-2], order[-1])))]
        raw_sections = [opposite_edge(elements[order[0]], first_shared)]
        raw_sections.extend(
            shared_by_pair[tuple(sorted((first, second)))]
            for first, second in zip(order, order[1:])
        )
        raw_sections.append(opposite_edge(elements[order[-1]], last_shared))

    sections = [tuple(raw_sections[0])]
    for section in raw_sections[1:]:
        first, second = section
        previous_first, previous_second = sections[-1]
        direct = (points[first] - points[previous_first]).Length + (points[second] - points[previous_second]).Length
        crossed = (points[second] - points[previous_first]).Length + (points[first] - points[previous_second]).Length
        sections.append((first, second) if direct <= crossed else (second, first))
    return sections


def build_shape(points, elements, thickness, tolerance):
    sections = ordered_cross_sections(points, elements)
    rail0 = [points[first] for first, _ in sections]
    rail1 = [points[second] for _, second in sections]
    centres = [(first + second) * 0.5 for first, second in zip(rail0, rail1)]
    parameters = [0.0]
    for first, second in zip(centres, centres[1:]):
        increment = (second - first).Length
        if increment <= tolerance:
            raise ValueError("consecutive cross-sections have coincident centres")
        parameters.append(parameters[-1] + increment)

    curve0 = Part.BSplineCurve()
    curve1 = Part.BSplineCurve()
    curve0.interpolate(Points=rail0, Parameters=parameters, Tolerance=tolerance)
    curve1.interpolate(Points=rail1, Parameters=parameters, Tolerance=tolerance)
    face = Part.makeRuledSurface(curve0.toShape(), curve1.toShape())
    if face.isNull() or not face.isValid() or len(face.Faces) != 1:
        raise RuntimeError("FreeCAD ruled-surface construction failed")

    # Inflate symmetrically: each temporary solid spans from the original
    # surface to one offset face.  Their union has total local-normal thickness
    # ``thickness`` while keeping the Tecplot surface on the mid-surface.
    half_thickness = 0.5 * thickness
    positive_half = face.makeOffsetShape(
        half_thickness, tolerance, offsetMode=0, join=0, fill=True
    )
    negative_half = face.makeOffsetShape(
        -half_thickness, tolerance, offsetMode=0, join=0, fill=True
    )
    solid = positive_half.fuse(negative_half).removeSplitter()
    if solid.isNull() or not solid.isValid() or len(solid.Solids) != 1:
        raise RuntimeError("symmetric local-normal inflation did not produce one valid solid")

    span_lengths = [(second - first).Length for first, second in zip(rail0, rail1)]
    return solid, len(sections), parameters[-1], min(span_lengths), max(span_lengths)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", nargs="?", default="wing.dat")
    parser.add_argument("--brep", default="wing_thickened.brep")
    parser.add_argument("--step", default=None, help="optional STEP output path")
    parser.add_argument("--fcstd", default="wing_thickened.FCStd")
    parser.add_argument("--thickness", type=float, default=0.02)
    parser.add_argument("--tolerance", type=float, default=1.0e-8)
    args = parser.parse_args()

    if args.thickness <= 0.0:
        parser.error("thickness must be positive")
    points, elements = read_tecplot(args.input)
    shape, section_count, centreline_length, min_span, max_span = build_shape(
        points, elements, args.thickness, args.tolerance
    )

    shape.exportBrep(args.brep)
    feature = Part.show(shape)
    document = App.ActiveDocument
    document.Label = "Thickened wing generated from %s" % os.path.basename(args.input)
    document.recompute()
    document.saveAs(args.fcstd)
    if args.step:
        Part.export([feature], args.step)

    box = shape.BoundBox
    print("FreeCAD %s" % App.Version()[0:3])
    print("input: %d nodes, %d elements" % (len(points), len(elements)))
    print("cross-sections: %d" % section_count)
    print("centreline polyline length: %.12g" % centreline_length)
    print("span length range: %.12g .. %.12g" % (min_span, max_span))
    print("symmetric offset per side: %.12g" % (0.5 * args.thickness))
    print("solid: %d faces, %d edges, valid=%s" % (len(shape.Faces), len(shape.Edges), shape.isValid()))
    print(
        "bounds: [%.9g, %.9g] x [%.9g, %.9g] x [%.9g, %.9g]"
        % (box.XMin, box.XMax, box.YMin, box.YMax, box.ZMin, box.ZMax)
    )
    print("volume: %.12g" % shape.Volume)
    outputs = [args.brep, args.fcstd]
    if args.step:
        outputs.append(args.step)
    print("wrote: %s" % ", ".join(outputs))


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print("ERROR: %s" % error, file=sys.stderr)
        raise
