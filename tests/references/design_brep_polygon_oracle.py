"""Independent topology expectations from frozen polygon recipe inputs.

This script intentionally imports no SolidCraft or trivariate production code.
It interprets only the frozen v2 recipe contract and the separately frozen
expected values in polygon_topology_manifest.json.
"""

from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "tests/solidcraft_direct_records/polygon_topology_manifest.json"


def polygon_area2(vertices: list[list[int]]) -> int:
    return sum(
        vertices[i][0] * vertices[(i + 1) % len(vertices)][1]
        - vertices[(i + 1) % len(vertices)][0] * vertices[i][1]
        for i in range(len(vertices))
    )



def orientation(a: list[int], b: list[int], c: list[int]) -> int:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def on_segment(a: list[int], b: list[int], p: list[int]) -> bool:
    return orientation(a, b, p) == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])


def segments_intersect(a: list[int], b: list[int], c: list[int], d: list[int]) -> bool:
    o1, o2 = orientation(a, b, c), orientation(a, b, d)
    o3, o4 = orientation(c, d, a), orientation(c, d, b)
    if o1 == 0 and on_segment(a, b, c):
        return True
    if o2 == 0 and on_segment(a, b, d):
        return True
    if o3 == 0 and on_segment(c, d, a):
        return True
    if o4 == 0 and on_segment(c, d, b):
        return True
    return (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0)


def validate_simple_disjoint_loops(loops: list[dict]) -> None:
    for loop in loops:
        vertices = loop["vertices"]
        if polygon_area2(vertices) == 0:
            raise ValueError("loop must enclose nonzero area")
        count = len(vertices)
        for i in range(count):
            a, b = vertices[i], vertices[(i + 1) % count]
            for j in range(i + 1, count):
                if j == i or j == (i + 1) % count or (j + 1) % count == i:
                    continue
                c, d = vertices[j], vertices[(j + 1) % count]
                if segments_intersect(a, b, c, d):
                    raise ValueError("loop must be simple and non-self-touching")
    for i, first in enumerate(loops):
        for second in loops[i + 1:]:
            for a_i, a in enumerate(first["vertices"]):
                b = first["vertices"][(a_i + 1) % len(first["vertices"])]
                for b_i, c in enumerate(second["vertices"]):
                    d = second["vertices"][(b_i + 1) % len(second["vertices"])]
                    if segments_intersect(a, b, c, d):
                        raise ValueError("loops must be pairwise disjoint and non-touching")


def point_in_polygon(point: list[int], polygon: list[list[int]]) -> bool:
    x, y = point
    inside = False
    for i, a in enumerate(polygon):
        b = polygon[(i + 1) % len(polygon)]
        if on_segment(a, b, point):
            return True
        if (a[1] > y) != (b[1] > y):
            lhs = (x - a[0]) * (b[1] - a[1])
            rhs = (b[0] - a[0]) * (y - a[1])
            if (lhs < rhs) == (b[1] > a[1]):
                inside = not inside
    return inside


def segment_length(a: list[int], b: list[int]) -> Fraction:
    square = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
    root = math.isqrt(square)
    if root * root != square:
        raise ValueError("fixture edge length is not rational")
    return Fraction(root)


def loop_perimeter(loop: dict) -> Fraction:
    vertices = loop["vertices"]
    return sum(
        (segment_length(vertices[i], vertices[(i + 1) % len(vertices)]) for i in range(len(vertices))),
        Fraction(0),
    )


def operation_kind(operation: dict, height: int) -> str:
    low, high = operation["z_interval_mm"]
    if [low, high] == [0, height]:
        return "through"
    if high == height and 0 <= low < high:
        return "blind"
    raise ValueError("only full-height through cuts and top-open blind pockets are in scope")


def analyze_recipe(recipe: dict) -> dict:
    if recipe.get("family") != "sketch_layers_v2":
        raise ValueError("positive oracle requires sketch_layers_v2")
    base_id = recipe["base_operation_id"]
    height = recipe["height_mm"]
    outer = recipe["outer"]
    loops = [(outer, base_id, "outer")]
    cuts = []
    operation_ids = {base_id}
    for op in recipe["operations"]:
        if op["operation_id"] in operation_ids:
            raise ValueError("operation IDs must be unique in a body")
        operation_ids.add(op["operation_id"])
        kind = operation_kind(op, height)
        cuts.append((op, kind))
        loops.append((op, op["operation_id"], kind))
    validate_simple_disjoint_loops([loop for loop, _, _ in loops])
    if any(not point_in_polygon(op["vertices"][0], outer["vertices"]) for op, _ in cuts):
        raise ValueError("every cut loop must lie inside the outer loop")

    segment_total = 0
    entity_ids_by_operation: dict[str, set[str]] = {}
    for loop, op_id, role in loops:
        if "entity_ids" not in loop:
            raise ValueError("LineageUnavailable: explicit entity_ids are required")
        vertices, entity_ids = loop["vertices"], loop["entity_ids"]
        if len(vertices) < 3 or len(vertices) != len(entity_ids):
            raise ValueError("each loop needs one explicit entity id per directed segment")
        seen = entity_ids_by_operation.setdefault(op_id, set())
        if not op_id or len(set(entity_ids)) != len(entity_ids) or any(not x for x in entity_ids) or seen.intersection(entity_ids):
            raise ValueError("lineage IDs must be explicit, nonempty and unique in the operation")
        seen.update(entity_ids)
        segment_total += len(entity_ids)

    outer_area = Fraction(abs(polygon_area2(outer["vertices"])), 2)
    through_area = Fraction(0)
    blind_area = Fraction(0)
    through_perimeter = Fraction(0)
    blind_perimeter = Fraction(0)
    blind_volume = Fraction(0)
    blind_wall_area = Fraction(0)
    through_count = blind_count = 0
    lineage = [
        {"operation_id": base_id, "role": "cap_start", "sketch_entity_id": None},
        {"operation_id": base_id, "role": "cap_end", "sketch_entity_id": None},
    ]
    for entity_id in outer["entity_ids"]:
        lineage.append({"operation_id": base_id, "role": "lateral", "sketch_entity_id": entity_id})
    for op, kind in cuts:
        area = Fraction(abs(polygon_area2(op["vertices"])), 2)
        perimeter = loop_perimeter(op)
        if kind == "through":
            through_count += 1
            through_area += area
            through_perimeter += perimeter
            face_role = "through_wall"
        else:
            blind_count += 1
            blind_area += area
            blind_perimeter += perimeter
            depth = Fraction(op["z_interval_mm"][1] - op["z_interval_mm"][0])
            blind_volume += area * depth
            blind_wall_area += perimeter * depth
            face_role = "pocket_wall"
            lineage.append({"operation_id": op["operation_id"], "role": "pocket_floor", "sketch_entity_id": None})
        for entity_id in op["entity_ids"]:
            lineage.append({"operation_id": op["operation_id"], "role": face_role, "sketch_entity_id": entity_id})

    outer_perimeter = loop_perimeter(outer)
    face_count = 2 + len(outer["entity_ids"]) + sum(len(op["entity_ids"]) for op, _ in cuts) + blind_count
    edge_count = 3 * segment_total
    vertex_count = 2 * segment_total
    inner_loops = 2 * through_count + blind_count
    genus = through_count
    euler_left = vertex_count - edge_count + face_count - inner_loops
    euler_right = 2 * (1 - genus)
    if euler_left != euler_right:
        raise AssertionError((euler_left, euler_right))

    volume = outer_area * height - through_area * height - blind_volume
    cap_start = outer_area - through_area
    cap_end = outer_area - through_area - blind_area
    side_area = outer_perimeter * height
    wall_area = through_perimeter * height + blind_wall_area
    floor_area = blind_area
    surface_area = cap_start + cap_end + side_area + wall_area + floor_area

    edge_groups: dict[str, dict[str, str | int]] = {}
    for loop, _, kind in loops:
        vertices, ids = loop["vertices"], loop["entity_ids"]
        for i, entity_id in enumerate(ids):
            length = segment_length(vertices[i], vertices[(i + 1) % len(vertices)])
            if kind == "outer":
                group, copies = "outer_boundary", 2
            elif kind == "through":
                group, copies = "through_boundary", 2
            else:
                group, copies = "pocket_opening", 1
            key = f"{group}:{entity_id}"
            edge_groups[key] = {"count": copies, "length_mm": str(length)}
            if kind == "blind":
                edge_groups[f"pocket_floor:{entity_id}"] = {"count": 1, "length_mm": str(length)}
            edge_groups[f"longitudinal:{entity_id}"] = {
                "count": 1,
                "length_mm": str(height if kind != "blind" else Fraction(loop["z_interval_mm"][1] - loop["z_interval_mm"][0])),
            }

    return {
        "counts": {"faces": face_count, "edges": edge_count, "vertices": vertex_count,
                   "inner_loops": inner_loops, "shells": 1, "genus": genus},
        "euler_check": {"left": euler_left, "right": euler_right},
        "volume_mm3": str(volume),
        "surface_area_mm2": str(surface_area),
        "face_area_groups_mm2": {"cap_start": str(cap_start), "cap_end": str(cap_end),
                                  "outer_lateral_total": str(side_area),
                                  "cut_walls_total": str(wall_area), "pocket_floors_total": str(floor_area)},
        "edge_length_groups": edge_groups,
        "lineage_faces": sorted(lineage, key=lambda x: (x["operation_id"], x["role"], x["sketch_entity_id"] or "")),
    }


def legacy_coverage(manifest: dict) -> list[dict]:
    rows = []
    for item in manifest["legacy_corpora"]:
        path = ROOT / item["path"]
        corpus = json.loads(path.read_text())
        if len(corpus) != item["cases"]:
            raise AssertionError(f"{item['path']}: expected {item['cases']} rows, got {len(corpus)}")
        families = set()
        for row in corpus:
            recipe = row.get("recipe", row)
            families.add(recipe.get("family"))
            if recipe.get("family") != item["family"]:
                raise AssertionError(f"unexpected family in {item['path']}")
            # Legacy families are not silently upgraded to the strict v2 contract.
            if recipe.get("family") == "sketch_layers_v2":
                raise AssertionError(f"v2 recipe unexpectedly listed as legacy: {item['path']}")
        rows.append({"path": item["path"], "cases": len(corpus), "family": next(iter(families)),
                     "design_export_status": item["lineage_status"], "missing": item["missing"]})
    return rows


def build_report() -> dict:
    manifest = json.loads(MANIFEST.read_text())
    results = []
    for case in manifest["v2_cases"]:
        actual = analyze_recipe(case["recipe"])
        expected = case["expected"]
        counts = actual["counts"]
        for key in ("faces", "edges", "vertices", "inner_loops", "shells", "genus"):
            if counts[key] != expected[key]:
                raise AssertionError(f"{case['id']} {key}: {counts[key]} != {expected[key]}")
        if actual["volume_mm3"] != expected["volume_mm3"]:
            raise AssertionError(f"{case['id']} volume mismatch")
        if actual["surface_area_mm2"] != expected["surface_area_mm2"]:
            raise AssertionError(f"{case['id']} area mismatch")
        results.append({"id": case["id"], **actual})
    return {"manifest": "tests/solidcraft_direct_records/polygon_topology_manifest.json",
            "legacy_coverage": legacy_coverage(manifest), "v2_positive_cases": results,
            "host_schema": "unresolved; no host behavior inferred by this oracle"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = json.dumps(build_report(), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload, end="")


if __name__ == "__main__":
    main()
