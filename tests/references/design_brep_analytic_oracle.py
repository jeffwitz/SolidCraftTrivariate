"""Independent analytic expectations for the SolidCraft record vocabulary probes.

This module uses closed-form geometry from the frozen case dimensions. It does
not import the production kernel, host importer, or host-generated geometry.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

PI = Decimal("3.14159265358979323846264338327950288419716939937510")


def fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


@dataclass(frozen=True)
class PiMeasure:
    """Exact scalar represented as rational + rational*pi."""

    rational: Fraction = Fraction(0)
    pi: Fraction = Fraction(0)

    def __add__(self, other: PiMeasure) -> PiMeasure:
        return PiMeasure(self.rational + other.rational, self.pi + other.pi)

    def __mul__(self, factor: int | Fraction) -> PiMeasure:
        f = Fraction(factor)
        return PiMeasure(self.rational * f, self.pi * f)

    def as_json(self, unit: str) -> dict[str, str]:
        with localcontext() as context:
            context.prec = 48
            decimal = (
                Decimal(self.rational.numerator) / Decimal(self.rational.denominator)
                + PI * Decimal(self.pi.numerator) / Decimal(self.pi.denominator)
            )
        return {
            "unit": unit,
            "rational_part": fraction_text(self.rational),
            "pi_coefficient": fraction_text(self.pi),
            "decimal_approximation": format(decimal, ".17g"),
        }


ZERO = PiMeasure()


def measure_groups(groups: list[tuple[str, int, PiMeasure]], unit: str) -> dict:
    return {
        "groups": [
            {"role": role, "count": count, "measure": measure.as_json(unit)}
            for role, count, measure in groups
        ],
        "total": sum((measure * count for _, count, measure in groups), ZERO).as_json(unit),
    }


def topology(faces: int, edges: int, vertices: int, inner_loops: int, genus: int) -> dict:
    left = vertices - edges + faces - inner_loops
    right = 2 * (1 - genus)
    assert left == right, (left, right)
    return {
        "canonical_design_counts": {
            "faces": faces,
            "edges": edges,
            "vertices": vertices,
            "inner_face_loops": inner_loops,
            "shells": 1,
            "genus": genus,
        },
        "euler_check": {"left": left, "right": right, "passes": True},
    }


def box_case(case_id: str, dimensions: tuple[int, int, int], hole: dict | None) -> dict:
    """Closed-form topology and metric oracle for an axis-aligned box feature."""
    x, y, z = dimensions
    volume = Fraction(x * y * z)
    outer_area = Fraction(2 * (x * y + x * z + y * z))
    outer_edge_groups = [
        ("outer_x_edges", 4, PiMeasure(Fraction(x))),
        ("outer_y_edges", 4, PiMeasure(Fraction(y))),
        ("outer_z_edges", 4, PiMeasure(Fraction(z))),
    ]
    outer_edges = measure_groups(outer_edge_groups, "mm")

    if hole is None:
        return {
            "case": case_id,
            "geometry": {"kind": "box", "dimensions_mm": list(dimensions)},
            "volume_mm3": PiMeasure(volume).as_json("mm^3"),
            "surface_area_mm2": PiMeasure(outer_area).as_json("mm^2"),
            "face_area_groups": measure_groups(
                [
                    ("x_normal_faces", 2, PiMeasure(Fraction(y * z))),
                    ("y_normal_faces", 2, PiMeasure(Fraction(x * z))),
                    ("z_normal_faces", 2, PiMeasure(Fraction(x * y))),
                ],
                "mm^2",
            ),
            "edge_length_groups": outer_edges,
            **topology(faces=6, edges=12, vertices=8, inner_loops=0, genus=0),
            "host_specific_topology": "none for planar box faces; verify ImportRecords acceptance",
        }

    hx, hy = hole["width_mm"], hole["height_mm"]
    depth = hole["depth_mm"]
    through = hole["kind"] == "through_rectangle"
    assert 0 < hx < x and 0 < hy < y and 0 < depth <= z
    opening_area = Fraction(hx * hy)
    volume -= opening_area * depth
    outer_area -= opening_area * (2 if through else 1)
    perimeter = 2 * (hx + hy)

    if through:
        face_groups = [
            ("outer_x_normal_faces", 2, PiMeasure(Fraction(y * z))),
            ("outer_y_normal_faces", 2, PiMeasure(Fraction(x * z))),
            ("top_and_bottom_with_opening", 2, PiMeasure(Fraction(x * y - hx * hy))),
            ("through_wall_per_entity", 2, PiMeasure(Fraction(hy * z))),
            ("through_wall_per_entity", 2, PiMeasure(Fraction(hx * z))),
        ]
        edge_groups = outer_edge_groups + [
            ("opening_x_edges_top_and_bottom", 4, PiMeasure(Fraction(hx))),
            ("opening_y_edges_top_and_bottom", 4, PiMeasure(Fraction(hy))),
            ("through_wall_vertical_edges", 4, PiMeasure(Fraction(z))),
        ]
        wall_area = Fraction(perimeter * z)
        total_area = outer_area + wall_area
        expected_faces, expected_edges, expected_vertices, loops, genus = 10, 24, 16, 2, 1
        floor_area = Fraction(0)
    else:
        face_groups = [
            ("outer_x_normal_faces", 2, PiMeasure(Fraction(y * z))),
            ("outer_y_normal_faces", 2, PiMeasure(Fraction(x * z))),
            ("bottom", 1, PiMeasure(Fraction(x * y))),
            ("top_with_opening", 1, PiMeasure(Fraction(x * y - hx * hy))),
            ("pocket_wall_per_entity", 2, PiMeasure(Fraction(hy * depth))),
            ("pocket_wall_per_entity", 2, PiMeasure(Fraction(hx * depth))),
            ("pocket_floor", 1, PiMeasure(opening_area)),
        ]
        edge_groups = outer_edge_groups + [
            ("pocket_opening_x_edges", 2, PiMeasure(Fraction(hx))),
            ("pocket_opening_y_edges", 2, PiMeasure(Fraction(hy))),
            ("pocket_floor_x_edges", 2, PiMeasure(Fraction(hx))),
            ("pocket_floor_y_edges", 2, PiMeasure(Fraction(hy))),
            ("pocket_vertical_edges", 4, PiMeasure(Fraction(depth))),
        ]
        wall_area = Fraction(perimeter * depth)
        floor_area = opening_area
        total_area = outer_area + wall_area + floor_area
        expected_faces, expected_edges, expected_vertices, loops, genus = 11, 24, 16, 1, 0

    edge_total = sum((m * n for _, n, m in edge_groups), ZERO)
    assert volume >= 0 and total_area >= 0
    return {
        "case": case_id,
        "geometry": {
            "kind": hole["kind"],
            "dimensions_mm": list(dimensions),
            "opening_xy_mm": hole["opening_xy_mm"],
            "depth_mm": depth,
        },
        "volume_mm3": PiMeasure(volume).as_json("mm^3"),
        "surface_area_mm2": PiMeasure(total_area).as_json("mm^2"),
        "face_area_groups": measure_groups(face_groups, "mm^2"),
        "edge_length_groups": {
            "groups": [
                {"role": role, "count": count, "measure": m.as_json("mm")}
                for role, count, m in edge_groups
            ],
            "total": edge_total.as_json("mm"),
        },
        **topology(expected_faces, expected_edges, expected_vertices, loops, genus),
        "host_specific_topology": "planar loop orientation and ImportRecords order must be measured by the host probe",
    }


def cylinder_case(case_id: str, bore: bool) -> dict:
    radius, height = 5, 12
    r2 = Fraction(radius * radius)
    circumference = PiMeasure(pi=Fraction(2 * radius))
    circle_area = PiMeasure(pi=r2)
    if not bore:
        face_groups = [
            ("planar_cap", 2, circle_area),
            ("periodic_cylindrical_wall", 1, PiMeasure(pi=Fraction(2 * radius * height))),
        ]
        edge_groups = [
            ("circular_rim", 2, circumference),
            ("periodic_seam", 1, PiMeasure(Fraction(height))),
        ]
        volume = PiMeasure(pi=r2 * height)
        area = PiMeasure(pi=2 * r2 + 2 * radius * height)
        counts = topology(faces=3, edges=3, vertices=2, inner_loops=0, genus=0)
    else:
        x = y = 20
        outer_box_area = Fraction(2 * (x * y + x * height + y * height))
        volume = PiMeasure(Fraction(x * y * height), -r2 * height)
        area = PiMeasure(Fraction(outer_box_area), -2 * r2 + 2 * radius * height)
        face_groups = [
            ("outer_x_normal_faces", 2, PiMeasure(Fraction(y * height))),
            ("outer_y_normal_faces", 2, PiMeasure(Fraction(x * height))),
            ("top_and_bottom_with_bore", 2, PiMeasure(Fraction(x * y), -r2)),
            ("bore_wall", 1, PiMeasure(pi=Fraction(2 * radius * height))),
        ]
        edge_groups = [
            ("outer_x_edges", 4, PiMeasure(Fraction(x))),
            ("outer_y_edges", 4, PiMeasure(Fraction(y))),
            ("outer_z_edges", 4, PiMeasure(Fraction(height))),
            ("circular_bore_rim", 2, circumference),
            ("periodic_seam", 1, PiMeasure(Fraction(height))),
        ]
        counts = topology(faces=7, edges=15, vertices=10, inner_loops=2, genus=1)

    return {
        "case": case_id,
        "geometry": {
            "kind": "full_cylinder" if not bore else "box_with_circular_through_bore",
            "radius_mm": radius,
            "height_mm": height,
            "box_dimensions_mm": [20, 20, height] if bore else None,
            "axis": "z",
            "center_xy_mm": [10, 10] if bore else [0, 0],
        },
        "volume_mm3": volume.as_json("mm^3"),
        "surface_area_mm2": area.as_json("mm^2"),
        "face_area_groups": measure_groups(face_groups, "mm^2"),
        "edge_length_groups": measure_groups(edge_groups, "mm"),
        **counts,
        "host_specific_topology": {
            "status": "canonical counts are the unsplit periodic-face representation",
            "unknowns": [
                "whether SolidCraft accepts a periodic cylindrical face",
                "whether a seam edge is required or is represented by multiple edges",
                "whether the host splits one periodic cylindrical face into half-faces",
                "whether closed circular edges carry one seam vertex or no vertex",
            ],
            "rule": "compare invariant area, length and volume regardless; report any exact seam-preserving split separately",
        },
    }


def build_manifest() -> dict:
    rectangular = {"opening_xy_mm": [[7, 5], [13, 11]], "width_mm": 6, "height_mm": 6}
    return {
        "schema": "solidcraft-records-analytic-oracle-v1",
        "units": "mm",
        "derivation": "Closed-form formulas from the frozen case dimensions; no production builder or host output is used.",
        "cases": [
            box_case("R1.1", (1, 1, 1), None),
            box_case("R1.2", (20, 16, 12), {**rectangular, "kind": "through_rectangle", "depth_mm": 12}),
            box_case("R1.3", (20, 16, 12), {**rectangular, "kind": "blind_rectangular_pocket", "depth_mm": 4}),
            cylinder_case("R1.4", bore=False),
            cylinder_case("R1.5", bore=True),
        ],
        "notes": [
            "Rational and pi-coefficient forms are authoritative; decimal approximations are display-only.",
            "The canonical periodic-cylinder topology is an oracle proposal, not a statement about SolidCraft's record vocabulary.",
            "Host-specific seam, edge and vertex counts remain unresolved until the independent ImportRecords probe records the installed host behavior.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", type=Path, help="write the derived JSON manifest to this path")
    args = parser.parse_args()
    payload = json.dumps(build_manifest(), indent=2, sort_keys=True) + "\n"
    if args.write:
        args.write.parent.mkdir(parents=True, exist_ok=True)
        args.write.write_text(payload)
    else:
        print(payload, end="")


if __name__ == "__main__":
    main()
