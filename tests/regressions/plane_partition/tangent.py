#!/usr/bin/env python3
"""Check an offline height transition against the original and a second CAD replay.

The adjusted comparison is a separate oracle drawing. The published drawing
and its sketch constraints remain intact.
"""

from argparse import ArgumentParser
import csv
from fractions import Fraction
import json
from math import fsum, sqrt
from pathlib import Path
import subprocess

from replay import integral, read, export, CASES, WITNESSES, transform


def swept_operand_bound(data, corners):
    """Cover both directions of the material change in exact history arithmetic.

    Replacing one endpoint sweeps one triangle. For each edge move its two
    endpoints in sequence. A point outside both triangles retains the same
    winding, even if a temporary polygon is not simple. Extrusion multiplies
    the area bound by its height. Joining and subtracting unchanged operands
    cannot create further differences. This compares the two *recipes*,
    independently of CAD tolerances and the block construction.
    """

    def triangle(a, b, c):
        return abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / 2

    sketches, used = {}, set()
    total = Fraction()
    for command in data["script"]["commands"]:
        feature = command["params"]["feature"]
        if feature.get("suppressed", False):
            raise ValueError("unexpected suppressed definition")
        if feature["type"] == "sketch":
            sketches[feature["id"]] = feature
            continue
        if feature["type"] not in ("extrude", "cylinder") or feature[
            "operation"
        ] not in ("join", "new_body", "cut"):
            raise ValueError("operand outside the explicit extrusion oracle")
        if feature["type"] == "cylinder":
            continue
        f = sketches[feature["sketch"]]
        sk = f["sketch"]
        active = [c for c in sk["curves"] if not c.get("construction", False)]
        if not active or not all(c["type"] == "line" for c in active):
            continue
        plane = f["plane"]
        extent = feature["extent"]
        if (
            plane.get("base", plane) != {"name": "XY", "type": "origin"}
            or feature["profiles"] != {"type": "all"}
            or extent.get("convention") != "total_distance"
            or extent.get("direction") != "positive"
        ):
            raise ValueError("cannot bound this extrusion")
        h = Fraction(str(extent["distance"]))
        if h <= 0:
            raise ValueError("nonpositive height")
        for edge in active:
            a, b = [
                tuple(Fraction(str(v)) for v in sk["points"][edge[k]]["pos"])
                for k in ("a", "b")
            ]
            ka, kb = ((f["id"], edge[end]) for end in ("a", "b"))
            ap, bp = corners.get(ka, a), corners.get(kb, b)
            used.update([ka, kb])
            total += h * (triangle(a, b, ap) + triangle(ap, b, bp))
    if not set(corners) <= used:
        raise ValueError("unaccounted endpoint in the swept region")
    return total


def moved_operand(path, design, changes):
    """Apply the reported endpoints once to unique authored straight corners."""
    data = read(design / "source.json")
    vertices = {}
    sketches = {}
    for step in data["script"]["commands"]:
        f = step["params"]["feature"]
        if f["type"] == "sketch":
            sketches[f["id"]] = f["sketch"]
        if f["type"] != "extrude":
            continue
        sk = sketches[f["sketch"]]
        active = [c for c in sk["curves"] if not c.get("construction", False)]
        if not active or not all(c["type"] == "line" for c in active):
            continue
        # Co-located vertices of two independent webs are different DOFs.
        # Require both incident curve identities as well as the old position.
        prefix = f"feature-{f['id']}/sketch-{f['sketch']}/"
        for k in {e[j] for e in active for j in ("a", "b")}:
            incident = frozenset(
                prefix + e["id"] for e in active if k in (e["a"], e["b"])
            )
            point = sk["points"][k]
            pos = tuple(Fraction(str(v)) for v in point["pos"])
            address = incident, pos
            if len(incident) != 2 or address in vertices:
                raise ValueError("ambiguous point in oracle sketch")
            vertices[address] = point, sk, (f["sketch"], k)
    corners = {}
    maximum = Fraction(0)
    for row in changes:
        x, y, a, b = [Fraction(row[v]) for v in ("x", "y", "X", "Y")]
        local2 = Fraction(row["local_mm2"])
        shift2 = (a - x) ** 2 + (b - y) ** 2
        if local2 <= 0 or shift2 * 10**12 > local2:
            raise ValueError("outside the sketch endpoint budget")
        names = frozenset((row["previous"], row["next"]))
        point, sketch, key = vertices.pop((names, (x, y)))
        if key in corners:
            raise ValueError("duplicate change of the same authored endpoint")
        corners[key] = a, b
        # Never pass the moved point through another constraint solve.
        sketch["constraints"] = []
        point["pos"] = [float(a), float(b)]
        maximum = max(maximum, shift2)
    oracle = path / "contact-oracle"
    export("contact-oracle", oracle, data)
    return (
        oracle / "source.step",
        sqrt(maximum),
        swept_operand_bound(read(design / "source.json"), corners),
    )


def subtract(material, a, b):
    p = subprocess.run([material, a, b], capture_output=True, text=True, timeout=180)
    if p.returncode:
        return {"error": (p.stderr or p.stdout)[-500:]}
    return json.loads(p.stdout)


def verify(design, path, tools, material):
    source = design / "source.json"
    run = subprocess.run(
        [tools / "audit_tangent_columns", source, path],
        check=True,
        capture_output=True,
        text=True,
        timeout=600,
    )
    body = path / "review.body.json"
    step = path / "review.step"
    with (path / "changes.tsv").open() as f:
        changes = list(csv.DictReader(f, delimiter="\t"))
    face_check = subprocess.run(
        [tools / "audit_column_faces", body],
        check=True,
        text=True,
        capture_output=True,
        timeout=240,
    )
    faces = json.loads(face_check.stdout)
    if 6 * faces["cells"] != faces["exterior_faces"] + 2 * faces["paired_faces"]:
        raise ValueError("incomplete external face table")
    surfaces = read(body)
    low, high = [fsum(integral(p, n) for p in surfaces["parents"]) for n in (10, 18)]
    ref = read(design / "host.json")["bodies"][0]["volume_mm3"]
    if ref <= 0 or abs(high / ref - 1) > 1e-6 or abs(high - low) > 1e-9 * ref:
        raise ValueError(f"unresolved volume {low} {high} vs {ref}")
    raw = subtract(material, design / "source.step", step)
    movement = 0.0
    swept = Fraction()
    aligned = raw
    if changes:
        oracle, movement, swept = moved_operand(path, design, changes)
        aligned = subtract(material, oracle, step)
    summary = dict(
        review=run.stdout.strip(),
        max_movement_mm=movement,
        volume_mm3=high,
        relative=high / ref - 1,
        quadrature_mm3=high - low,
        raw_material=raw,
        adjusted_material=aligned,
        whole_faces=faces,
        operand_sweep_mm3=str(swept),
        isolated=bool((path / "vertices.txt").read_text().strip() != "[]"),
    )
    (path / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    if abs(high - ref) > float(swept) + ref * 1e-8:
        raise ValueError(
            "change in integrated material exceeds the operand sweep and quadrature margin"
        )
    if (
        "error" in aligned
        or max(abs(aligned[k]) for k in ("extra", "missing")) > ref * 1e-9
    ):
        raise ValueError(f"unresolved material {aligned}")
    if abs(aligned["host"] - high) > ref * 1e-8:
        raise ValueError("OCCT and integrated volume disagree")
    return summary


def main():
    parser = ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("tools", type=Path)
    parser.add_argument("material", type=Path)
    parser.add_argument("--invariance", action="store_true")
    args = parser.parse_args()
    args.out.mkdir()
    poses = [(0, 0, 0, 1.0), (17, 0, 0, 1.0)]
    if args.invariance:
        poses.append((90, 17, -23, 2.0))
    for src in CASES:
        if src.stem not in WITNESSES:
            continue
        for pose in poses:
            name = f"{src.stem}_{pose[0]}"
            design = args.out / name
            export(name, design, transform(read(src), *pose))
            result = verify(design, design / "review", args.tools, args.material)
            print(name, result["review"], result["relative"], flush=True)


if __name__ == "__main__":
    main()
