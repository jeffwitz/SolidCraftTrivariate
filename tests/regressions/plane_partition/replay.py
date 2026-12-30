#!/usr/bin/env python3
"""Exercise the ordered placed-column adapter on exported CAD histories.

The optional regression suite requires the public-replay Python environment,
the independent OCCT checker, solidcraft-cli and two Rust examples. A refused
case is never counted as a constructed specimen. Serial work, in a new directory.
"""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
import json
from math import acos, fsum, pi, sqrt
from pathlib import Path
import subprocess
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import BSpline
from drawing import BENCH, export, transform
from designs import compare, contact_certificate, read

HERE = Path(__file__).resolve().parent
OLD = BENCH / "refused"
# The first six entries correspond exactly to the supplied public archive.
CASES = [
    HERE / "flange_eight_holes.json",
    HERE / "rod_tangent.json",
    *(
        OLD / f"{name}.json"
        for name in (
            "rod_three_eyes",
            "rod_web_from_minus_10",
            "tube_on_plate",
            "lever_tangent_top",
        )
    ),
]
WITNESSES = {"rod_tangent", "lever_tangent_top"}


@lru_cache(maxsize=256)
def quad(knots, d, n):
    t = np.array(knots)
    v, w = leggauss(n)
    a, b = t[:-1], t[1:]
    valid = (b - a) > 0.0
    m = (a + b)[valid, None] / 2
    k = (b - a)[valid, None] / 2
    points = (m + k * v).flatten()
    basis = BSpline(t, np.eye(len(t) - 1 - d), d)
    return (k * w).flatten(), basis(points), basis(points, 1)


def integral(p, n):
    # Evaluate the saved trivariate controls, not the exported facets.
    bases = [
        quad(tuple(a / b for a, b in t), d, 2 if k == 2 and d == 1 else n)
        for k, (t, d) in enumerate(zip(p["knots"], p["degrees"]))
    ]
    w, _, _ = zip(*bases)
    net = np.asarray(p["controls"], float).reshape(*p["shape"], 4)

    def val(der):
        return np.einsum(
            "ip,jq,kr,pqrs->ijks",
            *(a[1 + int(i == der)] for i, a in enumerate(bases)),
            net,
            optimize=True,
        )

    b = val(-1)
    xyz = b[..., :3] / b[..., 3:]

    def gradient(d):
        ab = val(d)
        return (ab[..., :3] - xyz * ab[..., 3:]) / b[..., 3:]

    det = np.linalg.det(np.stack([gradient(i) for i in range(3)], axis=-1))
    if np.min(det) <= 0 or not np.isfinite(det).all():
        raise ValueError("nonpositive sampled determinant")
    return np.einsum("ijk,i,j,k->", det, *w, optimize=True)


def review(path, tools):
    inputs = path / "source.json"
    result = path / "source"
    result.mkdir()
    out = result / "placed"
    p = subprocess.run(
        [tools.bin / "wide_columns", inputs, out, "--oriented"],
        capture_output=True,
        text=True,
        timeout=420,
    )
    if p.returncode:
        # A panic, signal, time-out or missing tool is a test failure.
        if (
            p.returncode != 1
            or not p.stderr.strip().startswith("Error: ")
            or any(result.iterdir())
        ):
            raise RuntimeError(p.stderr[-500:])
        return {"status": "refused", "reason": p.stderr.strip()}
    body_path = result / "placed.body.json"
    v = subprocess.run(
        [tools.bin / "audit_column_faces", body_path],
        check=True,
        text=True,
        capture_output=True,
        timeout=240,
    )
    view = json.loads(v.stdout)
    if view["cells"] * 6 != view["exterior_faces"] + 2 * view["paired_faces"]:
        raise ValueError("invalid derived incidence")
    contacts = result / "placed.contacts.txt"
    if contacts.stat().st_size:
        bound = contact_certificate(result)
        (result / "placed.timeline.json").write_bytes(inputs.read_bytes())
    else:
        bound = None
        contacts.unlink()
    material = compare(tools.material, path, "source")
    data = read(body_path)
    v10, v18 = [fsum(integral(x, n) for x in data["parents"]) for n in (10, 18)]
    ref = read(path / "source.summary.json")["volume_mm3"]
    if (
        abs(v18 - ref) > ref * 1e-6
        or abs(v18 - v10) > ref * 1e-9
        or abs(v18 - material["host"]) > ref * 1e-8
    ):
        raise ValueError(f"unresolved volume {v10}, {v18} vs {ref}")

    def partial(region):
        return any([Fraction(*x) for x in r] != [0, 1] for r in region["domain"])

    split = sum(partial(i["first"]) or partial(i["second"]) for i in data["interfaces"])
    return dict(
        status="bounded" if bound else "exact",
        contacts=bound,
        volume_mm3=v18,
        quadrature_mm3=v18 - v10,
        relative=v18 / ref - 1,
        materials=material,
        parents=len(data["parents"]),
        interfaces=len(data["interfaces"]),
        partial_interfaces=split,
        whole_faces=view,
    )


def check_hidden_endpoints(args, poses):
    """Changing the hidden end of a tool may change lineage, never material."""
    name = "rod_web_from_0"
    src = OLD / f"{name}.json"
    records = {}
    for pose in poses:
        angle = pose[0]
        key = f"{name}_{angle}"
        other = args.out / f"rod_web_from_minus_10_{angle}"
        path = args.out / key
        volume = export(key, path, transform(read(src), *pose))
        row = review(path, args)
        if row["status"] not in {"bounded", "exact"}:
            raise ValueError(f"{key} refused")
        placed = "source/placed.body.json"
        a, b = read(path / placed), read(other / placed)
        if any(a[f] != b[f] for f in ("parents", "interfaces")):
            raise ValueError(f"hidden endpoint affects the partition of {key}")
        if abs(volume / read(other / "source.summary.json")["volume_mm3"] - 1) > 1e-8:
            raise ValueError("the two CAD drawings no longer agree")
        # Preserve the compact construction where the earlier layout succeeded.
        if not angle and len(a["parents"]) > 9:
            raise ValueError("a compact simply connected region was subdivided")
        records[key] = row
        print(key, "same trivariates and interfaces", row["parents"], flush=True)
    (args.out / "aliases.json").write_text(
        json.dumps(records, allow_nan=False, indent=2) + "\n"
    )


def check_crossing_step(args, poses):
    src = HERE.parent / "placed_cells" / "09_plate_step_crosses_hole.export.json"
    segment = 49 * acos(3 / 7) - 3 * sqrt(40)
    expected = 80 * 50 * 10 - 490 * pi - (37 * 50 - segment) * 4
    for pose in poses:
        name = f"step_and_hole_{pose[0]}"
        path = args.out / name
        actual = export(name, path, transform(read(src), *pose))
        if abs(actual / (expected * pose[-1] ** 3) - 1) > 1e-8:
            raise ValueError(
                "the exported hole and step differ from the analytic section"
            )
        row = review(path, args)
        if row["status"] != "bounded" or row["contacts"]["count"] != 2:
            raise ValueError(f"{name} lost its two contacts")
        (path / "summary.json").write_text(json.dumps(row, indent=2, allow_nan=False))
        print(name, row["status"], row["relative"], flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("bin", type=Path, help="Cargo release/examples directory")
    parser.add_argument(
        "material", type=Path, help="OCCT material checker from the public replay"
    )
    parser.add_argument(
        "--invariance",
        action="store_true",
        help="also move, scale and turn each input by 90 degrees",
    )
    parser.add_argument(
        "--aliases",
        action="store_true",
        help="separately check a formerly successful hidden endpoint variant",
    )
    args = parser.parse_args()
    args.bin = args.bin.resolve()
    args.material = args.material.resolve()
    args.out.mkdir()
    errors = []
    rows = {}
    poses = [(0, 0, 0, 1.0), (17, 0, 0, 1.0)]
    if args.invariance:
        poses.append((90, 17, -23, 2.0))
    for src in CASES:
        ref = None
        for pose in poses:
            angle, _, _, scale = pose
            key = f"{src.stem}_{angle}"
            path = args.out / key
            try:
                volume = export(key, path, transform(read(src), *pose))
                if ref is None:
                    ref = volume
                if not ref > 0 or abs(volume / (ref * scale**3) - 1) > 1e-6:
                    raise ValueError("drawing changed with transformation")
                row = review(path, args)
                row["original_mm3"] = volume
                if row["status"] == "refused" and src.stem not in WITNESSES:
                    errors.append(key)
            except Exception as e:
                row = dict(status="error", reason=repr(e))
                errors.append(key)
            print(
                key, row["status"], row.get("reason", row.get("relative")), flush=True
            )
            rows[key] = row
            (args.out / "results.json").write_text(
                json.dumps(rows, allow_nan=False, indent=2) + "\n"
            )
    print(
        sum(r["status"] in {"exact", "bounded"} for r in rows.values()),
        "built of",
        len(rows),
        flush=True,
    )
    if errors:
        sys.exit(f"unexpected results: {errors}")
    if args.aliases:
        check_hidden_endpoints(args, poses)
        check_crossing_step(args, poses)


if __name__ == "__main__":
    main()
