"""Development replay. Read only histories for construction and STEP for verification."""

import argparse
import csv
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import sys


def recipe(history, translate):
    features = history["features"]
    if any(
        "profile" not in f or "z" not in f or f["effect"] not in ("new", "add", "cut")
        for f in features
    ):
        return None
    if history["sketch_layers_v2"]:
        return history["sketch_layers_v2"]
    # Allow the supplied translator to encode the raised intervals, then
    # restore the stock's actual height before the kernel sees the recipe.
    bottom, top = features[0]["z"]
    maximum = max(f["z"][1] for f in features)
    if maximum <= top:
        raise ValueError("untranslated history")
    stock = dict(features[0], z=[bottom, maximum])
    result, why = translate(dict(history, features=[stock, *features[1:]]))
    if why:
        raise ValueError(why)
    result["height_mm"] = top - bottom
    return result


def moved(data):
    other = deepcopy(data)
    other["height_mm"] *= 2
    for loop in [other["outer"], *other["operations"]]:
        if "z_interval_mm" in loop:
            loop["z_interval_mm"] = [2 * v for v in loop["z_interval_mm"]]
        for p in loop.get("vertices", []):
            p[:] = [17 - 2 * p[1], 2 * p[0] - 13]
        for edge in loop.get("nurbs_entities", []):
            for p in edge["controls"]:
                x, y, w = p
                p[:] = [17 * w - 2 * y, 2 * x - 13 * w, w]
    return other


def compare(refpath, step, history, result, transformed=False):
    import FreeCAD as fc
    import Part

    reference = Part.Shape()
    reference.read(str(refpath))
    native = Part.Shape()
    native.read(str(step))
    origin, x, y, n = [
        fc.Vector(*history["frame"][key]) for key in ("origin", "x", "y", "normal")
    ]
    o = origin + n * history["features"][0]["z"][0]
    if transformed:
        o = o + x * 6.5 + y * 8.5
        x, y, n = y * (-0.5), x * 0.5, n * 0.5
    native = native.transformGeometry(
        fc.Matrix(x.x, y.x, n.x, o.x, x.y, y.y, n.y, o.y, x.z, y.z, n.z, o.z)
    )
    for s in (native, reference):
        if not s.isValid() or len(s.Solids) != 1:
            raise ValueError("invalid or multiple solids")
    a, b = native.Solids[0], reference.Solids[0]
    missing, extra = abs(b.cut(a).Volume), abs(a.cut(b).Volume)
    quadrature = float(result.stdout.splitlines()[0]) / (8 if transformed else 1)
    if (
        missing
        or extra
        or not all(abs(v / b.Volume - 1) < 1e-6 for v in [a.Volume, quadrature])
    ):
        raise ValueError(
            f"material mismatch {quadrature} {a.Volume} {b.Volume} {missing} {extra}"
        )
    return dict(
        quadrature=quadrature,
        native=a.Volume,
        reference=b.Volume,
        missing=missing,
        extra=extra,
    )


def run(corpus, exe, out):
    source = corpus / "scripts/parts.py"
    if (
        hashlib.sha256(source.read_bytes()).hexdigest()
        != "23e1cf4aa2e1db635775912f13de1e000d1a289c5b90dde5dd7e2f99d580c3e0"
    ):
        raise ValueError("expected the original development corpus translator")
    translate = runpy.run_path(str(source))["layers_v2"]
    out.mkdir(parents=True)
    rows = []
    for f in sorted((corpus / "recipes").glob("*.json")):
        d = json.loads(f.read_text())
        data = recipe(d, translate)
        if data is None:
            continue
        name = f.stem
        path = out / f"{name}.json"
        path.write_text(json.dumps(data))

        def build(path, stem):
            return subprocess.run(
                [exe, path, out / stem], text=True, capture_output=True
            )

        result = build(path, name)
        row = dict(part=name, status="refused", detail=result.stderr.strip())
        if result.returncode not in (0, 1) or (
            result.returncode and not result.stderr.startswith("Error: ")
        ):
            raise RuntimeError(result.stderr)
        if result.returncode == 0:
            try:
                row.update(
                    compare(
                        corpus / "step" / (name + ".step"),
                        out / (name + ".step"),
                        d,
                        result,
                    )
                )
                row.update(
                    status="complete", detail=" / ".join(result.stdout.splitlines()[1:])
                )
            except Exception as e:
                row.update(status="wrong", detail=str(e))
        copy = out / f"{name}.moved.json"
        copy.write_text(json.dumps(moved(data)))
        placed = build(copy, name + ".moved")
        if placed.returncode != result.returncode:
            row.update(status="wrong", detail=f"changed under motion: {placed.stderr}")
        elif not placed.returncode:
            try:
                compare(
                    corpus / "step" / (name + ".step"),
                    out / (name + ".moved.step"),
                    d,
                    placed,
                    True,
                )
            except Exception as e:
                row.update(status="wrong", detail=f"moved: {e}")
        if len(data["operations"]) > 1:
            swap = out / f"{name}.reverse.json"
            swap.write_text(json.dumps(dict(data, operations=data["operations"][::-1])))
            other = build(swap, name + ".reverse")
            if other.returncode != result.returncode or (
                not result.returncode
                and (out / f"{name}.body.json").read_bytes()
                != (out / f"{name}.reverse.body.json").read_bytes()
            ):
                row.update(status="wrong", detail="changed under reordering")
        print(name, row["status"], row["detail"][:100], flush=True)
        rows.append(row)
    with (out / "columns.csv").open("w") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=[
                "part",
                "status",
                "quadrature",
                "native",
                "reference",
                "missing",
                "extra",
                "detail",
            ],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    if (
        len(rows) != 22
        or any(r["status"] == "wrong" for r in rows)
        or any(r["part"] != "side_opening" and r["status"] != "complete" for r in rows)
    ):
        raise SystemExit("incomplete or incorrect development replay")


if __name__ == "__main__":
    sys.path.insert(0, sys.prefix + "/lib")
    # FreeCAD initializes its own __main__ namespace. Keep the replay in a module.
    import check_layered_columns as replay

    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["corpus", "exe", "out"]:
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    replay.run(args.corpus, args.exe.resolve(), args.out)
