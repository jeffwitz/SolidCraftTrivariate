"""Regression on native audited geometry. CAD history is never modified."""

from fractions import Fraction
import json
import numpy as np
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile
from run import INPUT, ROOT, require


def transform(body):
    out = json.loads(json.dumps(body))
    for p in out["parents"]:
        p["controls"] = [
            [2 * z + 3 * w, 2 * x - 5 * w, 2 * y + 7 * w, w]
            for x, y, z, w in p["controls"]
        ]
    return out


def ratios(p):
    scale = p["controls"][0][3]
    return [[Fraction(x, scale) for x in h] for h in p["controls"]]


def check_cavities(source, result):
    # Independent clamped-face check. Infer ancestry from the consumed
    # incidences rather than parsing the constructor's diagnostic messages.
    old = {p["id"]: p for p in source["parents"]}
    new = {p["id"]: p for p in result["parents"]}

    def net(p):
        return np.asarray(p["controls"], dtype=object).reshape(*p["shape"], 4)

    def equal(a, b):
        return np.array_equal(a * b.flat[3], b * a.flat[3])

    checked = set()
    for link in source["interfaces"]:
        left, right = link["first"], link["second"]
        if right["upper"]:
            left, right = right, left
        a, b = left["parent"], right["parent"]
        k = left["axis"]
        if b in new or a not in new or new[a] == old[a]:
            continue
        x, y, z = [np.moveaxis(net(p), k, 0) for p in (old[a], old[b], new[a])]
        if len(z) != len(x) + len(y) - 1 or x.shape[1:] != y.shape[1:]:
            continue
        if not equal(x[-1], y[0]) or not equal(x[0], z[0]) or not equal(y[-1], z[-1]):
            continue
        for src, part in [(x, z[: len(x)]), (y, z[-len(y) :])]:
            for i in [1, 2]:
                for end in [0, -1]:
                    if not equal(src.take(end, i), part.take(end, i)):
                        raise ValueError("cavity exterior changed")
        if equal(x[-1], z[len(x) - 1]):
            raise ValueError("stationary seam")
        checked.add(b)
    if checked != old.keys() - new.keys():
        raise ValueError("missing cavity witness")


def replay(executable):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "feature.json"
        with ZipFile(ROOT / "docs/results/opening-bevel-fit/inputs.zip") as archive:
            path.write_bytes(archive.read("feature.json"))
        source = json.loads(require(path, INPUT))["body"]

        def run(body):
            path.write_text(json.dumps({"body": body}))
            data = subprocess.run(
                [executable, path, "100", "1024"], capture_output=True, check=True
            )
            result = json.loads(data.stdout)["body"]
            if len(result["parents"]) >= len(body["parents"]):
                raise ValueError("no parent merged")
            if len(body["parents"]) - len(result["parents"]) != len(
                body["interfaces"]
            ) - len(result["interfaces"]):
                raise ValueError("unexpected topology")

            def lineage(b):
                return [
                    {k: v for k, v in f.items() if k != "region"}
                    for f in b["boundary_regions"]
                ]

            if lineage(result) != lineage(body):
                raise ValueError("changed design lineage")
            check_cavities(body, result)
            return result, data.stderr

        a, t = run(source)
        b, u = run(transform(source))
        expected = transform(a)
        if t != u:
            raise ValueError("different selections")
        for p, q in zip(expected.pop("parents"), b.pop("parents"), strict=True):
            if ratios(p) != ratios(q):
                raise ValueError("different homogeneous nets")
            del p["controls"], q["controls"]
            if p != q:
                raise ValueError("different knots or ids")
        if expected != b:
            raise ValueError("different incidence or provenance")
        print(t.decode(), end="")
        print("transformed replay verified")


if __name__ == "__main__":
    replay(Path(sys.argv[1]).resolve())
