"""Replay the frozen native-column study. Exit nonzero on any missed gate."""

from pathlib import Path
import hashlib
import csv
import json
import math
import numpy as np
from native import require
from audit import inspect_case
from controls import check
from elasticity import solve
from probes import compare

REF = (
    Path(__file__).resolve().parents[3] / "docs/results/native-column-traces/references"
)
HASHES = {
    "diameter": (
        "231574c9cc293fa53edc828f6f594ad7cc55c720c6fe332b9b66ea9a83d38501",
        "d50eb72e585c33f0b2182c7e2e66d0e579b731de531a571aa05cb1bf0d630c09",
    ),
    "chord": (
        "23b9b0799dac5c8eabfe320fd784721bfe4711bf521c0b2c950c3f0ea12d1667",
        "75679483bf403e8408bd6b3c4ac8b01210b7cf77f271c6819681c6d483590ffd",
    ),
}
FROZEN = "39b649aee70e59b1552254c6b90439cc3bce8170b0eb385824ca5a4394b4863f"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def corpus(root):
    paths = sorted(root.glob("*.body.json"))
    manifest = "".join(f"{digest(p.read_bytes())}  {p.name}\n" for p in paths)
    require(digest(manifest.encode()) == FROZEN, "unfrozen input")
    return {
        p.name.removesuffix(".body.json"): json.loads(p.read_bytes()) for p in paths
    }


def reference(root, k):
    step = (
        (root / (k + ".host.step"))
        .read_bytes()
        .replace((k + ".host").encode(), k.encode())
    )
    fem = (REF / (k + "-fem-probe-0.85.json")).read_bytes()
    require((digest(step), digest(fem)) == HASHES[k], "different STEP or FEM data")
    return json.loads(fem)


def theory(root, k):
    base, pad, tool = [
        x["params"] for x in json.loads((root / (k + ".commands.json")).read_text())
    ]
    a, c, h = pad["corner"]
    length, w = pad["length"], pad["width"]
    x, y, _ = tool["base"]
    r = tool["radius"]
    delta = a - x
    s = math.sqrt(r * r - delta * delta)
    cap = r * r * math.acos(delta / r) - delta * s
    top = length * w - cap
    mx = length * w * (a + length / 2) - x * cap - 2 * s**3 / 3
    my = length * w * (c + w / 2) - y * cap
    vol = h * (base["length"] * base["width"] - math.pi * r * r) + pad["height"] * top
    return vol, np.array([0, 0, -top, -my, mx, 0])


def save(path, rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def loaded(root, k, body, local=False):
    ref = reference(root, k)
    runs = []
    for n, order in [(2, 8), (3, 8), (4, 8), (4, 12)]:
        row, context, u = solve(body, n, order, theory(root, k), local)
        print(k, n, order, row["work"], flush=True)
        if (n, order) == (4, 8):
            errors = compare(context, u, ref)
        checks = row.pop("checks")
        stats = row.pop("stats")
        runs.append(dict(case=k, **row, **stats, **checks))
        del context, u
    q, r, s, t = [run["work"] for run in runs]
    gates = []

    def gate(key, value, limit):
        gates.append(
            dict(
                case=k, gate=key, error=value, limit=limit, passed=bool(value <= limit)
            )
        )

    for key in checks:
        gate(
            key, max(a[key] for a in runs), 1e-8 if key in ("rigid", "energy") else 1e-6
        )
    gate("work", abs(s / ref["work"] - 1), 0.02)
    gate("refinement", abs(r / s - 1), 0.01)
    gate("quadrature", abs(s / t - 1), 0.001)
    for group in errors:
        name = group.pop("group")
        for key, value in group.items():
            gate(name + "." + key, value, 0.02 if key == "displacement" else 0.1)
    return runs, gates


def run(root, out, local=False):
    inputs = corpus(root)
    check(inputs["diameter"])
    out.mkdir(parents=True)
    if not local:
        records = []
        for name, body in inputs.items():
            records.append(inspect_case(name, body))
        save(out / "traces.csv", records)
    results = []
    gates = []
    for k in HASHES:
        rows, checks = loaded(root, k, inputs[k], local)
        results.extend(rows)
        gates.extend(checks)
        save(out / "mechanics.csv", results)
        save(out / "gates.csv", gates)
    missed = [r for r in gates if not r["passed"]]
    if local and not all(row["proper"] for row in results):
        print("Failed locality gate: entire coarse grid marked", flush=True)
        missed.append("proper subset")
    if missed:
        raise SystemExit(f"Missed gates: {missed}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--local", action="store_true")
    run(**vars(parser.parse_args()))
