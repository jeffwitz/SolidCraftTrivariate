"""Frozen C5-U full and partial platen solves. No pressure in the travel RHS."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
from time import perf_counter
import numpy as np
from elastic import assemble
from space import load, Space, face, ROOT
from imposed import prescribed, adapted, equilibrate, observe

RESULTS = ROOT / "docs/results"


def checked(path, digest):
    p = RESULTS / path
    if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
        raise ValueError(f"wrong input {p}")
    return p


def target():
    return json.loads(
        checked(
            "dirichlet-crossing/platen-fem.json",
            "52a5df5ebd227c6e16ea83b57b8b22125f816fa364ea59098b0631a648bb56cc",
        ).read_text()
    )


def select(mesh, local):
    half = (mesh.x[:, 0].min() + mesh.x[:, 0].max()) / 2
    for e, tags in enumerate(mesh.tags):
        for side, tag in tags.items():
            if tag == "top":
                net = face(mesh.nets[e], side)
                if not local or np.all(net[..., 0] <= half * net[..., 3]):
                    yield e, side


def setup(local):
    mesh = load()
    patch = tuple(select(mesh, local))
    levels = np.load(
        checked(
            "recipe-turn-thb/Tq6.npz",
            "820e6e81479b606f65c1c3889b32220446a62e2edd738b941a2fbe3be5a51e01",
        )
    )["levels"]
    if local:
        levels = np.zeros_like(levels)
    s = Space(adapted(mesh, patch), levels)
    if s.nfree > 450000:
        raise ValueError("DOF budget")
    return s, patch


def record(root, name, s, patch, u, result, d, q):
    result["trace"] = observe(s, u, set(patch), d, q + 1)
    result["order"] = q
    result["target_mm"] = d
    result["peak_KiB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if result["peak_KiB"] > 15 * 1024**2:
        raise ValueError("memory limit")
    np.savez_compressed(
        root / (name + ".npz"),
        u=u,
        levels=s.levels,
        faces=np.array([(e, *side) for e, side in patch], dtype=int),
    )
    (root / (name + ".json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(name, result, flush=True)


def run(root, case):
    q = 6 if case == "U6" else 4
    start = perf_counter()
    root.mkdir(exist_ok=True, parents=True)
    s, patch = setup(case == "local")
    d = target()["d"]
    lift, mask = prescribed(s, patch, {2: d})
    print("faces", len(patch), "prescribed", mask.sum(), "spans", s.spans, flush=True)
    k, f, info = assemble(s, q)
    info["prep_assembly_s"] = perf_counter() - start
    print("assembled", info, flush=True)
    for tag in [case, "P4"] if case == "U4" else [case]:
        before = perf_counter()
        if tag == "P4":
            inputs = f, np.zeros_like(lift), np.zeros_like(mask)
        else:
            inputs = np.zeros_like(f), lift, mask
        u, sol = equilibrate(k, s, *inputs)
        sol["solve_s"] = perf_counter() - before
        record(root, tag, s, patch, u, info | sol, d, q)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["U4", "U6", "local"])
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    run(args.root, args.case)
