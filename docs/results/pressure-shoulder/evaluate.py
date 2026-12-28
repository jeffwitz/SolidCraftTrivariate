"""Directional controls, then one conditional transfer to the original plate."""

import itertools
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from axis import reference
from controls import CASES


def solve(solver, out, path, mode, plate=False):
    args = [solver, "--faces", "feature-1", "feature-3", "1"]
    args += ["--resolve-load"] if mode == "baseline" else ["--grade", mode]
    if plate:
        args += ["--vtu", str(out / "plate.vtu")]
    for p in json.loads(path.read_text())["parents"]:
        c = np.asarray(p["controls"], float)
        a, b = c[[0, -1], 2] / c[[0, -1], 3]
        for u, v, w in itertools.product((0.25, 0.75), (0.25, 0.75), (0.35, 0.8)):
            args.extend(["--at", p["id"], str(u), str(v), str(a + w * (b - a))])
    run = subprocess.run([*args, "4", path], text=True, capture_output=True)
    (out / f"{mode}.log").write_text(run.stdout + run.stderr)
    if run.returncode:
        raise RuntimeError(run.stderr[-500:])
    lines = (run.stdout + run.stderr).splitlines()
    force = next(s for s in lines if s.startswith("force_N ")).split()
    data = next(s for s in lines if s.startswith(str(path) + " ")).rsplit(" ", 8)[1:]
    probes = [
        json.loads("[" + s[7:].replace("] [", "],[") + "]")
        for s in lines
        if s.startswith("sample ")
    ]
    P, U, _ = map(np.asarray, zip(*probes))
    energy = float(data[1]) / 2
    np.savez_compressed(out / f"{mode}.npz", P=P, U=U, energy=energy)
    return P, (energy, U), int(data[0]), float(force[1]), float(force[-1])


def compare(label, result, ref):
    e, u = result
    E, U = ref
    errors = 100 * abs(e / E - 1), 100 * np.linalg.norm(u - U) / np.linalg.norm(U)
    print(label, f"{e:.12g}", *(f"{x:.6f}" for x in errors), flush=True)
    return max(errors) <= 0.5 and np.isfinite(errors).all()


def controls(solver, root):
    ok = True
    for name, (_, b, r, _, _) in CASES.items():
        out = root / name
        for mode in (
            ["baseline", "planar", "height", "both"]
            if name == "first"
            else ["baseline", "both"]
        ):
            P, res, dofs, F, imb = solve(solver, out, out / "native.body.json", mode)
            if mode == "baseline":
                points = P
                fine = reference(out, 32, P)
                ok &= compare(name + " Q16", reference(out, 16, P), fine)
                compare(name + " Q32", fine, fine)
            assert len(P) == 64 and np.allclose(points, P, atol=1e-10, rtol=0)
            ok &= abs(F / (np.pi * (r * r - b * b)) + 1) <= 1e-8 and 0 <= imb <= 1e-8
            passed = compare(f"{name} {mode} {dofs} {F:.12g} {imb:.4g}", res, fine)
            if mode == "both":
                ok &= passed
    return ok


if __name__ == "__main__":
    if not controls(sys.argv[1], Path(sys.argv[2])):
        sys.exit("control gate failed")
