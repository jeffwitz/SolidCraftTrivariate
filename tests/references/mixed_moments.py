"""Frozen mechanical and moment comparisons. Called directly or by mixed_sweep."""

import argparse
import json
from math import comb
from pathlib import Path
import sys
import tempfile
import zipfile

import numpy as np
from mixed_physical import extract, grids, integrate, mech, probes, read, solve
from mixed_sections import bounds
import physical_grid as pg

ARCHIVE = (
    Path(__file__).resolve().parents[2] / "docs/results/crossed-localization/inputs.zip"
)
ROUTES = ("direct", "compatible", "partial")


def raw_moments(m, f):
    """Gauss in the actual volumes. No section or rail formula in this control."""
    n = f["n"]
    out = np.zeros((np.prod(n), 125))
    t = np.arange(4) / 3

    def b(i, j):
        return comb(i, j) * t**j * (1 - t) ** (i - j)

    rule = [pg.gauss(1, 6)] * 3
    lo = np.array(bounds(m)[0], float)
    for net in m["raw"]:
        # A triangular Bernstein column at (s, s*t) is B_i^3(s) B_j^i(t).
        # Evaluate the cubic tensor pullback at its 4^3 Lagrange sites.
        h = net.copy()
        h[:, :3] *= h[:, 3:]
        col = []
        for i in range(4):
            p = i if len(h) == 40 else 3
            col.extend(
                np.einsum("a,b,c->abc", b(3, i), b(p, j), b(3, k))
                for j in range(p + 1)
                for k in range(4)
            )
        v = np.reshape(col, (len(h), 64)).T @ h
        x, w = pg.evaluate_rule(
            dict(field_weights=v[:, 3]),
            np.array([3] * 3),
            v[:, :3] / v[:, 3:],
            rule,
            None,
        )
        y = (x - lo) / f["h"]
        idx = np.clip(y.astype(int), 0, n - 1)
        p = (y - idx)[:, :, None] ** np.arange(5)
        a = np.einsum("ti,tj,tk,t->tijk", *p.transpose(1, 0, 2), w)
        np.add.at(out, np.ravel_multi_index(idx.T, n), a.reshape(-1, 125))
    return out


def relative(a, b):
    return float(np.linalg.norm(np.asarray(a) - b) / np.linalg.norm(a))


def check(v, limit):
    if not v <= limit:
        raise AssertionError((v, limit))
    return float(v)


def diff(ref, q, g):
    f, _, lay = g

    def compare(i):
        return max(
            np.max(abs(a - b)) * scale.prod() / f["h"].prod()
            for a, b, scale in zip(ref[i], q[i], lay["scales"])
        )

    return dict(
        moment=check(compare(0), 1e-10),
        load=check(relative(np.vstack(ref[1]), np.vstack(q[1])), 1e-10),
        area=check(relative(ref[2]["area_mm2"], q[2]["area_mm2"]), 1e-10),
        volume=check(relative(ref[2]["volume_mm3"], q[2]["volume_mm3"]), 1e-10),
    )


def support(g, q):
    f, masks, lay = g
    trans, sites = mech.transform(f, masks, lay)
    ratio, loads = mech.support(f, *q[:2], trans, lay["scales"])
    ext = mech.constraints(sites, ratio, loads, 0.001).tocsr()
    ext.sort_indices()
    return sites, ratio >= 0.001, ext.indices, ext.indptr


def compare(models, job, mechanics, control):
    xyz = probes(models[0])
    result = dict(
        elements=[m["count"] for m in models], partial_joins=models[0]["partial"]
    )
    for local in [False, True]:
        g = grids(models[0], 9, local)
        data = {}
        for route, m in zip(ROUTES, models, strict=True):
            f = grids(m, 9, local)[0]
            for k in f:
                np.testing.assert_array_equal(f[k], g[0][k])
            q = integrate(m, g)
            item = q[2].copy()
            if route == "direct":
                base = q
            item.update(diff(base, q, g))
            if control:
                item["no_shortcut"] = diff(q, integrate(m, g, False), g)
            if mechanics:
                s = solve(g, q, job)
                sites = support(g, q)
                u, tensor = mech.evaluator(s)(xyz, job["material"])
                if route == "direct":
                    first, ref_sites, tu, stress = s, sites, u, tensor
                for a, b in zip(sites, ref_sites):
                    np.testing.assert_array_equal(a, b)
                if s["free_dofs"] != first["free_dofs"]:
                    raise ValueError("space changed")
                item.update(
                    dofs=s["free_dofs"],
                    energy=s["strain_energy_n_mm"],
                    energy_difference=check(
                        relative(first["strain_energy_n_mm"], s["strain_energy_n_mm"]),
                        1e-8,
                    ),
                    coefficients=check(
                        relative(first["coefficients"], np.array(s["coefficients"])),
                        1e-8,
                    ),
                    displacement=check(relative(tu, u), 1e-8),
                    stress=check(relative(stress, tensor), 1e-8),
                    probes=len(xyz),
                    residual=s["relative_residual"],
                    balance=check(
                        relative(
                            s["applied_force_n"], -np.array(s["reaction_force_n"])
                        ),
                        1e-8,
                    ),
                )
            data[route] = item
        result["local" if local else "uniform"] = data
        if not local and control:
            raw = [raw_moments(m, g[0]) for m in models[:2]]
            vol = g[0]["h"].prod()
            result["unsplit_q6"] = dict(
                change=float(abs(raw[0] - raw[1]).max() / vol),
                volume_change=float(abs(raw[0][:, 0] - raw[1][:, 0]).max() / vol),
                error=[float(abs(x - base[0][0]).max() / vol) for x in raw],
                total_error=[
                    float(abs(x[:, 0].sum() / models[0]["volume"] - 1)) for x in raw
                ],
            )
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kernel", type=Path)
    parser.add_argument("--batch", action="store_true")
    a = parser.parse_args()
    with zipfile.ZipFile(ARCHIVE) as z:
        job = json.loads(z.read("job.json"))
        doc = json.loads(z.read("feature.json"))
    if a.kernel:
        doc.pop("body", None)
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "history.json"
            for label in ("rounded", "plain"):
                src.write_text(json.dumps(doc))
                models = [extract(a.kernel, src, r, r != "partial") for r in ROUTES]
                print(
                    json.dumps(
                        {label: compare(models, job, True, True)}, allow_nan=False
                    ),
                    flush=True,
                )
                doc["edits"].pop()
    elif a.batch:
        for line in sys.stdin:
            key, oracle, solve_case = line.split()
            models = [read(sys.stdin) for _ in ROUTES]
            result = compare(models, job, solve_case == "1", False)
            result["ideal_relative_error"] = relative(
                float(oracle), result["uniform"]["partial"]["volume_mm3"]
            )
            if not key.startswith("circle-"):
                check(result["ideal_relative_error"], 1e-10)
            print(json.dumps({key: result}, allow_nan=False), flush=True)
    else:
        parser.error("specify --kernel or --batch")


if __name__ == "__main__":
    main()
