"""Score paired fields. All probe inversions use the original guarded search."""

import json
import sys
from pathlib import Path

import check
import numpy as np
from atlas import boxes, load
from bubbles import af, jet, sites
from check_chord import volume
from distortion import diagnostics
from material_sites.verify import Field, physical
from run import ROOT, require


def site_sampler(cells, tag):
    field = Field(sites())
    rot = field.f["rot"]
    record = np.load(tag + ".npz")
    u = record["u"]
    beta = record["beta"] @ rot.T
    ids = {id(c): i for i, c in enumerate(c for c in cells if not c["rails"])}
    if len(beta) not in (0, len(ids)):
        raise ValueError("incomplete local space")

    def sample(c, t, m):
        x = af.basis(c, t, positions_only=True)
        v, s = physical(field, x, u, m)
        h, g, j = jet(c, t)
        if len(beta) and not c["rails"]:
            y = beta[ids[id(c)]]
            v += h[:, None] * y
            grad = y[:, None] * g[:, None, :]
            nu = m["poisson"]
            mu = m["young_mpa"] / (2 * (1 + nu))
            s += mu * (
                grad
                + grad.transpose(0, 2, 1)
                + 2 * nu / (1 - 2 * nu) * (g @ y)[:, None, None] * np.eye(3)
            )
        return x, v, s, j

    return sample


def moved(cells, sol, sample, mat, links):
    # Post-solve diagnostic on the displaced sheets. Same quadrature as contacts.
    uv = af.grid(*[(np.polynomial.legendre.leggauss(4)[0] + 1) / 2] * 2)
    joins = {tuple(row) for row in sol["joins"]}
    out = {}
    for key, k in links.items():
        left = {}
        right = {}
        for i, c in enumerate(cells):
            if c["native_parent_id"] != key:
                continue
            d = list(map(tuple, c["domain"]))
            lo, hi = d.pop(k)
            if lo == 0.5:
                right[tuple(d)] = i
            if hi == 0.5:
                left[tuple(d)] = i
        if not left or left.keys() != right.keys():
            raise ValueError("unpaired knot")
        mx = 0
        paired = 0
        for rect, i in left.items():
            j = right[rect]
            paired += int((i, k, 1, j, k, 0) in joins or (j, k, 0, i, k, 1) in joins)
            a, b = [
                sample(cells[r], np.insert(uv, k, side, axis=1), mat)[2]
                for r, side in [(i, 1), (j, 0)]
            ]
            mx = max(mx, np.linalg.norm(a - b, axis=(1, 2)).max())
        out[key] = dict(fragments=len(left), matched=paired, max_jump=mx)
    return out


def measure(name, q, ref, xyz, p5, links):
    body, cells, job = boxes()
    mat = job["material"]
    tag = f"{name}{q}"
    points = xyz.reshape(-1, 3)
    if name == "fit":
        sol = load(f"matched-rail-smooth{q}.json")
        work = sol["sampled_cells"]
        if any(
            c[k] != w[k]
            for c, w in zip(cells, work, strict=True)
            for k in ("native_parent_id", "domain", "rails")
        ):
            raise ValueError("partition changed")
        cells = work
        sol.update(volume_mm3=volume(cells, q), area_mm2=-sol["applied_force_n"][2])
        sigma, sample = check.fitted(body, cells, points, mat)
    else:
        sol = load(tag + ".json")
        sample = site_sampler(cells, tag)
        parents = {p["id"]: p for p in body["parents"]}
        sigma = check.probe_cells(parents, cells, points, mat, sample)
    sigma = sigma.reshape(p5.shape)
    traces = check.contacts(body, cells, sample, mat)
    if traces["count"] != 2190 or not np.isfinite(sigma).all():
        raise ValueError("incomplete score")
    result = check.assess(tag, sol, ref, xyz, sigma, p5, traces, [])
    if name == "fit":
        result["moved"] = moved(cells, sol, sample, mat, links)
        result["worst_maps"] = diagnostics(body, cells, traces["worst"])
    print(
        tag,
        result["energy_error"],
        traces["tensor"],
        [(r["vm"], r["error"], r["motion"]) for r in result["profiles"]],
        flush=True,
    )
    return result, sigma


def main(name):
    import re

    links = {
        a: int(k)
        for a, k in re.findall(
            r'low: "([^"]+)", high: "[^"]+", axis: (\d+)',
            Path("splices.log").read_text(),
        )
    }
    if len(links) != 10:
        raise ValueError("missing knot sheets")
    old = ROOT / "docs/results/opening-bevel-fit"
    require(
        old / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    f = np.load(old / "stresses.npz")
    xyz = f["xyz"]
    target = f["P5"]
    ref = load(old / "metrics.json")["fem"][-1]
    result = {}
    stresses = {}
    for q in (6, 8) if name == "fit" else (4, 6):
        result[str(q)], stresses[str(q)] = measure(name, q, ref, xyz, target, links)
    result["order"] = check.sensitivity(
        *stresses.values(), *[r["energy"] for r in result.values()]
    )
    root = Path(name)
    root.mkdir(exist_ok=True)
    (root / "metrics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed(root / "stresses.npz", **stresses)


if __name__ == "__main__":
    main(sys.argv[1])
