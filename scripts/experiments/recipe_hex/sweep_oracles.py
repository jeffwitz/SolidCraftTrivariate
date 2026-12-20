"""Frozen 4bf301f3. Full 3D assembly; J4 in-plane displacement constraint."""

from fractions import Fraction
from itertools import product
import json
from math import pi
from pathlib import Path
import sys
import numpy as np

import annulus
from rails import ROOT

REF = ROOT / "tests/references"
sys.path[:0] = [str(REF), str(ROOT / "scripts")]
import sweep_analytical as exact  # noqa: E402
from immersed_kirsch import kirsch_tensor  # noqa: E402
from native_analysis.recipe_space import Space, columns, response  # noqa: E402
from native_analysis.recipe_elastic import solve, clamp  # noqa: E402


def cylinder(reserve):
    tool = json.loads(
        (ROOT / "docs/site/box-cylinder/tall/cylinder.recipe.json").read_bytes()
    )["tool"]
    lo, hi = tool["interval_mm"]
    r, h, x, y = (
        (7, 23, -3, 5) if reserve else (tool["radius_mm"], hi - lo, *tool["center_mm"])
    )
    p = annulus.plate(r, r, x, y)
    op = p["operations"].pop()
    p.update(outer={k: op[k] for k in ("nurbs_entities", "id")}, height_mm=h)
    return p, dict(
        radius=r,
        center=[x, y],
        height=h,
        volume=pi * r * r * h,
        scale=0.001 * pi * r**3,
        energy=0.001**2 * pi * r**4 * h / 4,
    )


def plate(reserve):
    m = json.loads((REF / "j4_pilot_corpus.json").read_bytes())["mandatory"][
        int(reserve)
    ]
    radius = Fraction(m["bore_radius"])
    d = m["outer_square_half_width"]
    h = m["height"]
    p = annulus.plate(radius.numerator, radius.numerator, 0, 0)
    for e in p["outer"]["nurbs_entities"]:
        e["controls"] = [[x * d // 12, y * d // 12, w] for x, y, w in e["controls"]]
    for e in p["operations"][0]["nurbs_entities"]:
        e["controls"] = [[x, y, w * radius.denominator] for x, y, w in e["controls"]]
    a = float(radius)
    assert p["height_mm"] == h
    return p, dict(
        radius=a, half_width=d, volume=h * (4 * d * d - pi * a * a), scale=200 * d * h
    )


def pocket(reserve):
    a, b, x, y, z = (5, 4, -1, 1, 2) if reserve else (4, 3, 1, -1, 4)
    p = annulus.plate(a, b, x, y)
    p["operations"][0]["z_interval_mm"][0] = z
    return p, dict(volume=576 * 8 - (8 - z) * a * b * pi, scale=576 - pi * a * b)


def supports(s, d):
    fixed = np.zeros((s.size, 3), bool)
    fixed[:, 2] = True
    for i, r in enumerate(s.rows):
        if r["layer"]:
            continue
        for k in (0, -1):
            x, y, w = s.charts[r["column"]][-1, k]
            if y == -d * w and abs(x) == d * w:
                if x < 0:
                    fixed[s.ids[i, -1, k, 0], :2] = True
                if x > 0:
                    fixed[s.ids[i, -1, k, 0], 1] = True
    assert fixed[:, :2].sum() == 3
    return fixed


def load(name, c, s):
    if name == "plate":

        def side(xy, n):
            xx, yy, xy = kirsch_tensor(*xy.T, c["radius"], 100.0)
            a, b = n.T
            return np.column_stack((a * xx + b * xy, b * yy + a * xy, np.zeros_like(a)))

        return (210000, 0.3), dict(
            side=side, traction=None, fixed=supports(s, c["half_width"])
        )
    if name == "cylinder":
        x, y = c["center"]

        def traction(xy):
            return 0.001 * np.column_stack(
                (y - xy[:, 1], xy[:, 0] - x, np.zeros(len(xy)))
            )

        return (2.6, 0.3), dict(traction=traction)
    return (70000, 0.33), dict(traction=lambda _: np.array([0.0, 0.0, -1.0]))


def c0_dimension(name, s):
    # Count distinct section coefficients per axial slab. Every section
    # value at the shared end already exists on the lower slab.
    per = []
    for j in range(s.rows[0]["layers"]):
        slab = [i for i, r in enumerate(s.rows) if r["layer"] == j]
        per.append(len(np.unique(s.ids[slab, :, :, 1])))
    if name == "plate":
        return 2 * (per[0] + 3 * sum(per)) - 3
    assert clamp(s).sum() == 3 * per[0]
    return 9 * sum(per)


def evaluate(s, u, mat):
    pts = np.array(list(product([0.17, 0.5, 0.83], repeat=3)))
    fields = []
    ends = []
    for i, r in enumerate(s.rows):
        chart = s.charts[r["column"]]

        def at(coords):
            return response(
                chart, s.h * r["layer"], s.h, s.coefficients(u, i), coords, mat
            )

        fields.append(at(pts))
        if r["floor"] is None and r["wall"] and r["wall"]["side"] == 0:
            x, _, _, stress = at(np.array([[0.0, 0.0, 0.5], [0.0, 1.0, 0.5]]))
            ends.extend(
                [*pt, v[0, 0]] for pt, v in zip(x, stress) if pt[0] == 0 and pt[1] > 0
            )
    x, v, _, stress = map(np.concatenate, zip(*fields))
    return x, v, stress, ends


def error(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def grade(name, ref, s, q, path):
    (e, nu), args = load(name, ref, s)
    mat = dict(young_mpa=e, poisson=nu)
    u, m = solve(s, mat, q, **args)
    x, v, stress, ends = evaluate(s, u, mat)
    np.savez_compressed(path, xyz=x, displacement=v, stress=stress, coefficients=u)
    energy = m["strain_energy_n_mm"]
    m.update(
        cubic_c0_free=c0_dimension(name, s),
        sites=len(x),
        volume_error=abs(m["volume_mm3"] / ref["volume"] - 1),
        work_error=abs(m["external_work_n_mm"] / (2 * energy) - 1),
        balance=float(
            np.linalg.norm(np.add(m["applied_force_n"], m["reaction_force_n"]))
            / ref["scale"]
        ),
    )
    gates = dict(
        positive=energy > 0,
        residual=m["relative_residual"] <= 1.0e-8,
        volume=m["volume_error"] <= 1.0e-7,
        work=m["work_error"] <= 1.0e-7,
        force=m["balance"] <= 1.0e-7,
        dimension=m["free_dofs"] < m["cubic_c0_free"],
    )
    if name == "plate":
        assert len(ends) == 2 * s.rows[0]["layers"] and all(
            row[1] == ref["radius"] for row in ends
        )
        m.update(
            tensor_error=error(stress, exact.kirsch(x, ref["radius"])),
            peak_traces=ends,
            peak_error=float(max(abs(r[-1] / 300 - 1) for r in ends)),
        )
        gates.update(tensor=m["tensor_error"] <= 0.05, peak=m["peak_error"] <= 0.03)
    elif name == "cylinder":
        d, t = exact.torsion(x, ref["center"])
        m.update(
            energy_error=abs(energy / ref["energy"] - 1),
            tensor_error=error(stress, t),
            displacement_error=error(v, d),
        )
        for k in ["energy_error", "tensor_error", "displacement_error"]:
            gates[k] = m[k] <= 1.0e-6
    else:
        m["force_error"] = error(m["reaction_force_n"], np.array([0, 0, ref["scale"]]))
        gates["reaction"] = m["force_error"] <= 1.0e-7
    return dict(m, gates=gates)


def run(folder, reserve):
    folder.mkdir(parents=True, exist_ok=True)
    for make in [cylinder, plate, pocket]:
        name = make.__name__
        tag = name + ("-reserve" if reserve else "-primary")
        p, c = make(reserve)
        data = json.dumps(p, sort_keys=True).encode()
        rows = columns(ROOT / "target/release/examples/physical-grid-cells", data, 4096)
        s = Space(rows)
        result = dict(
            recipe=p,
            reference=c,
            det_min=str(min(Fraction(r["det_lower"]) for r in rows)),
            kappa2_squared_max=str(
                max(Fraction(r["kappa_squared_upper"]) for r in rows)
            ),
        )
        for q in (8, 12):
            m = grade(name, c, s, q, folder / f"{tag}-q{q}.npz")
            result[str(q)] = m
            print(
                tag,
                q,
                {k: v for k, v in m.items() if k.endswith("_error") or k == "gates"},
                flush=True,
            )
        dq = abs(
            result["8"]["strain_energy_n_mm"] / result["12"]["strain_energy_n_mm"] - 1
        )
        result.update(
            energy_change=dq,
            passed=dq <= 1.0e-4
            and all(all(result[k]["gates"].values()) for k in ("8", "12")),
        )
        (folder / f"{tag}.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    assert sys.argv[2] in ("primary", "reserve")
    run(Path(sys.argv[1]), sys.argv[2] == "reserve")
