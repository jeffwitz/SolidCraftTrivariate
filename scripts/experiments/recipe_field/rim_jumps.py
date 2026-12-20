"""One-sided tractions on every changed interface, including diagonal seams."""

from collections import defaultdict
from pathlib import Path
import sys
import json
import numpy as np
from maps import Field, constitutive, nodes
from space import orient
from jumps import side_data
from travel import RESULTS, setup
from travel_score import imposed_field
from rim_elements import evaluate, pieces
from rim_space import Mixed


def physical(sec, x, k, coeff):
    p, j, b, g = evaluate(sec, x, k)
    sol = coeff[sec.cols]
    return p, j, b @ sol, sol.T @ g


def compare(out, label, left, right, normal, w):
    a, _, u, g = left
    b, _, v, h = right
    measure = np.linalg.norm(normal, axis=1)
    n = normal / measure[:, None]
    trac = np.linalg.norm((constitutive(g - h) @ n[:, :, None])[:, :, 0], axis=1)
    store(out, label, w * measure, a - b, u - v, trac)


def store(out, label, w, delta, gap, trac):
    if not (w > 0).all() or abs(delta).max() > 1.0e-9 or abs(gap).max() > 1.0e-8:
        raise ValueError(
            ("bad shared interface", label, abs(delta).max(), abs(gap).max())
        )
    out[label].append(
        [w.sum(), w @ np.square(trac), trac.max(), abs(gap).max(), abs(delta).max()]
    )


def stats(out):
    result = {}
    for key, rows in out.items():
        a, j, peak, gap, error = np.array(rows).T
        result[key] = dict(
            tiles=len(a),
            area=a.sum(),
            rms_mpa=np.sqrt(j.sum() / a.sum()),
            max_mpa=peak.max(),
            max_gap_mm=gap.max(),
            max_geo_mm=error.max(),
        )
    return result


def hexa(field, secs, q):
    out = defaultdict(list)
    owner = {e: i for i, sec in enumerate(secs) for e in sec.old}
    for e, s, f, t, k in field.space.mesh.pairs:
        if e not in owner and f not in owner:
            continue
        label = (
            "H-leg"
            if e not in owner or f not in owner
            else ("H-internal" if owner[e] == owner[f] else "H-end")
        )
        w, x, a, u = side_data(field, e, s, q, 1)
        z, y, b, v = side_data(field, f, t, q, 1)
        ix = orient(np.arange(len(z)).reshape(q, q), k).ravel()
        if abs(w - z[ix]).max() > 1.0e-8:
            raise ValueError("incompatible surface weights")
        store(out, label, w, x - y[ix], a - b[ix], np.linalg.norm(u + v[ix], axis=1))
    return stats(out)


def legs(out, field, sec, sol, split, q):
    uv, w = nodes(q, 2)
    for e, side, leg, p, t in sec.panels:
        lo, hi = p.min(), p.max()
        r = lo + (hi - lo) * uv[:, 0]
        # Split at the actual tet diagonal. Apply exactly the same partition
        # to both sides, including unequal meridional subinterval lengths.
        for upper in (False, True) if split else (None,):
            if upper is None:
                axial = uv[:, 1]
                weight = w * (hi - lo)
                k = None
            else:
                axial = r + (1 - r) * uv[:, 1] if upper else r * uv[:, 1]
                weight = w * (hi - lo) * ((1 - r) if upper else r)
                k = 2 if upper else (1 if leg == 1 else 0)
            x = np.zeros((len(r), 3))
            x[:, leg - 1] = r
            x[:, 2] = axial
            left = physical(sec, x, k, sol)
            j = left[1]
            normal = np.cross(j[:, :, leg - 1], j[:, :, 2])
            a = np.stack([p, t], axis=-1)
            d = np.stack([a[1, 0] - a[0, 0], a[0, 1] - a[0, 0]])
            y = (np.column_stack([r, axial]) - a[0, 0]) @ np.linalg.inv(d)
            if not (y.min() > 0 and y.max() < 1):
                raise ValueError("leg station not interior")
            right = field.evaluate(e, np.insert(y, side[0], float(side[1]), axis=1))
            compare(out, "T-H" if split else "W-H", left, right, normal, weight)


def mixed(m, mode, sol, q):
    field = Field(m.s, m.matrix @ sol)
    out = defaultdict(list)
    pending = {}
    p, w = nodes(q, 2)
    u, v = p[:, 0] * (1 - p[:, 1]), p[:, 1]
    weight = w * (1 - v)
    for sec in m.sectors:
        sub = list(pieces(sec, mode))
        split = len(sub) > 1
        legs(out, field, sec, sol, split, q)
        for end, k in [(0, sub[0]), (1, sub[-1])]:
            x = np.column_stack([u, v, np.full_like(v, end)])
            data = physical(sec, x, k, sol)
            key = tuple(sec.ends[end])
            kind = "T" if split else "W"
            if key not in pending:
                pending[key] = (kind, data)
            else:
                name, left = pending.pop(key)
                label = "-".join(sorted((kind, name), reverse=True)) + "-end"
                j = data[1]
                compare(
                    out, label, left, data, np.cross(j[:, :, 0], j[:, :, 1]), weight
                )
        if split:
            for k, t in enumerate((v, u + v)):
                x = np.column_stack([u, v, t])
                left = physical(sec, x, k, sol)
                j = left[1]
                n = np.cross(j[:, :, 0] + k * j[:, :, 2], j[:, :, 1] + j[:, :, 2])
                compare(
                    out, "T-T-internal", left, physical(sec, x, k + 1, sol), n, weight
                )
    if pending:
        raise ValueError("unpaired meridian")
    return stats(out)


def run(root):
    record = {}
    s, patch = setup(False)
    m = Mixed()
    for load in "PU":
        field = imposed_field(RESULTS / "recipe-dirichlet", load + "4", s, patch)
        record["H" + load] = hexa(field, m.sectors, 7)
    for mode in "WM":
        for load in "PU":
            tag = mode + load + "9"
            sol = np.load(root / (tag + ".npz"))["u"]
            record[tag] = mixed(m, mode, sol, 7)
        test = mixed(
            m, mode, np.random.default_rng(59123).standard_normal(m.affine.shape), 5
        )
        record[mode + "-random-max-gap"] = max(r["max_gap_mm"] for r in test.values())
    (root / "jumps.json").write_text(
        json.dumps(record, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
