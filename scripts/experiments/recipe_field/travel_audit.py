"""Supplemental readback: independent trace rank, pressure means and scaled travel.

This never reselects supports from the stress lines or changes a frozen gate.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from compare import data
from imposed import observe
from space import load, Space
from travel import RESULTS, select, setup, target
from travel_score import imposed_field, scale_to_pressure


def trace_rank(space, patch):
    # Stack the complete fine-level face coefficients. If the restriction is
    # injective on its active columns, elimination adds no spurious equation.
    offset = 0
    rows = []
    for e, side in patch:
        ids, a = space.trace(e, side, space.levels[e])
        m = a.reshape(-1, len(ids))
        i, j = m.nonzero()
        rows.append((i + offset, ids[j], m[i, j]))
        offset += len(m)
    i, j, w = map(np.concatenate, zip(*rows))
    ids, k = np.unique(j, return_inverse=True)
    t = coo_matrix((w, (i, k)), shape=(offset, len(ids))).tocsr()
    gram = (t.T @ t).toarray()
    # Numerical rank check, not an exact spectral bound.
    spectrum = np.linalg.eigvalsh(gram)
    if spectrum[0] <= np.finfo(float).eps * offset * spectrum[-1]:
        raise ValueError("numerical trace rank loss")
    return dict(
        faces=len(patch),
        rows=offset,
        columns=len(ids),
        min_gram=float(spectrum[0]),
        max_gram=float(spectrum[-1]),
    )


def top_readback(s, u, patch, d):
    # At a constant trace E[z²]-E[z]² loses all significant digits; use the
    # centered second moment directly about the observed mean instead.
    t = observe(s, u, set(patch), d, 8)
    for key, stats in t.items():
        centered = observe(s, u, set(patch), stats["mean"], 8)[key]
        stats["stdev"] = centered["rms_about_d"]
    return t


def pressure_mean(s, patch, u, r):
    trace = top_readback(s, u, patch, target()["d"])["selected"]
    trace["work_mean"] = -2 * r["energy"] / r["area"]
    trace["relative_difference"] = abs(trace["mean"] / trace["work_mean"] - 1)
    return trace


def free_samples(field, patch):
    """One extra L0 sign check at the order-eight face samples, not a bound."""
    from maps import nodes

    s = field.space
    assert max(s.levels) == 0
    q, _ = nodes(8, 2)
    values = []
    for e, side in select(s.mesh, False):
        if (e, side) not in patch:
            x, _, u, _ = field.evaluate(
                e, np.insert(q, side[0], float(side[1]), axis=1)
            )
            values.append(np.column_stack((x, 1000 * u[:, 2])))
    z = np.vstack(values)
    return dict(
        xyz_mm_uz_microns=[z[z[:, 3].argmin()].tolist(), z[z[:, 3].argmax()].tolist()]
    )


def audit(root):
    s, patch = setup(False)
    rank = trace_rank(s, patch)
    p = imposed_field(root, "P4", s, patch)
    result = {
        "full": rank,
        "adapted_pressure": pressure_mean(s, patch, p.u, data(root / "P4.json")),
    }
    raw = RESULTS / "recipe-turn-thb"
    with np.load(raw / "Tq6.npz") as f:
        old = Space(load(), f["levels"])
        assert list(select(old.mesh, False)) == list(patch)
        q6 = data(raw / "Tq6.json")
        result["original_pressure"] = pressure_mean(old, patch, f["u"], q6)
    for tag in ["U4", "U6", "local"]:
        if tag == "local":
            s, patch = setup(True)
            rank = trace_rank(s, patch)
            result["partial"] = rank
        r = data(root / (tag + ".json"))
        field = imposed_field(root, tag, s, patch)
        u = field.u
        if tag == "local":
            result["free_samples"] = free_samples(field, patch)
        assert rank["columns"] == r["imposed"] and s.nfree == r["free"] + r["imposed"]
        obs = top_readback(s, u, patch, target()["d"])
        result[tag] = obs
        if tag == "U6":
            scaled = scale_to_pressure(r, q6)
            # The entire displacement vector, not only the reported resultant.
            result["at_original_mean"] = top_readback(
                s, u * scaled["scale"], patch, scaled["mean_mm"]
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    record = audit(args.root)
    (args.root / "audit.json").write_text(
        json.dumps(record, indent=2, allow_nan=False) + "\n"
    )
    print(record)
