"""Frozen fourfold panel comparison. Keep all alternative decisions off the q6 path."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch as replace

import numpy as np

import control
import replay as run

HASHES = (
    (run.RESULTS / "thb-panel-check-protocol.md").read_text().split("```")[1].split()
)


def composite(n, q):
    if (n, q) != (1, 6):
        raise ValueError("unexpected unit panel rule")
    return run.mech.pg.gauss(4, 6)


def band(a, b):
    """Enclose the last chosen weight for each rule, including ties."""
    p, f = (s["eta"] / s["eta"].sum() for s in (a, b))
    low, high = sorted([p[a["marks"][-1]], f[b["marks"][-1]]])
    hit = (np.minimum(p, f) <= high) & (np.maximum(p, f) >= low)
    if not hit[np.setxor1d(a["marks"], b["marks"])].all():
        raise ValueError("switch outside paired band")
    return hit, dict(
        leaves=int(hit.sum()),
        mass=float(p[hit].sum()),
        cutoffs=[float(low), float(high)],
    )


def membership(a, b):
    common = len(np.intersect1d(a, b))
    distance = 1 - common / (len(a) + len(b) - common)
    return dict(
        trial=len(a),
        refined=len(b),
        intersection=common,
        exits=len(a) - common,
        entries=len(b) - common,
        jaccard_distance=distance,
        retained=common / max(len(a), len(b)),
        passes=10 * common >= 9 * max(len(a), len(b)),
    )


def compare(a, b, controls=False):
    data = run.comparison(a, b, controls)
    for k in ("marks", "split"):
        data[k] = membership(a[k], b[k])
    return data


def recheck(patch, current, low, high):
    # The dense comparator cannot influence the screen or the new cutoff.
    suspect, info = band(current, low)
    eta = np.where(suspect, high["eta"], current["eta"])
    proposal, _ = run.adapt.expand(
        patch.masks, patch.lay, eta, patch.curved, patch.limit
    )
    updated = dict(
        current,
        eta=eta,
        marks=run.indicator.bulk_mark(eta),
        split=run.split_set(patch.lay, proposal),
    )
    return updated, suspect, info


def state(patch, saved, independent):
    data, rules, loads, sol, _ = patch.pilot(saved)

    def evaluate(key, values):
        moments, n, elapsed = values
        stats, data["rules"][key], next_masks = run.decision(
            patch, moments, loads, sol, elapsed, n
        )
        return stats, next_masks

    p, proposal = evaluate("q6", rules["q6"])
    if p["free"] != sol["free_dofs"]:
        raise ValueError("different pilot space")
    # Only the volume helper's unit panel rule changes. Each production
    # axis maps the 4 x 6 abscissae and weights onto its original panels.
    with replace.object(run.integration, "gauss", composite):
        refined = patch.integrate(6)
    if refined[1] != 64 * rules["q6"][1]:
        raise ValueError("fourfold refinement count")
    f, _ = evaluate("F", refined)
    data["checks"]["P"] = compare(p, f)
    _, data["paired_band"] = band(p, f)
    if independent:
        s, _ = evaluate("S", patch.integrate("S"))
        data["checks"]["S"] = compare(s, f, True)
    changes = np.setxor1d(p["marks"], f["marks"])
    if len(changes):
        low, _ = evaluate("q4", patch.integrate(4))
        high, _ = evaluate("q10", patch.integrate(10))
        hybrid, hit, data["screen"] = recheck(patch, p, low, high)
        data["screen"]["switches_found"] = int(hit[changes].sum())
        data["checks"]["screen"] = compare(hybrid, f)
        data["checks"]["q10"] = compare(high, f)
    return data, proposal


def validate(row, case, i, proposal):
    if case == "crossed":
        run.verify_history(row, proposal, i)
    if case == "u":
        return
    old = json.loads(
        (run.RESULTS / "thb-marking-quadrature" / (case + ".json")).read_text()
    )["states"][i]
    for key in ("free", "marked", "split", "samples"):
        if old["rules"]["q6"][key] != row["rules"]["q6"][key]:
            raise ValueError("different q6 decision")
    for key in ("volume_squared", "natural_squared"):
        np.testing.assert_allclose(
            row["rules"]["q6"][key], old["rules"]["q6"][key], rtol=1e-8, atol=0
        )
    np.testing.assert_allclose(row["energy"], old["energy"], rtol=1e-8, atol=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--archived-pilots", type=Path)
    parser.add_argument(
        "--kernel",
        type=Path,
        default=Path("target/release/examples/physical-grid-cells"),
    )
    args = parser.parse_args()
    control.check()
    if run.integration.product_rule():
        raise ValueError("expected Gauss panels")
    for case, depth, steps in [("crossed", 5, 3), ("holdout", 4, 2), ("u", 4, 1)]:
        domain = (
            run.prepare(args.folder / case, args.kernel, HASHES, 13)
            if case == "u"
            else run.checked_domain(args.folder, args.kernel, case == "crossed")
        )
        body, cells, frame, job = domain
        masks, curved, probes = run.adapt.initial(body, cells, job, frame, depth)
        seed = (curved, probes, run.integration.volume_pilots(cells, frame))
        out = dict(
            case=case,
            charts=len(cells),
            parents=len(body["parents"]),
            frame=frame["n"].tolist(),
            states=[],
        )
        for i in range(steps):
            print(case, i, flush=True)
            saved = (
                run.read(args.archived_pilots / f"pilot{i}.json", run.HASHES[2 + i])
                if case == "crossed" and args.archived_pilots
                else None
            )
            grid = run.Patch(domain, args.kernel, seed, masks, depth)
            row, masks = state(grid, saved, case == "u")
            validate(row, case, i, masks)
            out["states"].append(row)
            print(row["checks"]["P"], flush=True)
            (args.folder / (case + "-panels.json")).write_text(
                json.dumps(out, indent=2, allow_nan=False) + "\n"
            )


if __name__ == "__main__":
    main()
