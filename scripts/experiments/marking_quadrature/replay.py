"""Fixed-field quadrature diagnostic. See the frozen protocol in docs/results."""

import argparse
import gzip
import json
import os
import platform
import subprocess
from hashlib import sha256
from pathlib import Path
from time import monotonic

import numpy as np
import scipy

import control
import physical_adapt as adapt
import physical_hierarchy as hi
import physical_indicator as indicator
import physical_thb as mech
import physical_thb_integration as integration

RESULTS = Path(__file__).resolve().parents[3] / "docs/results"
PROTOCOL = RESULTS / "thb-marking-quadrature-protocol.md"
HASHES = PROTOCOL.read_text().split("```")[1].strip().splitlines()


def read(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"input mismatch: {path}")
    return json.loads(data)


def checked_domain(root, kernel, crossed):
    index = 0 if crossed else 5
    folder = root / ("crossed" if crossed else "holdout")
    return prepare(folder, kernel, HASHES[index : index + 2], None if crossed else 13)


def prepare(folder, kernel, hashes, count):
    feature = folder / "feature.json"
    body = read(feature, hashes[0])["body"]
    job = read(folder / "job.json", hashes[1])
    raw = subprocess.check_output([kernel, feature])
    cells, frame = mech.pg.prepare_grid(
        body,
        [json.loads(row) for row in raw.splitlines()],
        job,
        count,
        6,
        adapt.SUPPORT_THRESHOLD,
    )
    return body, cells, frame, job


def split_set(layout, proposal):
    """Existing leaves split after all halo, plane and band operations."""
    parts = []
    for depth, rows in enumerate(layout["rows"]):
        if depth + 1 < len(proposal):
            step = np.array(proposal[depth + 1].shape) // proposal[depth].shape
            parts.append(proposal[depth + 1][tuple((rows * step).T)])
        else:
            parts.append(np.zeros(len(rows), dtype=bool))
    return np.flatnonzero(np.concatenate(parts))


def masses(patch, moments, loads):
    trans, sites, lay = patch.trans, patch.sites, patch.lay
    ratio, forces = mech.support(patch.frame, moments, loads, trans, lay["scales"])
    good = ratio >= adapt.SUPPORT_THRESHOLD
    active = (ratio > 1e-15) | (forces > 0)
    plane = sites[:, 2] < 0
    active[np.flatnonzero(plane) + 1] |= active[plane]
    return (
        dict(
            strong=np.flatnonzero(good),
            active=np.flatnonzero(active & ~plane),
            free=3 * int(np.sum(good & ~plane)),
        ),
        ratio,
        forces,
    )


def decision(patch, moments, loads, sol, elapsed, samples):
    trans, lay = patch.trans, patch.lay
    stats, _, _ = masses(patch, moments, loads)
    coef = np.array(sol["coefficients"])
    pieces = []
    for level, ((op, ids), m) in enumerate(zip(trans, moments, strict=True)):
        h = patch.frame["h"] / lay["scales"][level]
        pieces.append(indicator.volume_residual((op @ coef)[ids], h, m, patch.mat))
    v = np.concatenate(pieces)
    eta = v + patch.traction
    if not np.isfinite(eta).all() or eta.sum() <= 0:
        raise ValueError("invalid bulk mass")
    marks = indicator.bulk_mark(eta)
    proposal, _ = adapt.expand(patch.masks, lay, eta, patch.curved, patch.limit)
    split = split_set(lay, proposal)
    stats.update(eta=eta, marks=marks, split=split)
    record = dict(
        samples=samples,
        quadrature_s=elapsed,
        active=len(stats["active"]),
        strong=len(stats["strong"]),
        free=stats["free"],
        marked=len(marks),
        split=len(split),
        volume_squared=float(v.sum()),
        natural_squared=float(patch.traction.sum()),
    )
    return stats, record, proposal


def directional(a, b):
    """Evaluate the trial selection a with the independent weights of b."""
    weights = b["eta"] / b["eta"].sum()
    ids = a["marks"]
    capture = float(weights[ids].sum())
    optimum = float(np.sort(weights)[-len(ids) :].sum())
    return dict(
        capture=capture,
        regret=max(0.0, optimum - capture),
        expanded_capture=float(weights[a["split"]].sum()),
    )


def comparison(a, b, controls):
    ab, ba = directional(a, b), directional(b, a)
    delta = {
        k: len(np.setxor1d(a[k], b[k])) for k in ("marks", "split", "strong", "active")
    }
    mass = min(ab["capture"], ba["capture"])
    regret = max(ab["regret"], ba["regret"])
    support = 3 * delta["strong"] / b["free"]
    count = abs(len(a["split"]) / len(b["split"]) - 1)
    return dict(
        trial_on_control=ab,
        control_on_trial=ba,
        symmetric_difference=delta,
        relative_l1=float(abs(a["eta"] - b["eta"]).sum() / b["eta"].sum()),
        strong_fraction=support,
        split_count_change=count,
        passes=bool(
            mass >= (0.48 if controls else 0.47)
            and regret <= (0.01 if controls else 0.02)
        ),
        flagged=bool(support > 0.005 or count > 0.10),
    )


def compute(patch, m, f, n, order, extension=None):
    start = monotonic()
    sol = mech.compute(
        patch.frame,
        patch.masks,
        patch.lay,
        patch.job,
        m,
        f,
        n,
        order,
        adapt.SUPPORT_THRESHOLD,
        start,
        fixed_extension=extension,
        max_dofs=90000,
        kernel=patch.kernel,
    )
    return sol, monotonic() - start


def stress(patch, sol):
    x = patch.probes[:, :3]
    sample = mech.evaluator(sol)
    u, s = zip(*(sample(y, patch.mat) for y in np.array_split(x, 1 + len(x) // 10000)))
    return np.vstack(u), np.vstack(s), sol["strain_energy_n_mm"]


def matched(patch, rules, loads, base):
    m = rules["q6"][0]
    _, ratio, force = masses(patch, m, loads)
    ext = mech.constraints(patch.sites, ratio, force, adapt.SUPPORT_THRESHOLD)
    fields, results = {}, {}
    for q in (6, 10, 16):
        mom, count, elapsed = rules[f"q{q}"]
        if q == 6 and base is not None:
            sol, seconds = base
        else:
            sol, seconds = compute(patch, mom, loads, count, q, ext)
        if sol["free_dofs"] != 3 * ext.shape[1]:
            raise ValueError("different reduced space")
        fields[q] = stress(patch, sol)
        results[q] = dict(
            free=sol["free_dofs"],
            assembly_solve_s=seconds,
            volume_s=elapsed,
            samples=count,
            energy=fields[q][-1],
            residual=sol["relative_residual"],
        )
    for q in (6, 10):
        change = adapt.changes(fields[q], fields[16], patch.probes[:, 6])
        results[q].update(change, passes=bool(change["stress_change"] <= 0.02))
    return results


class Patch:
    def __init__(self, domain, kernel, seed, masks, limit):
        self.body, self.cells, self.frame, self.job = domain
        self.kernel, self.masks, self.limit = kernel, masks, limit
        self.curved, self.probes, self.pilots = seed
        self.mat = self.job["material"]
        self.lay = hi.leaves(masks)
        self.trans, self.sites = mech.transform(self.frame, masks, self.lay)

    def integrate(self, q):
        start = monotonic()
        if q == "S":
            panels = [
                integration.axes(c, self.frame, self.lay, pilot=p)
                for c, p in zip(self.cells, self.pilots, strict=True)
            ]
            m, n = control.integrate(self.cells, self.frame, self.lay, panels)
        else:
            raw, n = integration.volume_rule(
                self.body,
                self.cells,
                self.frame,
                self.lay,
                q,
                self.lay["offsets"],
                self.kernel,
                self.pilots,
            )
            m = np.split(raw, self.lay["offsets"][1:-1])
        elapsed = monotonic() - start
        print("vol", q, n, round(elapsed, 2), flush=True)
        return m, n, elapsed

    def pilot(self, saved):
        rules = {"q6": self.integrate(6)}
        m, n, _ = rules["q6"]
        start = monotonic()
        _, loads, _ = integration.finish_integrals(
            self.body,
            self.cells,
            self.frame,
            self.lay,
            self.job,
            6,
            self.lay["offsets"],
            np.vstack(m),
            n,
        )
        load_s = monotonic() - start
        base = None if saved else compute(self, m, loads, n, 6)
        sol = saved or base[0]
        if sol["order"] != 6 or sol["load_order"] != 16:
            raise ValueError("unexpected pilot orders")
        for key, value in self.frame.items():
            np.testing.assert_array_equal(value, sol["frame"][key])
        for key, value in mech.hierarchy_marks(self.masks, self.lay["scales"]).items():
            if sol[key] != value:
                raise ValueError("pilot hierarchy mismatch")
        # Compute traction once. A zero volume vector isolates the natural part.
        self.traction = indicator._finish(
            self.frame,
            self.lay,
            np.zeros(self.lay["offsets"][-1]),
            sol,
            self.probes,
            self.mat,
            mech.evaluator(sol),
        )[0]
        data = dict(
            load_s=load_s,
            pilot_s=base[1] if base else None,
            energy=sol["strain_energy_n_mm"],
            leaves=len(self.traction),
            stations=len(self.probes),
            rules={},
            checks={},
        )
        return data, rules, loads, sol, base

    def audit(self, saved, last):
        data, rules, loads, sol, base = self.pilot(saved)
        stats = {}
        for key, q in [("q6", 6), ("q10", 10), ("R", 12), ("S", "S")]:
            if key != "q6":
                rules[key] = self.integrate(q)
            moments, n, elapsed = rules[key]
            stats[key], data["rules"][key], new = decision(
                self, moments, loads, sol, elapsed, n
            )
            if key == "q6":
                proposal = new
                if sol["free_dofs"] != stats[key]["free"]:
                    raise ValueError("pilot free count changed")
        for a, b in [("R", "S"), ("q6", "R"), ("q6", "S"), ("q10", "R"), ("q10", "S")]:
            data["checks"][a + "-" + b] = comparison(stats[a], stats[b], a == "R")
        if last:
            rules["q16"] = self.integrate(16)
            data["matched"] = matched(self, rules, loads, base)
        return data, proposal


def verify_history(row, proposed, step):
    with gzip.open(RESULTS / "adaptive-grid/result.json.gz") as stream:
        archive = json.load(stream)
    ref = archive["thb_adaptivity"]["history"][step]
    q6 = row["rules"]["q6"]
    if (q6["free"], q6["marked"], row["leaves"]) != (
        ref["free_dofs"],
        ref["marked"],
        ref["leaves"],
    ):
        raise ValueError("pilot decisions differ from archive")
    for x, y in [
        (row["energy"], ref["energy_n_mm"]),
        (q6["volume_squared"], ref["volume_squared"]),
        (q6["natural_squared"], ref["natural_squared"]),
    ]:
        np.testing.assert_allclose(x, y, rtol=1e-8, atol=0)
    if step == 2:
        for key, value in mech.hierarchy_marks(
            proposed, hi.leaves(proposed)["scales"]
        ).items():
            if archive[key] != value:
                raise ValueError("terminal hierarchy mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["crossed", "holdout"])
    parser.add_argument("folder", type=Path)
    parser.add_argument("--archived-pilots", type=Path)
    parser.add_argument(
        "--kernel",
        type=Path,
        default=Path("target/release/examples/physical-grid-cells"),
    )
    args = parser.parse_args()
    control.check()
    if integration.product_rule():
        raise ValueError("protocol requires chart Gauss")
    crossed = args.case == "crossed"
    depth, steps = (5, 3) if crossed else (4, 2)
    if args.archived_pilots and not crossed:
        raise ValueError("no prior held-out fields")
    domain = checked_domain(args.folder, args.kernel, crossed)
    body, cells, frame, job = domain
    masks, curved, probes = adapt.initial(body, cells, job, frame, depth)
    seed = (curved, probes, integration.volume_pilots(cells, frame))
    record = dict(
        case=args.case,
        charts=len(cells),
        parents=len(body["parents"]),
        frame=frame["n"].tolist(),
        archived=bool(args.archived_pilots),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        engine=os.environ.get("SCT_THB_DIRECT", "scipy"),
        stencil=os.environ.get("SCT_THB_STENCIL", "numpy"),
        states=[],
    )
    for i in range(steps):
        print(args.case, i, flush=True)
        saved = (
            read(args.archived_pilots / f"pilot{i}.json", HASHES[2 + i])
            if args.archived_pilots
            else None
        )
        patch = Patch(domain, args.kernel, seed, masks, depth)
        data, masks = patch.audit(saved, i == steps - 1)
        if crossed:
            verify_history(data, masks, i)
        record["states"].append(data)
        print(data["rules"]["q6"], flush=True)
        (args.folder / (args.case + ".json")).write_text(
            json.dumps(record, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    main()
