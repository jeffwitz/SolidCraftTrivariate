"""One-sided fields in a fixed physical frame on the three tested solids."""

import sys
import json
from pathlib import Path
import numpy as np
from probe import probes, iga, metrics, report, varying
from limits import limits
from study import grid, evaluate, element_controls
import side


def read(name):
    return json.loads(Path(name + ".json").read_text())


def shelf_field(prefix, P):
    # The first shelf span runs linearly in x. Invert the second in Bernstein coordinates.
    cfg = read(prefix)
    u = np.load(prefix + ".npz")["U"]
    parts, _ = grid(cfg)
    U = np.full(P.shape, np.nan)
    X, Y, Z = P.T
    r = X - 10
    s = r / (1 + np.sqrt(np.maximum(0.0, 1 + r * (2 - r))))
    for H, ids, R, _, _, (i, j, k, a, b, c) in parts:
        if i != 2:
            continue
        coords = np.array([(Y - 10) / 4, [(16 - X) / 4, 1 - s, (10 - X) / 5][j], Z / 3])
        bounds = np.array([a, b, c], float)
        local = (coords - bounds[:, 0, None]) / np.diff(bounds, axis=1)
        use = ((local >= 0) & (local <= 1)).all(0)
        if use.any():
            x, values = element_controls(H, R, u[ids])
            pts, v, _ = evaluate(H, x, *local[:, use], values)
            assert abs(pts - P[use]).max() < 1e-8
            U[use] = v
    assert np.isfinite(U).all()
    return U


def reference(case, h, data):
    if case == "boss":
        return side.fields(h, data[:, 4:6])
    with np.load(f"end-fem-{h}.npz") as r:
        return dict(r)


def sample(case, r, it, station, xyz):
    if case == "boss":
        return side.reconstruct(r, it, xyz)
    k = 26 * it + station
    assert abs(r["P"][k] - xyz).max() < 1e-8
    return r["U"][k][:, [0, 2, 1]], r["S"][k][:, [0, 2, 1]][:, :, [0, 2, 1]]


def relative(U, V):
    return 100 * np.linalg.norm(U - V) / np.linalg.norm(V)


def compare(case, prefixes):
    data = probes(case, "cubic")
    steps = [0.05, 0.025, 0.0125] if case == "boss" else [1, 0.7, 0.5]
    fine = steps[-1]
    src = "side" if case == "boss" else "end"

    def energy(h):
        return read(f"{src}-fem-{h}")["energy"]

    ref = reference(case, fine, data)
    for n, prefix in enumerate(prefixes):
        it, u, S, fresh, xyz, station, rho = iga(prefix, data)
        v = fresh & (data[it, 6] == 5)
        U, T = sample(case, ref, it, station, xyz)
        if n == 0:
            for h in steps[:-1]:
                r = reference(case, h, data)
                uc, tc = sample(case, r, it, station, xyz)
                d = report(tc, T, data[it], case)
                d["energy_pct"] = 100 * abs(energy(h) / energy(fine) - 1)
                d["displacement_pct"] = relative(uc[v], U[v])
                if case == "end":
                    d["shelf_pct"] = relative(r["U"][-125:], ref["U"][-125:])
                Path(f"transfer-{case}-ref-{h}.json").write_text(
                    json.dumps(d, indent=2)
                )
                print(case, h, d, flush=True)
        metrics(case, prefix, data, it, u, S, v, xyz, station, U, T, energy(fine))
        if case == "end":
            d = read(prefix + ".report")
            d["shelf_pct"] = relative(
                shelf_field(prefix, ref["P"][-125:]), ref["U"][-125:]
            )
            d["outside_interior"] = int(sum(~ref["inside"][26 * it[v] + station[v]]))
            d["outside_shelf"] = int(sum(~ref["inside"][-125:]))
            d["outside_rail"] = int(sum(~ref["inside"][:-125])) - d["outside_interior"]
            Path(prefix + ".report.json").write_text(json.dumps(d, indent=2))


def run(case):
    p = [f"transfer-{case}-{s}" for s in ("8-6", "12-6", "12-9")]
    if case == "step":
        varying(p, "cubic")
    else:
        compare(case, p)
    for prefix in p:
        limits(prefix)


if __name__ == "__main__":
    for case in sys.argv[1:]:
        run(case)
