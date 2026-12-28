"""One-sided physical probes for the step and pocket in fixed physical frames."""

import numpy as np, json, sys
from pathlib import Path
from study import evaluate, vm, element_controls, grid
from fem import Reference


def probes(case, trial=False):
    groups = []

    def add(j, k, v, w, kind):
        v, w = np.broadcast_arrays(v, w)
        if j == 2:
            r = 10 - 5 * v
            z = [0, 3, 7][k] + [3, 4, 4][k] * w
        if j == 0:
            r = 16 - 4 * v
            z = 3 * w if k == 0 else 3 + 2 * w
        if j == 1:
            s = 1 - v
            r0 = 10 + 2 * s * (1 + s) / (1 + s * s)
            if k == 0:
                r = r0
                z = 3 * w
            else:
                r = r0 + (10 + 4 * s * s / (1 + s * s) - r0) * w
                z = 3 + (4 - 4 * s / (1 + s * s)) * w
        groups.append(
            np.column_stack(
                [
                    np.full(len(r), j),
                    np.full(len(r), k),
                    v,
                    w,
                    r,
                    z,
                    np.full(len(r), kind),
                ]
            )
        )

    # Include all transverse knot sides on the fillet.
    from recipe import cuts, clustered, candidate

    resolution = [(n, 2) for n in (1, 2, 3, 4, 6, 8)] + [
        (n, 3) for n in (6, 8, 16, 24, 32, 48)
    ]
    knots = np.unique([float(1 - t) for n, g in resolution for t, _ in cuts(n, g)])
    knots = np.unique(
        np.r_[
            knots,
            [float(x) for n in (6, 8, 10, 12, 24, 36) for _, x in clustered(n, 0)],
        ]
    )
    if trial:
        knots = np.unique(
            np.r_[knots, [float(x) for n in (8, 16, 20) for _, x in candidate(n, 0)]]
        )
    if trial == "cubic":
        from cubic import clustered as graded

        knots = np.unique(
            np.r_[knots, [float(x) for n in (4, 6, 8, 12, 16) for _, x in graded(n, 0)]]
        )
    s = np.unique(
        np.r_[
            np.tan(
                np.radians(
                    np.r_[
                        0.0001,
                        0.001,
                        0.01,
                        0.1,
                        0.5,
                        1,
                        2.5,
                        5,
                        np.arange(0.1, 90.01, 0.1),
                    ]
                )
                / 2
            ),
            knots,
        ]
    )
    add(1, 1, 1 - s, 1.0, 0)
    d = np.unique(
        np.r_[
            np.geomspace(0.000004, 1.0, 81),
            0.0004,
            0.04,
            np.arange(1, 201) / 200,
            4 * knots[knots <= 0.25],
        ]
    )
    wall = np.unique(
        np.r_[d, np.geomspace(0.000004, 1.0, 501), np.arange(1, 1001) / 1000]
    )
    add(1, 1, 1.0, 1 - wall / 4, 1)
    add(2, 1, 0.0, 1 - wall / 4, 2)
    # R=distance from the contact. Resolve paths through the cusp at an exact distance.
    for a in [0.1, 0.25, 0.5, 0.75, 0.9]:
        ds = d / 4
        for _ in range(14):
            v = ds * a
            w = 1 - ds * (1 - a)
            r = 2 * v * (1 + v) / (1 + v * v) * (1 - w) + 4 * v * v / (1 + v * v) * w
            z = (4 - 4 * v / (1 + v * v)) * w - 4
            ds *= d / np.hypot(r, z)
        add(1, 1, 1 - v, w, 3)
        assert (
            abs(np.linalg.norm(groups[-1][:, 4:6] - [10, 7], axis=1) - d).max() < 1e-10
        )
    for ang in np.linspace(0, np.pi / 2, 13):
        add(2, 1, d * np.sin(ang) / 5, 1 - d * np.cos(ang) / 4, 4)
        add(2, 2, d * np.sin(ang) / 5, d * np.cos(ang) / 4, 4)
    rng = np.random.default_rng(20261226)
    for j in range(3):
        for k in range(3 if j == 2 else 2):
            add(j, k, *rng.uniform(0.02, 0.98, (2, 125)), 5)
    if case == "pocket":
        for k in range(2):
            add(0, k, *rng.uniform(0.02, 0.98, (2, 125)), 5)
            groups[-1][:, 0] = 3
    return np.vstack(groups)


def reference(h, data, case):
    r = Reference(h, case)
    U, S = r(data[:, 4:6])
    T = np.zeros((len(data), 3, 3))
    T[:, 0, 0], T[:, 1, 1], T[:, 2, 2], T[:, 0, 1] = S.T
    T[:, 1, 0] = T[:, 0, 1]
    U = np.column_stack([U, np.zeros(len(U))])
    return U, T


def iga(prefix, data, stations=13):
    cfg = json.load(open(prefix + ".json"))
    solution = np.load(prefix + ".npz")
    case = cfg["case"]

    pocket = case in ("boss", "pocket")
    parts, X = grid(cfg)
    assert np.max(abs(solution["X"] - X)) < 1e-11
    U = solution["U"]
    chunks = []
    seen = np.zeros((len(data), 2, stations), bool)
    for H, ids, x, corner, load, (i, j, k, u, v, w) in parts:
        if case == "end" and i == 2:
            continue
        a, b = map(float, v)
        c, d = map(float, w)
        take = np.flatnonzero(
            (data[:, 0] == j)
            & (data[:, 1] == k)
            & (data[:, 2] >= a - 1e-13)
            & (data[:, 2] <= b + 1e-13)
            & (data[:, 3] >= c - 1e-13)
            & (data[:, 3] <= d + 1e-13)
        )
        if not len(take):
            continue
        start, end = map(float, u)
        ang = np.flatnonzero(
            (np.arange(stations) / (stations - 1) >= start - 1e-13)
            & (np.arange(stations) / (stations - 1) <= end + 1e-13)
        )
        if not len(ang):
            continue
        it = np.repeat(take, len(ang))
        jt = np.tile(ang, len(take))
        us = (jt / (stations - 1) - start) / (end - start)
        x, field = element_controls(H, x, U[ids])
        P, V, S = evaluate(
            H, x, us, (data[it, 2] - a) / (b - a), (data[it, 3] - c) / (d - c), field
        )
        rot = np.zeros_like(S)
        rot[:, 1, 2] = 1
        if pocket:
            rho = np.linalg.norm(P[:, :2], axis=1)
            rot[:, 0, :2] = P[:, :2] / rho[:, None]
            rot[:, 2, 0] = -rot[:, 0, 1]
            rot[:, 2, 1] = rot[:, 0, 0]
            m = 20 - rho if case == "pocket" else rho
        else:
            rot[:, 0, 0] = rot[:, 2, 1] = 1
            m = P[:, 0]
            rho = m
        if not (case == "pocket" and j in [0, 3]):
            assert abs(m - data[it, 4]).max() < 1e-9
        assert abs(P[:, 2] - data[it, 5]).max() < 1e-9
        isnew = ~seen[it, i, jt]
        seen[it, i, jt] = True
        chunks.append(
            (
                it,
                (rot @ V[..., None])[..., 0],
                rot @ S @ rot.transpose(0, 2, 1),
                isnew,
                P,
                jt + stations * i,
                rho,
            )
        )
    assert seen[data[:, 0] != 3].all()
    assert seen[data[:, 0] == 3, 0].all()
    return [np.concatenate(a) for a in zip(*chunks)]


def gap(S, T):
    peak = abs(T).max()
    return [100 * abs(abs(S).max() - peak) / peak, 100 * abs(S - T).max() / peak]


def report(S, T, rows, case):
    arc = rows[:, 6] == 0
    region = rows[:, 6] < 5
    theta = np.arctan2(7 - rows[arc, 5], 12 - rows[arc, 4])
    tang = np.column_stack([np.sin(theta), -np.cos(theta)])

    if case == "pocket":
        tang[:, 0] *= -1

    def ts(A):
        return np.einsum("ni,nij,nj->n", tang, A[arc, :2, :2], tang)

    scale = abs(T[region]).max()
    return dict(
        tensor=gap(S[region], T[region]),
        vm=gap(vm(S[region]), vm(T[region])),
        tangent=gap(ts(S), ts(T)),
        by_group=[
            100 * abs(S[rows[:, 6] == i] - T[rows[:, 6] == i]).max() / scale
            for i in range(5)
        ],
    )


def run(case, prefixes, trial=False):
    data = probes(case, trial)
    pocket = case == "pocket"
    grid = data.copy()
    if pocket:
        grid[:, 4] = 20 - grid[:, 4]
    # The centre square and the transition have angle-dependent radii.
    # Collect their physical coordinates at the same coarse parametric stations.
    g = (grid[:, 0] == 0) | (grid[:, 0] == 3)
    if pocket:
        ix, _, _, fresh, _, station, radius = iga(case + "-12-6", data[g])
        ids = np.flatnonzero(g)[ix[fresh]]
        extra = grid[ids].copy()
        extra[:, 4] = radius[fresh]
        lookup = np.zeros((len(data), 26), int)
        lookup[ids, station[fresh]] = len(data) + np.arange(len(ids))
        grid = np.vstack([grid, extra])
        grid[g.nonzero()[0], 4] = 1
    U, T = reference(0.0125, grid, case)
    fine = json.load(open(case + "-fem-0.0125.json"))["energy"]
    for h in (0.05, 0.025):
        u, t = reference(h, grid, case)
        a = report(t[: len(data)], T[: len(data)], data, case)
        a["energy_pct"] = 100 * abs(
            json.load(open(f"{case}-fem-{h}.json"))["energy"] / fine - 1
        )
        ii = np.flatnonzero(data[:, 6] == 5)
        ids = np.repeat(ii, 26)
        if pocket:
            stations = np.tile(np.arange(26), len(ii))
            m = g[ids]
            ids[m] = lookup[ids[m], stations[m]]
            ids = ids[ids != 0]
        a["displacement_pct"] = (
            100 * np.linalg.norm(u[ids] - U[ids]) / np.linalg.norm(U[ids])
        )
        Path(
            f"{case}-ref-{h}.json" if trial != "cubic" else f"{case}-p3-ref-{h}.json"
        ).write_text(json.dumps(a, indent=2))
        print("FEM", h, a, flush=True)
    for prefix in prefixes:
        it, u, S, unique, xyz, station, rho = iga(prefix, data)
        v = unique & (data[it, 6] == 5)
        refidx = it.copy()
        if pocket:
            mask = g[it]
            refidx[mask] = lookup[it[mask], station[mask]]
        assert abs(rho - grid[refidx, 4]).max() < 1e-8
        metrics(case, prefix, data, it, u, S, v, xyz, station, U[refidx], T[it], fine)


def metrics(case, prefix, data, it, u, S, v, xyz, station, U, T, fine):
    frame = "rzt" if case in ("pocket", "boss") else "xzy"
    out = report(S, T, data[it], case)
    region = data[it, 6] < 5
    pk = abs(T[region]).max()
    out["ends_pct"] = [
        100 * abs(S[e] - T[e]).max() / pk
        for e in [region & (station == 0), region & (station == 25)]
    ]
    d = 7 - data[it, 5]
    for group in (1, 2):
        subset = data[it, 6] == group
        dist, j = np.unique(d[subset], return_inverse=True)
        err = np.zeros(len(dist))
        np.maximum.at(err, j, 100 * abs(S[subset] - T[subset]).max((1, 2)) / pk)
        if group == 1:
            tab = [dist, err]
        else:
            tab.append(err)
    np.savetxt(
        prefix + ".wall.csv",
        np.column_stack(tab),
        delimiter=",",
        header="depth_mm,strip_pct,post_pct",
    )

    def point(t):
        return dict(
            xyz_mm=xyz[t].tolist(),
            station=int(station[t]),
            group=int(data[it[t], 6]),
            distance_mm=float(np.linalg.norm(data[it[t], 4:6] - [10, 7])),
        )

    def maximum(A):
        t = np.argmax(np.where(region, abs(A), -1))
        return dict(**point(t), signed_MPa=float(A[t]))

    out["components"] = {}
    for i, j in zip(*np.triu_indices(3)):
        key = frame[i] + frame[j]
        a, b = S[:, i, j], T[:, i, j]
        out["components"][key] = dict(
            iga=maximum(a), reference=maximum(b), error=maximum(a - b)
        )
    ix = np.flatnonzero(region)
    k, i, j = np.unravel_index(abs(S[ix] - T[ix]).argmax(), S[ix].shape)
    t = ix[k]
    out["worst"] = dict(
        **point(t),
        component=frame[i] + frame[j],
        iga=S[t, i, j],
        fem=T[t, i, j],
    )
    if out["worst"]["group"] == 1:
        adjacent = (
            (data[it, 6] == 2) & (station == station[t]) & (np.abs(d - d[t]) < 1e-12)
        )
        assert np.any(adjacent) and np.max(np.abs(xyz[adjacent] - xyz[t])) < 1e-8
        out["opposite_at_worst_pct"] = 100 * abs(S[adjacent] - T[adjacent]).max() / pk
    near = (data[it, 6] == 0) & (data[it, 5] >= 7 - 2 * np.sin(np.deg2rad(5)) - 1e-12)
    out["first5_tensor_pct"] = 100 * abs(S[near] - T[near]).max() / abs(T[region]).max()
    out["energy_pct"] = 100 * abs(
        json.load(open(prefix + ".json"))["energy"] / fine - 1
    )
    out["displacement_pct"] = 100 * np.linalg.norm((u - U)[v]) / np.linalg.norm(U[v])
    print(prefix, {k: v for k, v in out.items() if k != "components"}, flush=True)
    Path(prefix + ".report.json").write_text(json.dumps(out, indent=2))


def varying(prefixes, trial=False):
    from fourier import fields, reconstruct

    data = probes("step", trial)
    refs = {}
    for h in (0.05, 0.025, 0.0125):
        refs[h] = (reference(h, data, "step"), fields(h, data[:, 4:6]))

    def energy(h):
        return json.load(open(f"vary-fem-{h}.json"))["energy"]

    for number, prefix in enumerate(prefixes):
        it, u, S, unique, xyz, station, rho = iga(prefix, data)
        v = unique & (data[it, 6] == 5)
        U, T = reconstruct(*refs[0.0125], it, xyz[:, 1])
        if not number:
            for h in (0.05, 0.025):
                uc, tc = reconstruct(*refs[h], it, xyz[:, 1])
                a = report(tc, T, data[it], "step")
                a["energy_pct"] = 100 * abs(energy(h) / energy(0.0125) - 1)
                a["displacement_pct"] = (
                    100 * np.linalg.norm((uc - U)[v]) / np.linalg.norm(U[v])
                )
                Path(
                    f"vary-ref-{h}.json"
                    if trial != "cubic"
                    else f"vary-p3-ref-{h}.json"
                ).write_text(json.dumps(a, indent=2))
                print("vary FEM", h, a, flush=True)
        metrics("step", prefix, data, it, u, S, v, xyz, station, U, T, energy(0.0125))


if __name__ == "__main__":
    case = sys.argv[1]
    names = [case + "-" + x for x in sys.argv[2:]]
    if case == "vary":
        varying(names)
    else:
        run(case, names)
