"""Numerical common refinement on two audited planar trace meshes.

Work in a common normalized local plane. A has vertical sides and two
x-monotone cubic rails. B has polynomial cubic edges. No chord replacement.
"""

from collections import defaultdict
from fractions import Fraction
import numpy as np
from scipy.interpolate import BPoly, PPoly
from geometry import restriction

from cubic_maps import basis


# Work-unit floating point guards for this experiment, not CAD tolerances.
EPS = 512 * np.finfo(float).eps


def require(ok, message):
    if not ok:
        raise ValueError(message)


def halves():
    return np.array(
        [
            restriction(np.eye(4, dtype=int).tolist(), Fraction(1, 2), side)
            for side in (False, True)
        ],
        float,
    )


def overlaps(a, b):
    return np.all(
        np.maximum(a.min(1), b.min(1)) <= np.minimum(a.max(1), b.max(1)) + EPS, axis=1
    )


def crossings(edges, pairs):
    # Subdivide both cubic hulls together. Known common curves and
    # horizontal edges require only the already listed endpoint events.
    ij = np.array(sorted(pairs), int).reshape(-1, 2)
    a, b = edges[ij[:, 0]], edges[ij[:, 1]]
    common = np.minimum(abs(a - b).max((1, 2)), abs(a - b[:, ::-1]).max((1, 2))) < EPS
    flat = (np.ptp(a[:, :, 1], axis=1) < EPS) & (np.ptp(b[:, :, 1], axis=1) < EPS)
    active = overlaps(a, b) & ~common & ~flat
    ids = np.flatnonzero(active)
    a = a[ids]
    b = b[ids]
    split = halves()
    for _ in range(40):
        if not len(ids):
            break
        require(len(ids) < 200000, "ambiguous or coincident edges")
        u = split @ a[:, None]
        v = split @ b[:, None]
        ok = np.all(
            np.maximum(u.min(2)[:, :, None], v.min(2)[:, None])
            <= np.minimum(u.max(2)[:, :, None], v.max(2)[:, None]) + EPS,
            axis=-1,
        )
        idx, left, r = np.nonzero(ok)
        ids = ids[idx]
        a = u[idx, left]
        b = v[idx, r]
    result = defaultdict(list)
    for j, x in zip(ids, a[:, :, 0].mean(1)):
        result[tuple(ij[j])].append(x)
    return result


def branches(edge):
    if np.ptp(edge[:, 0]) < EPS:
        return []
    pp = PPoly.from_bernstein_basis(BPoly(edge[:, 0, None], [0, 1]))
    roots = pp.derivative().roots(extrapolate=False)
    t = np.unique(np.r_[0.0, roots[(roots > 0) & (roots < 1)], 1.0])
    x = pp(t)
    return [
        (min(x[i], x[i + 1]), max(x[i], x[i + 1]), t[i], t[i + 1], int(x[i + 1] > x[i]))
        for i in range(len(t) - 1)
        if abs(x[i] - x[i + 1]) > EPS
    ]


def height(edges, arcs, x):
    # Vectorized, bracketed inversion on monotone pieces.
    edge = edges[arcs[:, 0].astype(int)]
    lo = arcs[:, 3].copy()
    hi = arcs[:, 4].copy()
    inc = arcs[:, 5].astype(bool)
    coeff = 6 * (edge[:, 1] - edge[:, 2])
    p = edge[:, 0]
    q = 3 * (edge[:, 1] - p)
    r = 3 * (edge[:, 2] - edge[:, 1]) - q
    s = edge[:, 3] - p + coeff / 2
    for _ in range(48):
        t = (lo + hi) * 0.5
        val = p[:, 0] + t * (q[:, 0] + t * (r[:, 0] + t * s[:, 0]))
        left = (val < x) == inc
        lo = np.where(left, t, lo)
        hi = np.where(left, hi, t)
    return p[:, 1] + t * (q[:, 1] + t * (r[:, 1] + t * s[:, 1]))


def boundaries(a, b):
    edges = []
    active = []
    for group in (a, b):
        for p in group:
            ids = []
            for e in (p[:, 0], p[:, -1], p[0], p[-1]):
                if np.ptp(e[:, 0]) > EPS:
                    ids.append(len(edges))
                    edges.append(e)
            active.append(ids)
    edges = np.array(edges)
    return edges, active, [[[i, *r] for r in branches(e)] for i, e in enumerate(edges)]


def intervals(a, b):
    edges, active, arcs = boundaries(a, b)
    lo, hi = a.min((1, 2)), a.max((1, 2))
    lower, h = b.min((1, 2)), b.max((1, 2))
    pairs = list(
        zip(
            *np.nonzero(
                np.all(
                    np.minimum(hi[:, None], h) - np.maximum(lo[:, None], lower) > EPS,
                    axis=2,
                )
            )
        )
    )
    adj = {
        (i, j): [(u, v) for u in active[i] for v in active[len(a) + j]]
        for i, j in pairs
    }
    events = crossings(edges, set(e for value in adj.values() for e in value))
    cuts = []
    pieces = []
    for (i, j), links in adj.items():
        sides = [
            [r for k in active[index] for r in arcs[k]] for index in (i, len(a) + j)
        ]
        xs = [x for side in sides for r in side for x in r[1:3]] + [
            x for e in links for x in events[e]
        ]
        xs = np.sort(xs)
        xs = xs[np.r_[True, np.diff(xs) > 16 * EPS]]
        for x, y in zip(xs, xs[1:]):
            runs = [[r for r in side if r[1] < (x + y) / 2 < r[2]] for side in sides]
            if not all(runs):
                continue
            require(
                len(runs[0]) == 2 and len(runs[1]) % 2 == 0,
                "unpaired vertical crossing",
            )
            cuts.append((i, j, x, y, len(pieces), len(runs[1])))
            pieces.extend(runs[0] + runs[1])
    require(cuts, "no material overlap")
    return edges, np.array(pieces), cuts


def quadrature(a, b, q):
    edges, arcs, cuts = intervals(a, b)
    t, w = np.polynomial.legendre.leggauss(q)
    t = (t + 1) / 2
    w = w / 2
    # Sine transformation clusters near vertical tangencies and regularizes
    # square-root endpoints of the graph branches.
    u = (1 - np.cos(np.pi * t)) / 2
    wu = np.pi / 2 * np.sin(np.pi * t) * w
    start, end = np.array([(x, y) for i, j, x, y, offset, n in cuts]).T
    xx = start[:, None] + (end - start)[:, None] * u
    X = np.repeat(xx, [2 + n for *_, n in cuts], axis=0)
    Y = height(edges, np.repeat(arcs, q, axis=0), X.ravel()).reshape(-1, q)
    result = defaultdict(list)
    for k, (i, j, x, y, o, n) in enumerate(cuts):
        lo, hi = np.sort(Y[o : o + 2], axis=0)
        other = np.sort(Y[o + 2 : o + 2 + n], axis=0)
        for p, r in zip(other[::2], other[1::2]):
            L = np.maximum(lo, p)
            H = np.minimum(hi, r)
            ok = H - L > EPS
            if not ok.any():
                continue
            v = L[ok, None] + (H - L)[ok, None] * t
            wt = (y - x) * wu[ok, None] * (H - L)[ok, None] * w
            result[i, j].append(
                np.column_stack([np.repeat(xx[k, ok], q), v.ravel(), wt.ravel()])
            )
    return {key: np.vstack(blocks) for key, blocks in result.items()}


def evaluate2(h, u):
    p, dp = basis(u[:, 0])
    r, dr = basis(u[:, 1])

    def mul(a, b):
        return (a[:, :, None] * b[:, None, :]).reshape(len(u), 16) @ h

    value = mul(p, r)
    x = value[:, :2] / value[:, 2, None]

    def der(v):
        return (v[:, :2] - v[:, 2, None] * x) / value[:, 2, None]

    return x, der(mul(dp, r)), der(mul(p, dr))


def inverse(h, target, strip=False):
    h = h.reshape(16, 3)
    u = np.full((len(target), 2), 0.5)
    for _ in range(32):
        x, a, b = evaluate2(h, u)
        delta = target - x
        err = abs(delta).max(1)
        m = err > EPS
        if not m.any():
            break
        dx, dy = delta.T
        det = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
        require(np.all(det != 0), "singular trace")
        step = (
            np.column_stack([dx * b[:, 1] - dy * b[:, 0], dy * a[:, 0] - dx * a[:, 1]])
            / det[:, None]
        )
        u[m] = (u[m] + step[m]).clip(0, 1)
    if strip:
        failed = abs(evaluate2(h, u)[0] - target).max(1) > EPS
        if np.any(failed):
            v = u[failed]
            t = target[failed]
            for k in (0, 1):
                lo = np.zeros(len(v))
                hi = np.ones(len(v))
                v[:, k] = lo
                start = evaluate2(h, v)[0][:, k]
                v[:, k] = hi
                inc = evaluate2(h, v)[0][:, k] > start
                for _ in range(52):
                    v[:, k] = (lo + hi) / 2
                    left = (evaluate2(h, v)[0][:, k] < t[:, k]) == inc
                    lo = np.where(left, v[:, k], lo)
                    hi = np.where(left, hi, v[:, k])
            u[failed] = v
    require(
        abs(evaluate2(h, u)[0] - target).max() < 16 * EPS,
        "outside trace or inverse failed",
    )
    return u


def trace_data(controls):
    # Positive weights constant along the first direction, straight sides
    # on rational strips. Each boundary therefore has a polynomial image.
    w = controls[:, :, :, 2]
    require(np.all(w > 0), "nonpositive weight")
    p = controls[:, :, :, :2] / w[..., None]
    require(np.max(np.ptp(w, axis=1)) < EPS * np.max(w), "nonpolynomial rail")
    varied = np.ptp(w, axis=(1, 2)) > EPS * np.max(w, axis=(1, 2))
    require(
        not varied.any() or np.max(np.ptp(p[varied, :, :, 0], axis=2)) < EPS,
        "curved rational side",
    )
    return p


def measures(p):
    # Independently integrate by Green's theorem on each input boundary.
    t, w = np.polynomial.legendre.leggauss(5)
    b, d = basis((t + 1) / 2)
    result = np.zeros((len(p), 3))
    for edge in (p[:, :, 0], p[:, -1], p[:, ::-1, -1], p[:, 0, ::-1]):
        xy = b @ edge
        x, y = xy.transpose(2, 0, 1)
        dy = (d @ edge)[:, :, 1]
        result += np.array([(x * dy) @ w, (x * x * dy) @ w / 2, (x * y * dy) @ w]).T / 2
    return result * np.sign(result[:, :1])


def integrate(a, b, q):
    require(isinstance(q, int) and q >= 3, "invalid order")
    a, b = [np.array(h, float, copy=True) for h in (a, b)]
    for h in (a, b):
        require(
            h.shape[1:] == (4, 4, 3)
            and len(h)
            and np.isfinite(h).all()
            and (h[..., 2] > 0).all(),
            "invalid face",
        )
    xyz = a[:, :, :, :2] / a[:, :, :, 2, None]
    origin = xyz.min((0, 1, 2))
    scale = (xyz.max((0, 1, 2)) - origin).max()
    require(scale > 0, "empty frame")
    for h in (a, b):
        h[..., :2] = (h[..., :2] - h[..., 2, None] * origin) / scale
    p, r = trace_data(a), trace_data(b)
    require(
        np.max(np.ptp(p[:, :, :, 0], axis=2)) < EPS
        and np.min(np.diff(p[:, :, 0, 0], axis=1)) > 0,
        "not a vertical strip",
    )
    Q = quadrature(p, r, q)
    exact = [measures(g) for g in (p, r)]
    sums = [np.zeros_like(e) for e in exact]
    refs = [defaultdict(list), defaultdict(list)]
    for key, v in Q.items():
        area = np.r_[v[:, 2].sum(), v[:, 2] @ v[:, :2]]
        for k, i in enumerate(key):
            sums[k][i] += area
            refs[k][i].append(key)
    stats = []
    params = defaultdict(list)
    for k, h in enumerate((a, b)):
        require(
            len(refs[k]) == len(h) and np.all(exact[k][:, 0] > 0),
            "missing or empty face",
        )
        error = abs(exact[k] - sums[k])
        rel = error / exact[k][:, 0, None]
        require(rel.max() <= 1e-5, "unresolved area or moment")
        stats.append(
            dict(
                faces=len(h),
                area=float(sums[k][:, 0].sum() * scale**2),
                max_relative=float(rel[:, 0].max()),
                relative_L1=float(error[:, 0].sum() / exact[k][:, 0].sum()),
                moment=float(rel[:, 1:].max()),
            )
        )
        for i, keys in refs[k].items():
            points = np.vstack([Q[key][:, :2] for key in keys])
            uv = inverse(h[i], points, strip=(k == 0))
            for key, part in zip(
                keys, np.split(uv, np.cumsum([len(Q[key]) for key in keys])[:-1])
            ):
                params[key].append(part)
    return [(i, j, *params[i, j], v[:, 2] * scale**2) for (i, j), v in Q.items()], stats


def common(ties, charts, front, q, log):
    for k in (2, 1):
        high = int(k == 2)
        aa = [
            cell
            for i, d, side in ties
            if d == k and side == high
            for key, cell in charts[i].items()
            if key[k] == high * max(r[k] for r in charts[i])
        ]
        bb = [
            cell
            for (i, r, d), cell in front.parts.items()
            if (
                d == 0
                if high
                else r == len(front.rk) - 2
                and all(row[-1][1] == front.s.box[1][1] for row in front.s.strips[i])
            )
        ]

        def extract(cells, hi):
            return np.array(
                [
                    h.reshape(4, 4, 4, 4).take(3 * hi, axis=k)[:, :, [0, k, 3]]
                    for _, _, h in cells
                ]
            )

        pieces, stats = integrate(extract(aa, high), extract(bb, 1 - high), q)
        log["rear" if high else "cap"] = dict(
            retained=stats[0],
            collar=stats[1],
            pairs=len(pieces),
            points=sum(len(p[-1]) for p in pieces),
        )
        for i, j, u, v, w in pieces:
            yield (
                k,
                aa[i],
                np.insert(u, k, float(high), axis=1),
                bb[j],
                np.insert(v, k, float(1 - high), axis=1),
                w,
            )
