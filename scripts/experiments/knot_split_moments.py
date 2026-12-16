"""Physical Q2 volume moments integrated on chart and knot-span pieces.

Experimental alternative to ``physical_grid.moments`` with the same
signature and output: per background voxel, the 125 moments of the local
unit coordinates up to degree four per axis, in mm^3.

Each certified chart cell is handled in its own parameter box:

1. A sub-box whose rational control points (positive Bernstein weights)
   lie in one voxel maps into that voxel by the convex hull property. It is
   integrated by tensor Gauss without binning.
2. Otherwise, the knot planes crossing its control hull are the active
   level sets phi = X_k - p W. If every active phi has Bernstein derivative
   coefficients of one strict sign along a parameter direction, each line
   in that direction meets each plane at most once. Lines are integrated
   between their roots, one voxel per segment (a one-level height-function
   scheme after Saye, SIAM J. Sci. Comput. 37(2), A993-A1019, 2015).
3. Otherwise the sub-box is halved, and at the depth limit it is integrated
   by tensor Gauss with binning, as in the current rule.

Cells that are separable along one grid axis (Amendment 1 of the protocol)
skip steps 1-3 and are integrated as a product in physical grid coordinates
(``separable_moments``).

Coefficients are binary64. The single-voxel test uses a relative margin,
so this is a bounded floating-point classification, not an exact proof.

Known defect, measured in docs/results/knot-split-quadrature.md: the outer
integrals of step 2 are not split where a root leaves a line or where roots
of planes of different axes reorder. On a sub-box whose base spans several
voxels, each voxel's outer integrand is kinked with small support, and the
tensor Gauss rule on the base misplaces volume between voxels. The ``saye``
flag enforces Saye's condition instead, at a large cost. Both ``saye`` and
``ramp`` are post-hoc exploratory variants, not part of the frozen rule.
"""

from math import comb

import numpy as np
from scipy.optimize import brentq

MARGIN = 1e-12


def gauss01(q):
    a, w = np.polynomial.legendre.leggauss(q)
    return (a + 1) * 0.5, w * 0.5


def bernstein(d, x):
    x = np.asarray(x, float)[:, None]
    j = np.arange(d + 1)
    c = np.array([comb(d, i) for i in j], float)
    return c * x**j * (1 - x) ** (d - j)


def bernstein_derivative(d, x):
    out = np.zeros((len(x), d + 1))
    if d:
        b = d * bernstein(d - 1, x)
        out[:, 1:] += b
        out[:, :-1] -= b
    return out


def grid_bernstein(c, frame):
    """Homogeneous Bernstein net of one prepared cell in grid units."""
    deg = np.array(c["field_degrees"])
    xyz = np.array(c["field_xyz"], float)
    w = np.array(c["field_weights"], float)
    g = ((xyz - frame["origin"]) @ frame["axes"]) / frame["h"]
    net = np.column_stack((g * w[:, None], w)).reshape(*(deg + 1), 4)
    for k, d in enumerate(deg):
        to_bernstein = np.linalg.inv(bernstein(d, np.linspace(0, 1, d + 1)))
        moved = np.moveaxis(net, k, 0)
        net = np.moveaxis(np.tensordot(to_bernstein, moved, axes=(1, 0)), 0, k)
    return net


def halve(net, k):
    """De Casteljau split at the parameter midpoint along axis k."""
    cur = np.moveaxis(net, k, 0)
    left, right = [cur[0]], [cur[-1]]
    for _ in range(cur.shape[0] - 1):
        cur = 0.5 * (cur[:-1] + cur[1:])
        left.append(cur[0])
        right.append(cur[-1])
    return (
        np.moveaxis(np.stack(left), 0, k),
        np.moveaxis(np.stack(right[::-1]), 0, k),
    )


def evaluate(net, s):
    """Grid point and Jacobian determinant at local parameters s (N x 3)."""
    deg = np.array(net.shape[:3]) - 1
    b = [bernstein(d, s[:, k]) for k, d in enumerate(deg)]
    db = [bernstein_derivative(d, s[:, k]) for k, d in enumerate(deg)]
    h = np.einsum("na,nb,nc,abcm->nm", b[0], b[1], b[2], net, optimize=True)
    if not np.all(h[:, 3] > 0):
        raise ValueError("invalid homogeneous denominator")
    x = h[:, :3] / h[:, 3:]
    tangents = []
    for k in range(3):
        f = [db[a] if a == k else b[a] for a in range(3)]
        dh = np.einsum("na,nb,nc,abcm->nm", *f, net, optimize=True)
        tangents.append((dh[:, :3] - x * dh[:, 3:]) / h[:, 3:])
    det = np.einsum("ij,ij->i", tangents[0], np.cross(tangents[1], tangents[2]))
    return x, det


def tensor_points(nodes, weights):
    s = np.stack(np.meshgrid(nodes, nodes, nodes, indexing="ij"), -1).reshape(-1, 3)
    w = np.einsum("i,j,k->ijk", weights, weights, weights).ravel()
    return s, w


def accumulate(m, n, x, w, voxel=None):
    """Add w-weighted local monomials; bin by floor unless voxel is given."""
    if voxel is None:
        ijk = np.clip(np.floor(x).astype(int), 0, n - 1)
    else:
        ijk = np.broadcast_to(np.asarray(voxel), x.shape)
    t = x - ijk
    p = np.stack([np.ones_like(t), t, t * t, t**3, t**4], 2)
    contrib = np.einsum("n,na,nb,nc->nabc", w, p[:, 0], p[:, 1], p[:, 2]).reshape(
        len(w), 125
    )
    ids = np.ravel_multi_index(ijk.T, n)
    np.add.at(m, ids, contrib)


def monotone_direction(net, planes):
    """Direction along which every active level set is strictly monotone."""
    best = None
    for d in range(3):
        score = np.inf
        for k, p in planes:
            phi = net[..., k] - p * net[..., 3]
            diff = np.diff(phi, axis=d)
            scale = np.abs(phi).max()
            if np.all(diff > MARGIN * scale):
                score = min(score, diff.min() / scale)
            elif np.all(diff < -MARGIN * scale):
                score = min(score, (-diff).max() / scale)
            else:
                score = None
                break
        if score is not None and (best is None or score > best[1]):
            best = (d, score)
    return None if best is None else best[0]


def full_height(net, d, planes):
    """Saye's condition for the one-level split: every crossing plane belongs
    to the same grid axis and is crossed by every line along d, with strict
    opposite Bernstein signs on the two faces normal to d.  The roots are then
    smooth graphs over the whole base and never reorder, so each voxel's outer
    integrand is smooth."""
    if len({k for k, _ in planes}) > 1:
        return False
    for k, p in planes:
        phi = np.moveaxis(net[..., k] - p * net[..., 3], d, 0)
        lo, hi = phi[0], phi[-1]
        if not ((np.all(lo < 0) and np.all(hi > 0)) or (np.all(lo > 0) and np.all(hi < 0))):
            return False
    return True


def bernstein_value(c, s):
    b = np.array(c, float)
    for _ in range(len(b) - 1):
        b = (1 - s) * b[:-1] + s * b[1:]
    return b[0]


def height_split(net, d, planes, nodes, weights, stats):
    """Points, weights and voxels for one sub-box split along direction d."""
    other = [a for a in range(3) if a != d]
    deg = np.array(net.shape[:3]) - 1
    lines = np.einsum(
        "ia,jb,abcm->ijcm",
        bernstein(deg[other[0]], nodes),
        bernstein(deg[other[1]], nodes),
        np.moveaxis(net, d, 2),
        optimize=True,
    )
    pts, wts = [], []
    for i in range(len(nodes)):
        for j in range(len(nodes)):
            roots = [0.0, 1.0]
            for k, p in planes:
                phi = lines[i, j, :, k] - p * lines[i, j, :, 3]
                if phi[0] * phi[-1] < 0:
                    roots.append(brentq(lambda s: bernstein_value(phi, s), 0, 1, xtol=1e-15))
                    stats["roots"] += 1
            roots = np.unique(roots)
            for lo, hi in zip(roots[:-1], roots[1:]):
                if hi - lo <= 1e-15:
                    continue
                inner = lo + (hi - lo) * nodes
                s = np.empty((len(nodes) + 1, 3))
                s[:, other[0]] = nodes[i]
                s[:, other[1]] = nodes[j]
                s[:-1, d] = inner
                s[-1, d] = 0.5 * (lo + hi)
                pts.append(s)
                wts.append(weights[i] * weights[j] * (hi - lo) * weights)
    return pts, wts


def split_moments(frame, cells, q, max_depth=12, stats=None, separable=True, ramp=False, saye=False):
    n = np.asarray(frame["n"])
    scale = float(np.prod(frame["h"]))
    m = np.zeros((int(np.prod(n)), 125))
    nodes, weights = gauss01(q)
    box_s, box_w = tensor_points(nodes, weights)
    st = dict(points=0, evaluations=0, pure_boxes=0, height_boxes=0,
              fallback_boxes=0, roots=0, fallback_volume_mm3=0.0,
              separable_cells=0, general_cells=0)
    for c in cells:
        net0 = grid_bernstein(c, frame)
        found = separable_axis(net0) if separable else None
        if found is not None:
            separable_moments(net0, *found, n, scale, m, nodes, weights, st, ramp)
            continue
        st["general_cells"] += 1
        stack = [(net0, 0)]
        while stack:
            net, depth = stack.pop()
            if not np.all(net[..., 3] > 0):
                raise ValueError("nonpositive Bernstein weight")
            hull = (net[..., :3] / net[..., 3:]).reshape(-1, 3)
            lo = np.clip(np.floor(hull.min(0) + MARGIN), 0, n - 1).astype(int)
            hi = np.clip(np.floor(hull.max(0) - MARGIN), 0, n - 1).astype(int)
            hi = np.maximum(hi, lo)
            if np.all(lo == hi):
                x, det = evaluate(net, box_s)
                if not np.all(det >= -1e-12 * np.abs(det).max()):
                    raise ValueError("negative chart measure")
                accumulate(m, n, x, box_w * det * scale, lo)
                st["pure_boxes"] += 1
                st["points"] += len(box_w)
                st["evaluations"] += len(box_w)
                continue
            planes = [(k, p) for k in range(3) for p in range(lo[k] + 1, hi[k] + 1)]
            d = monotone_direction(net, planes)
            if d is not None and saye and not full_height(net, d, planes):
                # Post-hoc variant (Amendment 2): without Saye's condition each
                # voxel's outer integrand has kinks or small support, which
                # tensor Gauss on the base does not resolve, so halve instead.
                d = None
            if d is not None:
                pts, wts = height_split(net, d, planes, nodes, weights, st)
                s = np.concatenate(pts)
                x, det = evaluate(net, s)
                if not np.all(det >= -1e-12 * np.abs(det).max()):
                    raise ValueError("negative chart measure")
                at = 0
                for w in wts:
                    seg = slice(at, at + len(w))
                    mid = x[at + len(w)]
                    voxel = np.clip(np.floor(mid).astype(int), 0, n - 1)
                    accumulate(m, n, x[seg], w * det[seg] * scale, voxel)
                    st["points"] += len(w)
                    st["evaluations"] += len(w) + 1
                    at += len(w) + 1
                st["height_boxes"] += 1
                continue
            if depth < max_depth:
                extent = [np.abs(np.diff(net[..., :3] / net[..., 3:], axis=k)).sum(axis=k).max()
                          for k in range(3)]
                stack.extend((half, depth + 1) for half in halve(net, int(np.argmax(extent))))
                continue
            x, det = evaluate(net, box_s)
            w = box_w * det * scale
            accumulate(m, n, x, w)
            st["fallback_boxes"] += 1
            st["fallback_volume_mm3"] += float(w.sum())
            st["points"] += len(w)
            st["evaluations"] += len(w)
    if stats is not None:
        stats.update(st)
    return m, st["points"]


SEPARABLE_TOL = 1e-9
_SAMPLES = np.stack(
    np.meshgrid(*[np.linspace(0, 1, 5)] * 3, indexing="ij"), -1
).reshape(-1, 3)


def separable_axis(net):
    """(parameter direction, grid axis) when one parameter alone drives one axis."""
    x, _ = evaluate(net, _SAMPLES)
    x = x.reshape(5, 5, 5, 3)
    for a in range(3):
        for k in range(3):
            moved = np.moveaxis(x, a, 0)
            if np.abs(moved[..., k] - moved[:, :1, :1, k]).max() > SEPARABLE_TOL:
                continue
            rest = [j for j in range(3) if j != k]
            if np.abs(moved[..., rest] - moved[:1, ..., rest]).max() <= SEPARABLE_TOL:
                return a, k
    return None


def to_power(c):
    """Univariate Bernstein coefficients to increasing power coefficients."""
    d = len(c) - 1
    out = np.zeros(d + 1)
    for j, cj in enumerate(c):
        for i in range(j, d + 1):
            out[i] += cj * comb(d, j) * comb(d - j, i - j) * (-1) ** (i - j)
    return out


def roots01(power):
    """Real roots in [0, 1] of an increasing power polynomial, polished."""
    p = np.trim_zeros(np.asarray(power, float), "b")
    if len(p) < 2:
        return []
    scale = np.abs(p).max()
    out = []
    for r in np.roots(p[::-1]):
        if abs(r.imag) > 1e-7 or not -1e-9 <= r.real <= 1 + 1e-9:
            continue
        t = min(1.0, max(0.0, r.real))
        dp = np.polynomial.polynomial.polyder(p)
        for _ in range(3):
            g = np.polynomial.polynomial.polyval(t, dp)
            if g == 0:
                break
            t = min(1.0, max(0.0, t - np.polynomial.polynomial.polyval(t, p) / g))
        if abs(np.polynomial.polynomial.polyval(t, p)) <= 1e-9 * scale:
            out.append(t)
    return out


def _value(p, t):
    return np.polynomial.polynomial.polyval(t, p)


def region_moments(curves, n1, n2, nodes, weights, stats, ramp=False):
    """Moments of a curved quadrilateral clipped to unit columns, grid units.

    curves: four (d+1, 3) homogeneous Bernstein arrays (x, y, w) bounding
    the image of the unit square. Slices along x; returns {(p, q): 5x5}.
    """
    power = []
    crit = []
    for c in curves:
        pts = c[:, :2] / c[:, 2:]
        crit += [pts[0, 0], pts[-1, 0]]
        if np.ptp(pts, axis=0).max() < 1e-12:
            continue
        px, py, pw = (to_power(c[:, i]) for i in range(3))
        power.append((px, py, pw))
        P = np.polynomial.polynomial
        extrema = P.polysub(P.polymul(P.polyder(px), pw), P.polymul(px, P.polyder(pw)))
        crit += [_value(px, t) / _value(pw, t) for t in roots01(extrema)]
        lo, hi = pts[:, 1].min(), pts[:, 1].max()
        for q in range(int(np.floor(lo)) + 1, int(np.ceil(hi))):
            crit += [_value(px, t) / _value(pw, t) for t in roots01(P.polysub(py, q * pw))]
    xmin, xmax = min(crit), max(crit)
    crit += [float(p) for p in range(int(np.floor(xmin)) + 1, int(np.ceil(xmax)))]
    crit = np.unique(np.round(np.array(crit), 13))
    out = {}
    powers = np.arange(5)
    for a, b in zip(crit[:-1], crit[1:]):
        if b - a <= 1e-12:
            continue
        p = int(np.clip(np.floor(0.5 * (a + b)), 0, n1 - 1))
        if ramp:
            # Post-hoc variant (Amendment 2): cubic sigmoidal substitution.
            # A vertical tangent at an interval end gives a square-root chord,
            # which becomes analytic after x - a ~ s^2.
            xs = a + (b - a) * (3 * nodes**2 - 2 * nodes**3)
            ws = (b - a) * 6 * nodes * (1 - nodes) * weights
        else:
            xs, ws = a + (b - a) * nodes, (b - a) * weights
        for xg, wx in zip(xs, ws):
            ys = []
            for px, py, pw in power:
                for t in roots01(np.polynomial.polynomial.polysub(px, xg * pw)):
                    ys.append(_value(py, t) / _value(pw, t))
                    stats["roots"] += 1
            ys = np.sort(ys)
            if len(ys) % 2:
                keep = np.r_[True, np.diff(ys) > 1e-10]
                ys = ys[keep]
            if len(ys) % 2:
                raise ValueError("odd number of boundary crossings")
            tx = (xg - p) ** powers
            for y0, y1 in zip(ys[0::2], ys[1::2]):
                cuts = [y0] + [float(q) for q in range(int(np.floor(y0)) + 1, int(np.ceil(y1))) if y0 < q < y1] + [y1]
                for c0, c1 in zip(cuts[:-1], cuts[1:]):
                    q = int(np.clip(np.floor(0.5 * (c0 + c1)), 0, n2 - 1))
                    yy = c0 + (c1 - c0) * nodes
                    wy = (c1 - c0) * weights
                    ty = (yy[:, None] - q) ** powers
                    out[(p, q)] = out.get((p, q), 0) + wx * np.outer(tx, wy @ ty)
                    stats["points_2d"] += len(nodes)
    return out


def interval_moments(lo, hi, n, nodes, weights, stats):
    lo, hi = min(lo, hi), max(lo, hi)
    cuts = [lo] + [float(p) for p in range(int(np.floor(lo)) + 1, int(np.ceil(hi))) if lo < p < hi] + [hi]
    out = {}
    powers = np.arange(5)
    for a, b in zip(cuts[:-1], cuts[1:]):
        r = int(np.clip(np.floor(0.5 * (a + b)), 0, n - 1))
        z = a + (b - a) * nodes
        out[r] = out.get(r, 0) + ((b - a) * weights) @ ((z[:, None] - r) ** powers)
        stats["points_1d"] += len(nodes)
    return out


def separable_moments(net, a, k, n, scale, m, nodes, weights, st, ramp=False):
    """Product integration of a separable cell in physical grid coordinates."""
    rest = [j for j in range(3) if j != k]
    axial = np.moveaxis(net, a, 0)[:, 0, 0]
    z0, z1 = axial[0, k] / axial[0, 3], axial[-1, k] / axial[-1, 3]
    local = dict(points_1d=0, points_2d=0, roots=0)
    mz = interval_moments(z0, z1, n[k], nodes, weights, local)
    section = np.take(net, 0, axis=a)[..., rest + [3]]
    curves = [section[0], section[-1], section[:, 0], section[:, -1]]
    m2 = region_moments(curves, n[rest[0]], n[rest[1]], nodes, weights, local, ramp)
    for (p, q), mxy in m2.items():
        for r, mr in mz.items():
            ijk = np.zeros(3, int)
            ijk[rest[0]], ijk[rest[1]], ijk[k] = p, q, r
            block = np.einsum("ab,c->abc", mxy, mr)
            order = [rest[0], rest[1], k]
            block = np.transpose(block, np.argsort(order))
            m[np.ravel_multi_index(ijk, n)] += scale * block.ravel()
    st["separable_cells"] += 1
    st["points"] += local["points_2d"] * local["points_1d"]
    st["evaluations"] += local["points_2d"] + local["points_1d"]
    st["roots"] += local["roots"]
