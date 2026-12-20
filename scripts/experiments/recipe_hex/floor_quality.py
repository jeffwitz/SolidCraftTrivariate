"""Spectral bounds in square / equilateral frames; no Duffy Jacobian."""

from math import ceil
from functools import lru_cache
import numpy as np
from src.exact.bernstein import Q, split, value
from floor_partition import compare_boundary


@lru_cache(None)
def grid(tri):
    p = np.linspace(0, 1, 33)
    u, v = np.meshgrid(p, p)
    if tri:
        u = u * (1 - v)
    return np.stack((u.ravel(), v.ravel()), axis=1)


def diagnostic(panel, lengths):
    _, j = panel.chart(grid(panel.tri))
    det = np.linalg.det(j)
    if not (det > 0).all():
        raise ValueError("nonpositive sampled determinant")

    def ratios(a):
        b = np.linalg.svd(a, compute_uv=False)
        return np.maximum(b[:, 0, None], lengths) / np.minimum(b[:, 1, None], lengths)

    raw = ratios(j)
    if panel.tri:
        j[:, :, 1] = (2 * j[:, :, 1] - j[:, :, 0]) / np.sqrt(3)
    return ratios(j), raw


def prove(s, tri, lengths, k, depth=16):
    """Use upper S=tr(JᵀJ), lower D=det(JᵀJ) of planar block."""
    mat = s.reshape(-1, 2, 2)
    p, q = mat.transpose(1, 0, 2)
    cross = p[:, 0, None] * q[:, 1] - p[:, 1, None] * q[:, 0]
    low = cross.min()
    det2 = low**2
    if tri:
        S = ((p * p).sum(1) + ((2 * q - p) ** 2).sum(1) / 3).max()
        det2 *= Q(4, 3)
    else:
        S = (mat * mat).sum((1, 2)).max()
    r = k * k
    hi = r * min(lengths) ** 2
    lo = max(lengths) ** 2 / r
    if (
        low > 0
        and (k * S) ** 2 <= det2 * (r + 1) ** 2
        and 2 * hi >= S
        and hi * hi - hi * S + det2 >= 0
        and lo * lo - lo * S + det2 >= 0
        and 2 * lo <= S
    ):
        return 1
    if depth == 0:
        raise ValueError("exhausted spectral proof")
    size = [
        np.max(abs(np.diff(s.astype(float), axis=i)), initial=0.0) for i in range(2)
    ]
    axis = int(np.argmax(size))
    if not size[axis]:
        raise ValueError("constant outside bound")
    return sum(
        prove(np.moveaxis(h, 0, axis), tri, lengths, k, depth - 1)
        for h in split(np.moveaxis(s, axis, 0))
    )


def lower(panel, where, layer):
    # Exact point witness for kappa > integer k. S and D as above.
    a, b = (Q(int(k), 32) for k in (where % 33, where // 33))
    s = panel.slopes
    if panel.tri:
        b = (1 - b) ** (len(panel.a) - 2)
    p, q = value(value(s, a), b)
    S = p @ p + ((2 * q - p) @ (2 * q - p) / 3 if panel.tri else q @ q)
    D = (p[0] * q[1] - p[1] * q[0]) ** 2 * (Q(4, 3) if panel.tri else 1)

    def exceeds(k):
        hi = layer**2 * k * k
        lo = layer**2 / (k * k)
        return (
            (k * S) ** 2 > D * (k * k + 1) ** 2
            or 2 * hi < S
            or hi * hi - hi * S + D < 0
            or 2 * lo > S
            or lo * lo - lo * S + D < 0
        )

    return max([k for k in range(1, 51) if exceeds(k)], default=0)


def measure(parts, lengths):
    tables = [diagnostic(p, lengths.astype(float)) for p in parts]
    eq, raw = np.stack([m[0] for m in tables]), np.stack([m[1] for m in tables])
    i, j, k = map(int, np.unravel_index(eq.argmax(), eq.shape))
    worst = eq.max()
    if worst > 50:
        raise ValueError("sample exceeds budget")
    for target in sorted({ceil(worst), 50}):
        try:
            leaves = sum(prove(p.slopes, p.tri, lengths, target) for p in parts)
            break
        except ValueError:
            if target == 50:
                raise
    return dict(
        sample=worst,
        upper=target,
        lower_strict=lower(parts[i], j, lengths[k]),
        raw=raw.max(),
        layers=eq.max((0, 1)).tolist(),
        leaves=leaves,
        worst_panel=i,
        worst_layer=k,
    )


def candidate(f, key):
    options = []
    if key == "H":
        parts = f.original
    else:
        parts, choices = f.choices(key)
        for group in choices:
            trials = []
            scores = []
            for i, turn in enumerate(group):
                try:
                    hit = measure(turn, f.lengths)
                    trials.append((hit["sample"], i))
                    scores.append(hit)
                except ValueError as ex:
                    scores.append(str(ex))
            if not trials:
                raise ValueError("no certified turn", scores)
            _, i = min(trials)
            parts += group[i]
            options.append(dict(selected=i, tests=scores))
    compare_boundary(f.outer, parts)
    prism = sum(p.tri for p in parts)
    n = len(f.lengths)
    return parts, dict(
        whole=measure(parts, f.lengths),
        caps=measure([p for p in parts if p.turn], f.lengths),
        band=measure([p for p in parts if not p.turn], f.lengths),
        hexes=n * (len(parts) - prism),
        prisms=n * prism,
        options=options,
    )
