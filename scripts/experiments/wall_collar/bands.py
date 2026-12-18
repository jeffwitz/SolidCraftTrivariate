"""Nonoverlapping interior bands, NOT a reconstruction of the crossing."""

from dataclasses import dataclass
from fractions import Fraction as F
from geometry import build, require, sketch


@dataclass(frozen=True)
class Band:
    owner: str
    section: object
    depth: tuple
    # Right-handed frame, each local direction given as signed world axis.
    axes: tuple

    def world(self, point):
        out = [None] * 3
        for i, x in zip(self.axes, point, strict=True):
            out[abs(i) - 1] = x if i > 0 else -x
        return tuple(out)


def limits(entities, j):
    q = [p[j] for s in sketch(entities) for p in s.points]
    return min(q), max(q)


def bands(stock, top_reserve, through, side, penetration, level=3):
    """Stock in oriented sketch frame. Side enters at minimum Y and goes +Y.

    Call only on a known pair of subtractive sweeps with reserved top band.
    The caller owns the identities and positions in this common local frame.
    """
    (x0, x1), (y0, y1), (z0, z1) = stock
    require(
        all(
            type(v) in (int, F)
            for v in (x0, x1, y0, y1, z0, z1, top_reserve, penetration)
        ),
        "inexact extent",
    )
    require(top_reserve >= 0 and 0 < penetration <= y1 - y0, "invalid extents")
    z1 -= top_reserve
    a, b = limits(side, 1)
    c, d = limits(through, 1)
    require(z0 < a < b < z1 and y0 < c < d < y1, "unclear separator")
    # Conservative planes outside both control hulls. Leave the core unfilled.
    low, high = F(z0 + a, 2), F(z1 + b, 2)
    first = build(through, ((x0, x1), (y0, y1)), level)
    # Extend to the first through-wall control hull, keeping even the
    # outgoing radial handle behind the plane for a future continuation.
    guard = min(row[r][1] for strip in first.strips for row in strip for r in range(4))
    front = min(y0 + penetration, guard)
    require(
        y0 < front < min(row[0][1] for strip in first.strips for row in strip),
        "no front band",
    )
    second = build(side, ((x0, x1), (low, high)), level)
    return (
        Band("through", first, (z0, low), (1, 2, 3)),
        Band("through", first, (high, z1), (1, 2, 3)),
        Band("side", second, (-front, -y0), (1, 3, -2)),
    )
