"""Factored alternative: a cubical shell wholly inside a crossing hexahedron."""

from itertools import product
import numpy as np
from src.exact.bernstein import Q, basis
from src.exact.box_bounds import certify, corner_det
from crossing import Block
from facecheck import Incidence, kind
from annulus import jacobian


def shell():
    # F = parent ∘ component. Each control here is in parent coordinates.
    # Subtracting the centre, maximal absolute coordinate selects a unique
    # frustum off its ties. Ties are shared faces, edges or vertices.
    cube = np.array(list(product([Q(0), Q(1)], repeat=3))).reshape(2, 2, 2, 3)
    center = (1 + cube) / 3
    rows = []

    def add(key, p, exterior):
        a = np.full((2, 2, 2, 4), Q(1), dtype=object)
        a[..., :3] = p
        if corner_det(a) < 0:
            a = a[::-1]
        rows.append(Block(key, a, exterior))

    add(("center",), center, {})
    for i, hi in product(range(3), (0, 1)):
        f = np.stack([layer.take(hi, axis=i) for layer in (center, cube)], axis=2)
        add(("wall", i, hi), f, {(2, 1): "parent"})
    return rows


def check(parent, sub):
    # Sample P'(G) G' independently, including corners. The check is
    # deliberately separate from the analytic submultiplicative bound.
    assert np.all(parent[..., 3] == 1)
    ctrl = parent[..., :3].astype(float)
    p = sub.net[..., :3].astype(float)
    samples = np.linspace(0, 1, 3)
    j = jacobian(sub.net.astype(float), samples).reshape(-1, 3, 3)

    def ev(net, pts):
        w = [
            np.array([basis(n - 1, float(t)) for t in col], float)
            for n, col in zip(net.shape, pts.T)
        ]
        return np.einsum("pi,pj,pk,ijkd->pd", *w, net, optimize=True)

    coords = ev(p, np.array(list(product(samples, repeat=3))))
    slopes = [
        ev((n - 1) * np.diff(ctrl, axis=i), coords)
        for i, n in enumerate(ctrl.shape[:3])
    ]
    result = np.stack(slopes, axis=-1) @ j
    assert np.linalg.det(result).min() > 0
    return float(np.linalg.cond(result).max())


def option(parent):
    assert {kind(t) for t in parent.boundary.values()} == {"through", "lateral"}
    # Target κ_F<=9 on this parent, not a relaxation of the mesh threshold.
    d, k, _ = certify(parent.net, kappa=9)
    inc = Incidence()
    worst = 0
    for sub in shell():
        inc.add(sub)
        worst = max(worst, check(parent.net, sub))
    count, _ = inc.close()
    assert count == {"parent": 6} and inc.pairs == 18
    for _, _, f, _ in inc.external.values():
        x = f[..., :3].reshape(-1, 3)
        assert ((x == 0) | (x == 1)).all() and (x.max(0) == x.min(0)).sum() == 1
    # Reference frustum height D=1/3, tangential scale L between D and 1.
    # ||J||²||J^-1||² <= (3D²+2L²)(1/D²+4/L²), convex in (L/D)^2.
    bound = float(k * Q(91, 3)) ** 0.5
    assert worst <= bound <= 50
    return dict(
        parent=parent.key,
        added=6,
        internal_pairs=18,
        child_bound=bound,
        child_sampled=worst,
        det_lower=float(d / 27),
    )
