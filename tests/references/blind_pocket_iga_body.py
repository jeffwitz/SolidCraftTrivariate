#!/usr/bin/env python3
"""Read-only IGA adapter for Rust native_nurbs_body_v1 JSON.

This is independent analysis scratch code; it never edits source bodies or writes
back geometry.  Exact Fraction arithmetic is used for knot/interface checks;
float arithmetic is used only for analysis assembly and quadrature.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from numpy.polynomial.legendre import leggauss


def ratio(x):
    if isinstance(x, list) and len(x) == 2:
        return F(int(x[0]), int(x[1]))
    if isinstance(x, dict):
        if 'numerator' in x and 'denominator' in x:
            return F(int(x['numerator']), int(x['denominator']))
    raise ValueError(f'unsupported exact ratio encoding: {x!r}')


def flat_index(i, j, k, shape):
    return (i * shape[1] + j) * shape[2] + k


@dataclass
class Parent:
    id: str
    degree: tuple[int, int, int]
    knots_exact: tuple[list[F], list[F], list[F]]
    shape: tuple[int, int, int]
    h_exact: np.ndarray

    @classmethod
    def parse(cls, raw):
        p = tuple(map(int, raw['degrees']))
        U = tuple([ratio(x) for x in axis] for axis in raw['knots'])
        shape = tuple(map(int, raw['shape']))
        H = np.array([[F(int(x)) for x in point] for point in raw['controls']], dtype=object).reshape(*shape, 4)
        assert len(raw['controls']) == np.prod(shape)
        return cls(raw['id'], p, U, shape, H)

    def clone(self):
        return Parent(self.id, self.degree, tuple(list(u) for u in self.knots_exact),
                      self.shape, self.h_exact.copy())


def insert_curve_once(P, U, p, u):
    """Boehm insertion on exact homogeneous controls and rational knots."""
    n = len(P) - 1
    k = next(i for i in range(p, n + 1) if U[i] <= u < U[i + 1])
    s = sum(x == u for x in U)
    if s >= p:
        raise ValueError(f'knot multiplicity {s} already reaches degree {p}')
    Q = [None] * (n + 2)
    for i in range(0, k - p + 1): Q[i] = P[i].copy()
    for i in range(k - s + 1, n + 2): Q[i] = P[i - 1].copy()
    for i in range(k - p + 1, k - s + 1):
        den = U[i + p] - U[i]
        alpha = (u - U[i]) / den
        Q[i] = alpha * P[i] + (1 - alpha) * P[i - 1]
    return Q, U[:k + 1] + [u] + U[k + 1:]


def insert_volume_knot(parent, axis, u):
    U = parent.knots_exact[axis]
    p = parent.degree[axis]
    arr = np.moveaxis(parent.h_exact, axis, 0)
    tail = arr.shape[1:]
    flat = arr.reshape(arr.shape[0], -1, 4)
    new = np.empty((flat.shape[0] + 1, flat.shape[1], 4), dtype=object)
    new_U = None
    for line in range(flat.shape[1]):
        q, new_U = insert_curve_once([v.copy() for v in flat[:, line]], U, p, u)
        new[:, line] = q
    new_shape = list(parent.shape); new_shape[axis] += 1
    moved = new.reshape((new.shape[0],) + tail)
    parent.h_exact = np.moveaxis(moved, 0, axis)
    parent.shape = tuple(new_shape)
    axis_knots = list(parent.knots_exact)
    axis_knots[axis] = new_U
    parent.knots_exact = tuple(axis_knots)


def span_intervals(U, p):
    nctrl = len(U) - p - 1
    return [(i, U[i], U[i + 1]) for i in range(p, nctrl) if U[i] < U[i + 1]]


def refine_parent(parent, divisions):
    out = parent.clone()
    original = out.knots_exact
    for axis, (p, U) in enumerate(zip(out.degree, original)):
        breaks = [(a, b) for _, a, b in span_intervals(U, p)]
        for a, b in breaks:
            for j in range(1, divisions):
                insert_volume_knot(out, axis, a + (b - a) * F(j, divisions))
    return out


def quadrature(order):
    x, w = leggauss(order)
    return (x + 1.) * .5, w * .5


def axis_element_data(U, p, order):
    """Per-span active indices and basis values/derivatives at Gauss points."""
    nctrl = len(U) - p - 1
    Uf = np.array([float(x) for x in U])
    spline = BSpline(Uf, np.eye(nctrl), p, extrapolate=False)
    splined = spline.derivative()
    xi, wi = quadrature(order)
    out = []
    for span, a, b in span_intervals(U, p):
        points = a + (b - a) * xi
        Nfull = spline(points)
        Dfull = splined(points)
        active = np.arange(span - p, span + 1, dtype=int)
        out.append({'span': span, 'a': float(a), 'b': float(b), 'active': active,
                    'points': np.asarray(points, dtype=float),
                    'N': np.asarray(Nfull[:, active], dtype=float),
                    'dN': np.asarray(Dfull[:, active], dtype=float),
                    'weights': wi * float(b - a)})
    return out


def build_analysis_mesh(body_path, refinement=1, verbose=True):
    data = json.loads(Path(body_path).read_text())
    parents = {p['id']: refine_parent(Parent.parse(p), refinement) for p in data['parents']}
    dsu = DSU()
    for parent in parents.values():
        for i in range(int(np.prod(parent.shape))): dsu.find((parent.id, i))
    checks = []
    for link in data['interfaces']:
        a, b = link['first'], link['second']
        pa, pb = parents[a['parent']], parents[b['parent']]
        ta, tb = tangent_axes(a['axis']), tangent_axes(b['axis'])
        orient = link['orientation']; swap = orient['swap']
        flips = (orient['flip_first'], orient['flip_second'])
        ia = [active_indices(pa.knots_exact[ta[k]], pa.degree[ta[k]], *map(ratio, a['domain'][k])) for k in range(2)]
        ib = [active_indices(pb.knots_exact[tb[k]], pb.degree[tb[k]], *map(ratio, b['domain'][k])) for k in range(2)]
        mapped = [1, 0] if swap else [0, 1]
        for k in range(2):
            ka, kb = ta[k], tb[mapped[k]]
            if len(ia[k]) != len(ib[mapped[k]]) or pa.degree[ka] != pb.degree[kb]:
                raise ValueError(f"refined trace degree/count mismatch: {pa.id} / {pb.id}")
            alo, ahi = map(ratio, a['domain'][k]); blo, bhi = map(ratio, b['domain'][mapped[k]])
            A = normalized_knot_breaks(pa.knots_exact[ka], alo, ahi)
            B = normalized_knot_breaks(pb.knots_exact[kb], blo, bhi, flips[k])
            if A != B: raise ValueError(f"refined trace knots mismatch: {pa.id} / {pb.id}")
        scale = None
        for i, ai in enumerate(ia[0]):
            for j, aj in enumerate(ia[1]):
                bj0 = len(ib[0]) - 1 - i if flips[0] else i
                bj1 = len(ib[1]) - 1 - j if flips[1] else j
                bi, bj = ib[mapped[0]][bj0], ib[mapped[1]][bj1]
                h_a = boundary_control(pa, a['axis'], a['upper'], ai, aj)
                h_b = boundary_control(pb, b['axis'], b['upper'], bi, bj)
                ratios = [h_a[c] / h_b[c] if h_b[c] else None for c in range(4)]
                valid = [x for x in ratios if x is not None]
                if not valid or any(x != valid[0] for x in valid) or any((h_a[c] == 0) != (h_b[c] == 0) for c in range(4)):
                    raise ValueError(f"refined projective controls mismatch: {pa.id} / {pb.id}")
                if scale is None: scale = valid[0]
                if valid[0] != scale: raise ValueError(f"refined homogeneous gauge mismatch: {pa.id} / {pb.id}")
                ia_idx = local_index(a['axis'], a['upper'], ai, aj, pa.shape)
                ib_idx = local_index(b['axis'], b['upper'], bi, bj, pb.shape)
                dsu.union((pa.id, flat_index(*ia_idx, pa.shape)), (pb.id, flat_index(*ib_idx, pb.shape)))
        checks.append((pa.id, pb.id, len(ia[0])*len(ia[1]), str(scale)))
    roots = {dsu.find(key) for key in dsu.p}
    ids = {root: i for i, root in enumerate(sorted(roots))}
    maps = {p.id: np.array([ids[dsu.find((p.id, i))] for i in range(int(np.prod(p.shape)))], dtype=int).reshape(p.shape)
            for p in parents.values()}
    if verbose:
        print(f"MESH refinement={refinement} parents={len(parents)} interfaces={len(checks)} scalar_dofs={len(roots)}")
        for row in checks: print('TRACE_EXACT', *row)
    return data, parents, maps, checks


def tensor_quadrature_element(parent, axis_elems):
    e0, e1, e2 = axis_elems
    # Tensor products of polynomial basis values and parametric derivatives.
    P = (e0['N'][:, :, None, None] * e1['N'][None, :, :, None] * e2['N'][None, None, :, :]).reshape(-1, int(np.prod([len(e0['active']), len(e1['active']), len(e2['active'])])))
    dP0 = (e0['dN'][:, :, None, None] * e1['N'][None, :, :, None] * e2['N'][None, None, :, :]).reshape(P.shape)
    dP1 = (e0['N'][:, :, None, None] * e1['dN'][None, :, :, None] * e2['N'][None, None, :, :]).reshape(P.shape)
    dP2 = (e0['N'][:, :, None, None] * e1['N'][None, :, :, None] * e2['dN'][None, None, :, :]).reshape(P.shape)
    active = np.array([flat_index(i, j, k, parent.shape)
                       for i in e0['active'] for j in e1['active'] for k in e2['active']], dtype=int)
    H = np.asarray(parent.h_exact, dtype=float).reshape(-1, 4)[active]
    weights = H[:, 3]
    den = P @ weights
    R = P * weights[None, :] / den[:, None]
    dPs = [dP0, dP1, dP2]
    dR = np.empty((len(den), len(weights), 3), dtype=float)
    X = (P @ H[:, :3]) / den[:, None]
    dX = np.empty((len(den), 3, 3), dtype=float)
    for axis, dP in enumerate(dPs):
        dden = dP @ weights
        dR[:, :, axis] = (dP * weights[None, :] - R * dden[:, None]) / den[:, None]
        dX[:, :, axis] = (dP @ H[:, :3] - X * dden[:, None]) / den[:, None]
    J = np.swapaxes(dX, 1, 2)  # physical rows, parametric columns
    det = np.linalg.det(J)
    inv = np.linalg.inv(J)  # parametric rows, physical columns
    grad = np.einsum('qia,qab->qib', dR, inv)
    qweight = (e0['weights'][:, None, None] * e1['weights'][None, :, None] * e2['weights'][None, None, :]).ravel()
    return {'active': active, 'H': H, 'P': P, 'R': R, 'dR': dR, 'grad': grad,
            'X': X, 'J': J, 'det': det, 'weights': qweight}


def tangent_axes(normal):
    return tuple(a for a in range(3) if a != normal)


def active_indices(U, p, lo, hi):
    nctrl = len(U) - p - 1
    return [i for i in range(nctrl) if max(U[i], lo) < min(U[i + p + 1], hi)]


def normalized_knot_breaks(U, lo, hi, flip=False):
    values = [lo] + [u for u in U if lo < u < hi] + [hi]
    out = [(u - lo) / (hi - lo) for u in values]
    return list(reversed([F(1) - x for x in out])) if flip else out


def boundary_control(parent, normal, upper, ti0, ti1):
    idx = [0, 0, 0]
    idx[normal] = parent.shape[normal] - 1 if upper else 0
    idx[tangent_axes(normal)[0]] = ti0
    idx[tangent_axes(normal)[1]] = ti1
    return parent.h_exact[tuple(idx)]


class DSU:
    def __init__(self): self.p = {}
    def find(self, x):
        self.p.setdefault(x, x)
        if self.p[x] != x: self.p[x] = self.find(self.p[x])
        return self.p[x]
    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb: self.p[rb] = ra


def local_index(normal, upper, i, j, shape):
    axes = tangent_axes(normal)
    idx = [0, 0, 0]
    idx[normal] = shape[normal]-1 if upper else 0
    idx[axes[0]], idx[axes[1]] = i, j
    return tuple(idx)


if __name__ == '__main__':
    import argparse, hashlib
    ap = argparse.ArgumentParser(description='Validate exact native NurbsBody interfaces for independent IGA.')
    ap.add_argument('bodies', nargs='+', help='Rust native_nurbs_body_v1 JSON exports')
    ap.add_argument('--refinements', nargs='+', type=int, default=[1, 2, 4, 6])
    args = ap.parse_args()
    for path in args.bodies:
        raw = Path(path).read_bytes()
        print(f'\nBODY {path} SHA256={hashlib.sha256(raw).hexdigest()}')
        data = json.loads(raw)
        print('PARENTS', len(data.get('parents', [])), 'INTERFACES', len(data.get('interfaces', [])))
        for level in args.refinements:
            print('REFINEMENT', level)
            build_analysis_mesh(path, refinement=level, verbose=True)
