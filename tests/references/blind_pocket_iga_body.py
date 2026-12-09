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
    if s > p:
        raise ValueError(f'knot multiplicity {s} already reaches full multiplicity {p + 1}')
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


def elevate_linear_axis(parent, axis):
    """Exactly elevate one degree-1 tensor direction to degree 2."""
    if parent.degree[axis] != 1: return
    original = parent.knots_exact[axis]
    internal = sorted(set(u for u in original if original[0] < u < original[-1]))
    for u in internal:
        while sum(x == u for x in parent.knots_exact[axis]) < 2:
            insert_volume_knot(parent, axis, u)
    U = parent.knots_exact[axis]
    spans = span_intervals(U, 1)
    arr = np.moveaxis(parent.h_exact, axis, 0)
    tail = arr.shape[1:]
    flat = arr.reshape(arr.shape[0], -1, 4)
    elevated = np.empty((2*len(spans)+1, flat.shape[1], 4), dtype=object)
    for line in range(flat.shape[1]):
        controls=[]
        for _, a, b in spans:
            i = next(k for k in range(1, len(U)-1) if U[k] == a and U[k+1] == b)
            p0, p1 = flat[i-1,line], flat[i,line]
            quad=[p0.copy(), (p0+p1)/2, p1.copy()]
            controls.extend(quad if not controls else quad[1:])
        elevated[:,line] = controls
    breaks = sorted(set([U[0], U[-1]] + [x for x in U if U[0] < x < U[-1]]))
    new_U = [breaks[0]]*3
    for u in breaks[1:-1]: new_U.extend([u,u])
    new_U.extend([breaks[-1]]*3)
    shape=list(parent.shape); shape[axis]=elevated.shape[0]
    parent.h_exact=np.moveaxis(elevated.reshape((elevated.shape[0],)+tail),0,axis)
    parent.shape=tuple(shape)
    degrees=list(parent.degree); degrees[axis]=2; parent.degree=tuple(degrees)
    knots=list(parent.knots_exact); knots[axis]=new_U; parent.knots_exact=tuple(knots)


def elevate_geometry_to_quadratic(parent):
    out=parent.clone()
    for axis in range(3): elevate_linear_axis(out,axis)
    return out


def basis_exact_degree(U, degree, t):
    values=[F(0)]*(len(U)-1)
    domain_end=U[len(U)-degree-1]
    span=None
    if t == domain_end:
        candidates=[i for i in range(len(U)-1) if U[i] < U[i+1] and U[i+1] == t]
        if candidates: span=candidates[-1]
    if span is None:
        candidates=[i for i in range(len(U)-1) if U[i] <= t < U[i+1]]
        if candidates: span=candidates[0]
    if span is None: raise ValueError(f'parameter {t} is outside exact knot domain')
    values[span]=F(1)
    for k in range(1,degree+1):
        next_values=[F(0)]*(len(values)-1)
        for i in range(len(next_values)):
            left_den=U[i+k]-U[i]
            right_den=U[i+k+1]-U[i+1]
            if left_den: next_values[i]+=(t-U[i])/left_den*values[i]
            if right_den: next_values[i]+=(U[i+k+1]-t)/right_den*values[i+1]
        values=next_values
    low=basis_exact_degree_values(U,degree-1,t)
    deriv=[]
    for i in range(len(U)-degree-1):
        left_den=U[i+degree]-U[i]
        right_den=U[i+degree+1]-U[i+1]
        left=degree*low[i]/left_den if left_den else F(0)
        right=degree*low[i+1]/right_den if right_den else F(0)
        deriv.append(left-right)
    return values,deriv


def basis_exact_degree_values(U, degree, t):
    values=[F(0)]*(len(U)-1)
    domain_end=U[len(U)-degree-1]
    span=None
    if t == domain_end:
        candidates=[i for i in range(len(U)-1) if U[i] < U[i+1] and U[i+1] == t]
        if candidates: span=candidates[-1]
    if span is None:
        candidates=[i for i in range(len(U)-1) if U[i] <= t < U[i+1]]
        if candidates: span=candidates[0]
    if span is None: raise ValueError(f'parameter {t} is outside exact knot domain')
    values[span]=F(1)
    for k in range(1,degree+1):
        next_values=[F(0)]*(len(values)-1)
        for i in range(len(next_values)):
            ld=U[i+k]-U[i]; rd=U[i+k+1]-U[i+1]
            if ld: next_values[i]+=(t-U[i])/ld*values[i]
            if rd: next_values[i]+=(U[i+k+1]-t)/rd*values[i+1]
        values=next_values
    return values


def exact_jacobian_determinant(parent, uvw):
    basis=[basis_exact_degree(U,p,t) for U,p,t in zip(parent.knots_exact,parent.degree,uvw)]
    H=parent.h_exact; W=F(0); Xh=[F(0)]*3; dW=[F(0)]*3; dXh=[[F(0)]*3 for _ in range(3)]
    for i in range(parent.shape[0]):
        for j in range(parent.shape[1]):
            for k in range(parent.shape[2]):
                idx=(i,j,k); b=basis[0][0][i]*basis[1][0][j]*basis[2][0][k]
                db=[basis[0][1][i]*basis[1][0][j]*basis[2][0][k],
                    basis[0][0][i]*basis[1][1][j]*basis[2][0][k],
                    basis[0][0][i]*basis[1][0][j]*basis[2][1][k]]
                h=H[idx]; W+=b*h[3]
                for c in range(3): Xh[c]+=b*h[c]
                for a in range(3):
                    dW[a]+=db[a]*h[3]
                    for c in range(3): dXh[c][a]+=db[a]*h[c]
    if W <= 0: raise ValueError(f'nonpositive exact weight in {parent.id}')
    x=[v/W for v in Xh]
    J=[[ (dXh[c][a]-x[c]*dW[a])/W for a in range(3)] for c in range(3)]
    return J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0])


def exact_transverse_singular_corners(parent):
    corners=[]
    for u in (F(0),F(1)):
        for v in (F(0),F(1)):
            if exact_jacobian_determinant(parent,(u,v,F(1,2))) == 0:
                corners.append((u,v))
    return corners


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
    parents = {p['id']: refine_parent(elevate_geometry_to_quadratic(Parent.parse(p)), refinement) for p in data['parents']}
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
    P = np.einsum('ai,bj,ck->abcijk', e0['N'], e1['N'], e2['N']).reshape(-1, int(np.prod([len(e0['active']), len(e1['active']), len(e2['active'])])))
    dP0 = np.einsum('ai,bj,ck->abcijk', e0['dN'], e1['N'], e2['N']).reshape(P.shape)
    dP1 = np.einsum('ai,bj,ck->abcijk', e0['N'], e1['dN'], e2['N']).reshape(P.shape)
    dP2 = np.einsum('ai,bj,ck->abcijk', e0['N'], e1['N'], e2['dN']).reshape(P.shape)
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
    J = dX  # physical rows, parametric columns
    det = np.linalg.det(J)
    inv = np.linalg.inv(J)  # parametric rows, physical columns
    grad = np.einsum('qia,qab->qib', dR, inv)
    qweight = np.einsum('a,b,c->abc', e0['weights'], e1['weights'], e2['weights']).ravel()
    return {'active': active, 'H': H, 'P': P, 'R': R, 'dR': dR, 'grad': grad,
            'X': X, 'J': J, 'det': det, 'weights': qweight}


def elasticity_matrix(young, poisson):
    mu = young / (2. * (1. + poisson))
    lam = young * poisson / ((1. + poisson) * (1. - 2. * poisson))
    C = np.zeros((6, 6), dtype=float)
    C[:3, :3] = lam
    C[0, 0] += 2. * mu; C[1, 1] += 2. * mu; C[2, 2] += 2. * mu
    C[3, 3] = C[4, 4] = C[5, 5] = 2. * mu
    return C


def mandel_B(grad):
    """B matrix for [xx, yy, zz, sqrt(2)yz, sqrt(2)xz, sqrt(2)xy]."""
    q, n, _ = grad.shape
    B = np.zeros((q, 6, 3*n), dtype=float)
    s = 1. / np.sqrt(2.)
    for i in range(n):
        gx, gy, gz = grad[:, i, 0], grad[:, i, 1], grad[:, i, 2]
        B[:, 0, 3*i] = gx
        B[:, 1, 3*i+1] = gy
        B[:, 2, 3*i+2] = gz
        B[:, 3, 3*i+1] = gz*s; B[:, 3, 3*i+2] = gy*s
        B[:, 4, 3*i] = gz*s; B[:, 4, 3*i+2] = gx*s
        B[:, 5, 3*i] = gy*s; B[:, 5, 3*i+1] = gx*s
    return B


def unique_boundary_regions(data):
    found = {}
    for item in data.get('boundary_regions', []):
        r = item['region']
        key = (r['parent'], int(r['axis']), bool(r['upper']),
               tuple(tuple(tuple(ratio(x) for x in interval) for interval in r['domain'])))
        found[key] = r
    return list(found.values())


def restricted_axis_data(U, p, order, lo, hi):
    nctrl = len(U) - p - 1
    Uf = np.array([float(x) for x in U])
    spline = BSpline(Uf, np.eye(nctrl), p, extrapolate=False)
    deriv = spline.derivative()
    xi, wi = quadrature(order)
    out = []
    for span, a0, b0 in span_intervals(U, p):
        # Keep interval clipping in float arithmetic: mixing 0.6 with the
        # exact Fraction 3/5 otherwise creates a spurious ~1e-17 sliver.
        a, b = max(float(a0), float(lo)), min(float(b0), float(hi))
        if a >= b: continue
        points = a + (b-a)*xi
        active = np.arange(span-p, span+1, dtype=int)
        out.append({'active': active, 'N': np.asarray(spline(points)[:,active], dtype=float),
                    'dN': np.asarray(deriv(points)[:,active], dtype=float),
                    'weights': wi * float(b-a)})
    return out


def boundary_elements(parent, region, order, orientation_sign):
    normal = int(region['axis']); upper = bool(region['upper'])
    tangents = tangent_axes(normal)
    domains = [[float(ratio(x)) for x in interval] for interval in region['domain']]
    axes = [restricted_axis_data(parent.knots_exact[axis], parent.degree[axis], order, *domains[k])
            for k, axis in enumerate(tangents)]
    nindex = parent.shape[normal]-1 if upper else 0
    sign = ((-1.)**normal) * orientation_sign * (1. if upper else -1.)
    h_all = np.asarray(parent.h_exact, dtype=float)
    for e0 in axes[0]:
        for e1 in axes[1]:
            Npoly = np.einsum('ai,bj->abij', e0['N'], e1['N']).reshape(-1, len(e0['active'])*len(e1['active']))
            d0 = np.einsum('ai,bj->abij', e0['dN'], e1['N']).reshape(Npoly.shape)
            d1 = np.einsum('ai,bj->abij', e0['N'], e1['dN']).reshape(Npoly.shape)
            ids = []
            for i in e0['active']:
                for j in e1['active']:
                    idx = [0,0,0]; idx[normal] = nindex
                    idx[tangents[0]], idx[tangents[1]] = int(i), int(j)
                    ids.append(flat_index(*idx, parent.shape))
            H = h_all.reshape(-1,4)[ids]; w = H[:,3]
            den = Npoly @ w
            R = Npoly*w[None,:]/den[:,None]
            X = (Npoly@H[:,:3])/den[:,None]
            dX = []
            for dN in (d0,d1):
                dw=dN@w
                dX.append((dN@H[:,:3]-X*dw[:,None])/den[:,None])
            area = sign*np.cross(dX[0],dX[1])
            qw=np.einsum('a,b->ab',e0['weights'],e1['weights']).ravel()
            yield np.array(ids,dtype=int), R, X, area, qw


def affine_values(parent, control_ids, global_count, gradient, shift):
    values = np.full((global_count,3), np.nan, dtype=float)
    for p in parent.values():
        xyz = np.asarray(p.h_exact,dtype=float).reshape(-1,4)
        xyz = xyz[:,:3]/xyz[:,3,None]
        gmap = control_ids[p.id].ravel()
        vals = xyz @ gradient.T + shift
        for gid, value in zip(gmap, vals):
            if np.isnan(values[gid,0]): values[gid] = value
            elif not np.allclose(values[gid],value,rtol=0.,atol=2e-13):
                raise ValueError(f'physical control coordinate mismatch on shared IGA dof {gid}')
    if np.isnan(values).any(): raise ValueError('unassigned global analysis degree of freedom')
    return values


def project_boundary_values(data, parents, control_ids, field, order=20):
    """L2 project exact boundary data onto the shared rational C0 trace space."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    ndof=1+max(int(m.max()) for m in control_ids.values())
    rr=[]; cc=[]; vv=[]; rhs=np.zeros((ndof,3),dtype=float); boundary=set()
    for region in unique_boundary_regions(data):
        p=parents[region['parent']]
        for indices,R,X,area,qw in boundary_elements(p,region,order,1.):
            scalar=control_ids[p.id].ravel()[indices]
            boundary.update(map(int,scalar))
            wsurf=qw*np.linalg.norm(area,axis=1)
            M=np.einsum('qi,qj,q->ij',R,R,wsurf,optimize=True)
            b=np.einsum('qi,qc,q->ic',R,field(X),wsurf,optimize=True)
            rr.append(np.repeat(scalar,len(scalar))); cc.append(np.tile(scalar,len(scalar))); vv.append(M.ravel())
            np.add.at(rhs,scalar,b)
    ids=np.array(sorted(boundary),dtype=int)
    M=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(ndof,ndof)).tocsr()
    coefficients=spsolve(M[ids,:][:,ids],rhs[ids,:])
    if not np.isfinite(coefficients).all(): raise ValueError('nonfinite manufactured boundary projection')
    out=np.zeros((ndof,3),dtype=float); out[ids]=coefficients
    return ids,out


def manufactured_displacement(X):
    x=X[:,0]-3.; y=X[:,1]-4.; z=X[:,2]; c=1e-3
    return c*z[:,None]*np.column_stack((1.+.2*x+.05*y*y, .1*y+.02*x*x, .3+.07*z+.03*x*y))


def manufactured_gradient(X):
    x=X[:,0]-3.; y=X[:,1]-4.; z=X[:,2]; c=1e-3
    G=np.empty((len(X),3,3),dtype=float)
    G[:,0,0]=c*.2*z; G[:,0,1]=c*.1*y*z; G[:,0,2]=c*(1.+.2*x+.05*y*y)
    G[:,1,0]=c*.04*x*z; G[:,1,1]=c*.1*z; G[:,1,2]=c*(.1*y+.02*x*x)
    G[:,2,0]=c*.03*y*z; G[:,2,1]=c*.03*x*z; G[:,2,2]=c*(.3+.14*z+.03*x*y)
    return G


def manufactured_body_force(X,young=210000.,poisson=.3):
    x=X[:,0]-3.; y=X[:,1]-4.; z=X[:,2]; c=1e-3
    mu=young/(2*(1+poisson)); lam=young*poisson/((1+poisson)*(1-2*poisson))
    return -c*(mu*np.column_stack((.1*z,.04*z,np.full(len(X),.14)))+
               (lam+mu)*np.column_stack((.03*y,.03*x,np.full(len(X),.44))))


def assemble_elasticity(data, parents, control_ids, order, young, poisson, body_force=None,
                        boundary_traction=None):
    """Assemble K and F from the actual rational parent maps and C0 interface DOFs."""
    from scipy.sparse import coo_matrix
    C = elasticity_matrix(young, poisson)
    rows=[]; cols=[]; vals=[]; force=np.zeros((3*max(int(m.max()) for m in control_ids.values())+3,),dtype=float)
    signs={}; jac_range={p.id:[np.inf,-np.inf] for p in parents.values()}
    for p in parents.values():
        axes=[axis_element_data(p.knots_exact[a],p.degree[a],order) for a in range(3)]
        for e0 in axes[0]:
            for e1 in axes[1]:
                for e2 in axes[2]:
                    ev=tensor_quadrature_element(p,(e0,e1,e2))
                    det=ev['det']
                    if not np.isfinite(det).all() or np.any(det==0): raise ValueError(f'zero/nonfinite Jacobian in {p.id}')
                    sgn=np.sign(det)
                    if np.any(sgn!=sgn[0]): raise ValueError(f'Jacobian changes sign within {p.id}')
                    if p.id in signs and signs[p.id]!=sgn[0]: raise ValueError(f'Jacobian changes sign across spans in {p.id}')
                    signs[p.id]=sgn[0]
                    jac_range[p.id][0]=min(jac_range[p.id][0],float(np.min(np.abs(det))))
                    jac_range[p.id][1]=max(jac_range[p.id][1],float(np.max(np.abs(det))))
                    wdet=ev['weights']*np.abs(det)
                    B=mandel_B(ev['grad'])
                    Ke=np.einsum('qia,ij,qjb,q->ab',B,C,B,wdet,optimize=True)
                    scalar=control_ids[p.id].ravel()[ev['active']]
                    vdofs=(3*scalar[:,None]+np.arange(3)[None,:]).ravel()
                    rows.append(np.repeat(vdofs,len(vdofs)))
                    cols.append(np.tile(vdofs,len(vdofs)))
                    vals.append(Ke.ravel())
                    if body_force is not None:
                        f=np.asarray(body_force(ev['X']),dtype=float)
                        fe=np.einsum('qc,qi,q->ic',f,ev['R'],wdet,optimize=True)
                        np.add.at(force,(3*scalar[:,None]+np.arange(3)[None,:]).ravel(),fe.ravel())
    dof_count=len({int(g) for m in control_ids.values() for g in m.ravel()})
    K=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(3*dof_count,3*dof_count)).tocsr()
    if boundary_traction is not None:
        for region in unique_boundary_regions(data):
            p=parents[region['parent']]
            sign=signs[p.id]
            for indices,R,X,area,qw in boundary_elements(p,region,order,sign):
                tr=np.asarray(boundary_traction(region,X,area),dtype=float)
                if tr.shape != area.shape: raise ValueError('boundary traction must include surface-area vector')
                fe=np.einsum('qc,qi,q->ic',tr,R,qw,optimize=True)
                scalar=control_ids[p.id].ravel()[indices]
                np.add.at(force,(3*scalar[:,None]+np.arange(3)[None,:]).ravel(),fe.ravel())
    return K,force,signs,jac_range


def axis_cell_data(U, p, order, lo, hi):
    """Basis data for a subinterval contained in one nonzero knot span."""
    if not lo < hi:
        raise ValueError(f'empty parameter interval [{lo}, {hi}]')
    span = next((i for i in range(p, len(U)-p-1)
                 if U[i] < U[i+1] and U[i] <= lo and hi <= U[i+1]), None)
    if span is None:
        raise ValueError(f'quadrature interval [{lo}, {hi}] crosses a knot span')
    nctrl = len(U)-p-1
    spline = BSpline(np.array([float(x) for x in U]), np.eye(nctrl), p, extrapolate=False)
    points01, weights01 = quadrature(order)
    points = float(lo) + (float(hi)-float(lo))*points01
    active = np.arange(span-p, span+1, dtype=int)
    return {'active': active, 'N': np.asarray(spline(points)[:,active], dtype=float),
            'dN': np.asarray(spline.derivative()(points)[:,active], dtype=float),
            'weights': weights01*(float(hi)-float(lo))}


def exact_error_integral_cell(parent, control_ids, solution, intervals, order, young, poisson):
    axes = [axis_cell_data(parent.knots_exact[a], parent.degree[a], order, *intervals[a])
            for a in range(3)]
    ev = tensor_quadrature_element(parent, axes)
    return error_integral_from_element(parent,control_ids,solution,ev,young,poisson)


def error_integral_from_element(parent, control_ids, solution, ev, young, poisson):
    if not np.isfinite(ev['det']).all() or np.any(ev['det'] == 0):
        raise ValueError(f'zero/nonfinite Jacobian in error integral for {parent.id}')
    local = solution[control_ids[parent.id].ravel()[ev['active']]]
    uh = ev['R'] @ local
    grad_uh = np.einsum('ic,qib->qcb', local, ev['grad'])
    eps_h = .5*(grad_uh + np.swapaxes(grad_uh, 1, 2))
    grad_exact = manufactured_gradient(ev['X'])
    eps_exact = .5*(grad_exact + np.swapaxes(grad_exact, 1, 2))
    de = eps_h-eps_exact
    trace = np.trace(de, axis1=1, axis2=2)
    mu=young/(2*(1+poisson)); lam=young*poisson/((1+poisson)*(1-2*poisson))
    energy_error = lam*trace**2 + 2*mu*np.einsum('qij,qij->q',de,de)
    trace_exact = np.trace(eps_exact, axis1=1, axis2=2)
    exact_energy = lam*trace_exact**2 + 2*mu*np.einsum('qij,qij->q',eps_exact,eps_exact)
    du = uh-manufactured_displacement(ev['X'])
    w = ev['weights']*np.abs(ev['det'])
    return np.array([np.dot(w,np.einsum('qi,qi->q',du,du)),
                     np.dot(w,energy_error), np.dot(w,exact_energy)],dtype=float)


def basis_at_points(U,p,interval,points):
    lo,hi=interval
    span=next((i for i in range(p,len(U)-p-1)
              if U[i] < U[i+1] and U[i] <= lo and hi <= U[i+1]),None)
    if span is None: raise ValueError(f'point interval [{lo},{hi}] crosses a knot span')
    nctrl=len(U)-p-1
    spline=BSpline(np.array([float(x) for x in U]),np.eye(nctrl),p,extrapolate=False)
    derivative=spline.derivative()
    active=np.arange(span-p,span+1,dtype=int)
    return active,np.asarray(spline(points)[:,active],dtype=float),np.asarray(derivative(points)[:,active],dtype=float)


def arbitrary_point_element(parent,intervals,points,param_weights):
    axis_data=[basis_at_points(parent.knots_exact[a],parent.degree[a],intervals[a],points[:,a])
               for a in range(3)]
    active=[x[0] for x in axis_data]
    N=[x[1] for x in axis_data]; dN=[x[2] for x in axis_data]
    P=np.einsum('qi,qj,qk->qijk',N[0],N[1],N[2],optimize=True).reshape(len(points),-1)
    dP=[np.einsum('qi,qj,qk->qijk',dN[0],N[1],N[2],optimize=True).reshape(P.shape),
        np.einsum('qi,qj,qk->qijk',N[0],dN[1],N[2],optimize=True).reshape(P.shape),
        np.einsum('qi,qj,qk->qijk',N[0],N[1],dN[2],optimize=True).reshape(P.shape)]
    local_indices=np.array([flat_index(i,j,k,parent.shape) for i in active[0] for j in active[1] for k in active[2]],dtype=int)
    H=np.asarray(parent.h_exact,dtype=float).reshape(-1,4)[local_indices]
    w=H[:,3]; den=P@w
    if not np.isfinite(den).all() or np.any(den<=0): raise ValueError(f'nonpositive quadrature weight in {parent.id}')
    R=P*w[None,:]/den[:,None]
    X=(P@H[:,:3])/den[:,None]
    dR=np.empty((len(points),len(w),3),dtype=float); dX=np.empty((len(points),3,3),dtype=float)
    for axis in range(3):
        dden=dP[axis]@w
        dR[:,:,axis]=(dP[axis]*w[None,:]-R*dden[:,None])/den[:,None]
        dX[:,:,axis]=(dP[axis]@H[:,:3]-X*dden[:,None])/den[:,None]
    det=np.linalg.det(dX)
    if not np.isfinite(det).all() or np.any(det==0): raise ValueError(f'zero/nonfinite Jacobian in Duffy oracle for {parent.id}')
    inv=np.linalg.inv(dX)
    grad=np.einsum('qia,qab->qib',dR,inv)
    return {'active':local_indices,'R':R,'X':X,'grad':grad,'det':det,'weights':param_weights}


def duffy_corner_error_integral(parent,control_ids,solution,intervals,corner,order,young,poisson):
    r,wr=quadrature(order); t,wt=quadrature(order); z,wz=quadrature(order)
    u0,u1=intervals[0]; v0,v1=intervals[1]; w0,w1=intervals[2]
    hu=float(u1-u0); hv=float(v1-v0); hw=float(w1-w0)
    su=1. if corner[0]==u0 else -1.
    sv=1. if corner[1]==v0 else -1.
    if corner[0] not in (u0,u1) or corner[1] not in (v0,v1):
        raise ValueError('declared singular point is not a corner of its integration cell')
    rr,tt,zz=np.meshgrid(r,t,z,indexing='ij')
    rweights,tweights, zweights=np.meshgrid(wr,wt,wz,indexing='ij')
    wpoints=float(w0)+hw*zz
    param_weights=(rweights*tweights*zweights)*(hu*hv*hw*rr)
    combined=np.zeros(3,dtype=float)
    for first in (True,False):
        if first:
            up=float(corner[0])+su*hu*rr
            vp=float(corner[1])+sv*hv*rr*tt
        else:
            up=float(corner[0])+su*hu*rr*tt
            vp=float(corner[1])+sv*hv*rr
        points=np.column_stack((up.ravel(),vp.ravel(),wpoints.ravel()))
        ev=arbitrary_point_element(parent,intervals,points,param_weights.ravel())
        combined+=error_integral_from_element(parent,control_ids,solution,ev,young,poisson)
    return combined


def duffy_error_cell(parent,control_ids,solution,intervals,corners,order,young,poisson):
    if not corners: return exact_error_integral_cell(parent,control_ids,solution,intervals,order,young,poisson)
    if len(corners)==1:
        return duffy_corner_error_integral(parent,control_ids,solution,intervals,corners[0],order,young,poisson)
    um=(intervals[0][0]+intervals[0][1])/2; vm=(intervals[1][0]+intervals[1][1])/2
    total=np.zeros(3,dtype=float)
    for ua,ub in ((intervals[0][0],um),(um,intervals[0][1])):
        for va,vb in ((intervals[1][0],vm),(vm,intervals[1][1])):
            child=list(intervals); child[0]=(ua,ub); child[1]=(va,vb)
            child_corners=corners_on_cell(corners,(ua,ub),(va,vb))
            total+=duffy_error_cell(parent,control_ids,solution,child,child_corners,order,young,poisson)
    return total


def duffy_error_integral(parents,control_ids,solution,order,young=210000.,poisson=.3):
    total=np.zeros(3,dtype=float)
    for parent in parents.values():
        singular=exact_transverse_singular_corners(parent)
        spans=[[(a,b) for _,a,b in span_intervals(parent.knots_exact[i],parent.degree[i])]
               for i in range(3)]
        for u in spans[0]:
            for v in spans[1]:
                local_corners=corners_on_cell(singular,u,v)
                for w in spans[2]:
                    total+=duffy_error_cell(parent,control_ids,solution,[u,v,w],local_corners,order,young,poisson)
    return total


def corners_on_cell(corners, u_interval, v_interval):
    return [(u,v) for u,v in corners if u in u_interval and v in v_interval]


def adaptive_corner_cell(parent, control_ids, solution, intervals, corners, depth, order, young, poisson):
    base = exact_error_integral_cell(parent,control_ids,solution,intervals,order,young,poisson)
    estimates = [base]
    if depth == 0 or not corners:
        return np.repeat(np.asarray(estimates), depth+1, axis=0)
    um=(intervals[0][0]+intervals[0][1])/2
    vm=(intervals[1][0]+intervals[1][1])/2
    cells=[]
    for ua,ub in ((intervals[0][0],um),(um,intervals[0][1])):
        for va,vb in ((intervals[1][0],vm),(vm,intervals[1][1])):
            child=list(intervals); child[0]=(ua,ub); child[1]=(va,vb)
            child_corners=corners_on_cell(corners,(ua,ub),(va,vb))
            if child_corners:
                series=adaptive_corner_cell(parent,control_ids,solution,child,child_corners,
                                            depth-1,order,young,poisson)
            else:
                val=exact_error_integral_cell(parent,control_ids,solution,child,order,young,poisson)
                series=np.repeat(val[None,:],depth,axis=0)
            cells.append(series)
    for level in range(depth): estimates.append(np.sum([x[level] for x in cells],axis=0))
    return np.asarray(estimates)


def error_integral_estimates(parents, control_ids, solution, order=20, max_depth=8, young=210000., poisson=.3):
    total=np.zeros((max_depth+1,3),dtype=float)
    for parent in parents.values():
        singular=exact_transverse_singular_corners(parent)
        spans=[[(a,b) for _,a,b in span_intervals(parent.knots_exact[i],parent.degree[i])]
               for i in range(3)]
        for u in spans[0]:
            for v in spans[1]:
                local_corners=corners_on_cell(singular,u,v)
                for w in spans[2]:
                    intervals=[u,v,w]
                    series=adaptive_corner_cell(parent,control_ids,solution,intervals,local_corners,
                                                max_depth,order,young,poisson)
                    total+=series
    return total


def solve_dirichlet(K, Fload, fixed_ids, fixed_values):
    from scipy.sparse.linalg import spsolve
    n=K.shape[0]
    fixed=np.asarray(fixed_ids,dtype=int)
    values=np.asarray(fixed_values,dtype=float)
    if len(set(fixed.tolist())) != len(fixed): raise ValueError('duplicate fixed dof')
    free=np.setdiff1d(np.arange(n,dtype=int),fixed,assume_unique=False)
    u=np.zeros(n,dtype=float); u[fixed]=values
    Kff=K[free,:][:,free].tocsr()
    rhs=Fload[free]-K[free,:][:,fixed]@values
    u[free]=spsolve(Kff,rhs)
    if not np.isfinite(u).all(): raise ValueError('nonfinite displacement solution')
    residual=K@u-Fload
    relative=float(np.linalg.norm(residual[free])/max(np.linalg.norm(Fload[free]),np.linalg.norm((K@u)[free]),1.))
    reactions=np.zeros(n,dtype=float); reactions[fixed]=residual[fixed]
    return u,relative,reactions,free


def run_m2_case(body_path, refinement, order, reference_order=20, max_depth=8, verbose=True, duffy=False):
    data,parents,maps,_=build_analysis_mesh(body_path,refinement,verbose=False)
    ndof=1+max(int(m.max()) for m in maps.values())
    boundary_ids,boundary_values=project_boundary_values(data,parents,maps,manufactured_displacement,order=20)
    fixed=np.asarray([3*int(i)+c for i in boundary_ids for c in range(3)],dtype=int)
    values=boundary_values[boundary_ids].reshape(-1)
    K,Fload,signs,jrange=assemble_elasticity(data,parents,maps,order,210000.,.3,
                                             body_force=manufactured_body_force)
    solution,free_residual,reactions,free=solve_dirichlet(K,Fload,fixed,values)
    solution=solution.reshape(-1,3)
    if duffy:
        estimate20=duffy_error_integral(parents,maps,solution,20)
        estimate24=duffy_error_integral(parents,maps,solution,24)
        rel_e=float(abs(estimate24[1]-estimate20[1])/max(abs(estimate24[1]),1e-300))
        rel_u=float(abs(estimate24[0]-estimate20[0])/max(abs(estimate24[0]),1e-300))
        chosen=estimate24; depth_used=None
        convergence={'energy_relative_change':rel_e,'displacement_relative_change':rel_u}
        reference_converged=rel_e<=1e-8 and rel_u<=1e-8
        reference_method='duffy_q20_q24'
    else:
        estimates=error_integral_estimates(parents,maps,solution,reference_order,max_depth)
        chosen=None; depth_used=None; convergence=None
        for depth in range(1,len(estimates)):
            rel_e=abs(estimates[depth,1]-estimates[depth-1,1])/max(abs(estimates[depth,1]),1e-300)
            rel_u=abs(estimates[depth,0]-estimates[depth-1,0])/max(abs(estimates[depth,0]),1e-300)
            if rel_e <= 1e-8 and rel_u <= 1e-8:
                chosen=estimates[depth]; depth_used=depth; convergence={'energy_relative_change':rel_e,'displacement_relative_change':rel_u}; break
        if chosen is None:
            chosen=estimates[-1]; depth_used=max_depth
            convergence={'energy_relative_change':float(abs(estimates[-1,1]-estimates[-2,1])/max(abs(estimates[-1,1]),1e-300)),
                         'displacement_relative_change':float(abs(estimates[-1,0]-estimates[-2,0])/max(abs(estimates[-1,0]),1e-300))}
        reference_converged=depth_used<max_depth or all(v<=1e-8 for v in convergence.values())
        reference_method='subdivided_fixed_gauss20'
    resultant=Fload.reshape(-1,3).sum(axis=0)+reactions.reshape(-1,3).sum(axis=0)
    force_scale=max(float(np.sum(np.linalg.norm(Fload.reshape(-1,3),axis=1))),1e-300)
    error_metrics=reference_error_metrics(chosen,reference_converged)
    result={'case':'M2_manufactured_solution','body_sha256':__import__('hashlib').sha256(Path(body_path).read_bytes()).hexdigest(),
            'parents':len(parents),'refinement':refinement,'quadrature':order,
            'reference_quadrature':reference_order,'reference_quadratures':[20,24] if duffy else [reference_order],
            'reference_method':reference_method,'reference_adaptive_depth':depth_used,'reference_converged':reference_converged,
            'reference_relative_change':convergence,'scalar_dofs':ndof,'fixed_scalar_dofs':len(boundary_ids),
            'free_system_relative_residual':free_residual,'relative_force_imbalance':float(np.linalg.norm(resultant)/force_scale),
            **error_metrics,
            'jacobian_signs':{k:int(v) for k,v in signs.items()},'jacobian_abs_range':jrange}
    if verbose: print(json.dumps(result,sort_keys=True,indent=2))
    return result


def reference_error_metrics(chosen, converged):
    keys=('displacement_error_l2','energy_error_norm','exact_energy_norm','relative_energy_error')
    if not converged:
        return {key:None for key in keys}
    displacement_error=float(np.sqrt(max(chosen[0],0.)))
    energy_error=float(np.sqrt(max(chosen[1],0.)))
    exact_energy=float(np.sqrt(max(chosen[2],0.)))
    return {'displacement_error_l2':displacement_error,'energy_error_norm':energy_error,
            'exact_energy_norm':exact_energy,
            'relative_energy_error':energy_error/max(exact_energy,1e-300)}


def region_face_controls(parent, region):
    normal=int(region['axis']); tangents=tangent_axes(normal)
    domains=[[ratio(x) for x in interval] for interval in region['domain']]
    ids0=active_indices(parent.knots_exact[tangents[0]],parent.degree[tangents[0]],*domains[0])
    ids1=active_indices(parent.knots_exact[tangents[1]],parent.degree[tangents[1]],*domains[1])
    normal_index=parent.shape[normal]-1 if region['upper'] else 0
    result=[]
    for i in ids0:
        for j in ids1:
            idx=[0,0,0]; idx[normal]=normal_index; idx[tangents[0]]=i; idx[tangents[1]]=j
            result.append(tuple(idx))
    return result


def constant_z_boundary_regions(data,parents,z_value,normal_axis=2):
    accepted=[]
    for region in unique_boundary_regions(data):
        if int(region['axis']) != normal_axis: continue
        p=parents[region['parent']]
        controls=[p.h_exact[idx] for idx in region_face_controls(p,region)]
        if controls and all(h[2]/h[3] == z_value for h in controls): accepted.append(region)
    return accepted


def boundary_global_ids(regions,parents,control_ids):
    found=set()
    for region in regions:
        p=parents[region['parent']]
        found.update(map(int,control_ids[p.id].ravel()[[flat_index(*idx,p.shape) for idx in region_face_controls(p,region)]]))
    return np.asarray(sorted(found),dtype=int)


def run_m3_case(body_path,refinement,order,verbose=True):
    data,parents,maps,_=build_analysis_mesh(body_path,refinement,verbose=False)
    top=constant_z_boundary_regions(data,parents,F(5))
    bottom=constant_z_boundary_regions(data,parents,F(0))
    if len(top)!=4: raise ValueError(f'expected four exact top annular regions, found {len(top)}')
    if not bottom: raise ValueError('no exact bottom clamp regions were identified')
    top_keys={(r['parent'],int(r['axis']),bool(r['upper']),str(r['domain'])) for r in top}
    def pressure(region,X,area):
        key=(region['parent'],int(region['axis']),bool(region['upper']),str(region['domain']))
        return -area if key in top_keys else np.zeros_like(area)
    K,Fload,signs,jrange=assemble_elasticity(data,parents,maps,order,210000.,.3,boundary_traction=pressure)
    fixed_scalar=boundary_global_ids(bottom,parents,maps)
    fixed=np.asarray([3*int(i)+c for i in fixed_scalar for c in range(3)],dtype=int)
    solution,free_residual,reactions,free=solve_dirichlet(K,Fload,fixed,np.zeros(len(fixed)))
    ext=Fload.reshape(-1,3).sum(axis=0); react=reactions.reshape(-1,3).sum(axis=0)
    imbalance=float(np.linalg.norm(ext+react)/max(np.linalg.norm(ext),1e-300))
    energy=float(.5*solution.dot(K@solution)); compliance=float(solution.dot(Fload))
    expected=48.-4.*np.pi
    load_error=float(np.linalg.norm(ext-np.array([0.,0.,-expected]))/expected)
    result={'case':'M3_top_pressure_bottom_clamp','body_sha256':__import__('hashlib').sha256(Path(body_path).read_bytes()).hexdigest(),
            'parents':len(parents),'refinement':refinement,'quadrature':order,'scalar_dofs':1+max(int(m.max()) for m in maps.values()),
            'top_regions':len(top),'bottom_regions':len(bottom),'fixed_scalar_dofs':len(fixed_scalar),
            'free_system_relative_residual':free_residual,'compliance_n_mm':compliance,'strain_energy_n_mm':energy,
            'external_force_resultant_n':ext.tolist(),'support_reaction_resultant_n':react.tolist(),
            'analytic_pressure_resultant_n':[0.,0.,-expected],'relative_pressure_resultant_error':load_error,
            'relative_global_force_imbalance':imbalance,'jacobian_signs':{k:int(v) for k,v in signs.items()},
            'jacobian_abs_range':jrange,'max_displacement_mm':float(np.max(np.linalg.norm(solution.reshape(-1,3),axis=1)))}
    if verbose: print(json.dumps(result,sort_keys=True,indent=2))
    return result


def run_affine_patch(body_path, refinement=1, order=12, verbose=True):
    """M1: affine reproduction and exact-traction patch residual on Rust JSON."""
    young, poisson = 210000., .3
    gradient = np.array([[.001, .0002, -.0001], [.0003, -.0005, .0001], [.0001, .0002, .0007]])
    shift = np.array([.0003, -.0002, .0001])
    data, parents, maps, _ = build_analysis_mesh(body_path, refinement, verbose=False)
    ndof = 1 + max(int(m.max()) for m in maps.values())
    values = affine_values(parents, maps, ndof, gradient, shift)
    strain = .5 * (gradient + gradient.T)
    mu=young/(2*(1+poisson)); lam=young*poisson/((1+poisson)*(1-2*poisson))
    stress=lam*np.trace(strain)*np.eye(3)+2*mu*strain
    traction=lambda region,X,area: np.einsum('qj,ij->qi',area,stress)
    K,Fload,signs,jrange=assemble_elasticity(data,parents,maps,order,young,poisson,boundary_traction=traction)
    u=values.ravel()
    residual=K@u-Fload
    residual_rel=float(np.linalg.norm(residual)/max(np.linalg.norm(K@u),np.linalg.norm(Fload),1.))
    max_disp=max_strain=max_stress=0.
    total_volume=0.
    for p in parents.values():
        axes=[axis_element_data(p.knots_exact[a],p.degree[a],order) for a in range(3)]
        U=values[maps[p.id].ravel()]
        for e0 in axes[0]:
            for e1 in axes[1]:
                for e2 in axes[2]:
                    ev=tensor_quadrature_element(p,(e0,e1,e2))
                    if np.any(ev['det']*signs[p.id] <= 0): raise ValueError(f'orientation changed at quadrature points in {p.id}')
                    total_volume += float(np.dot(ev['weights'],np.abs(ev['det'])))
                    uh=ev['R']@U[ev['active']]
                    exact=ev['X']@gradient.T+shift
                    scale=max(float(np.max(np.linalg.norm(exact,axis=1))),1e-30)
                    max_disp=max(max_disp,float(np.max(np.linalg.norm(uh-exact,axis=1)))/scale)
                    graduh=np.einsum('ic,qib->qcb',U[ev['active']],ev['grad'])
                    eps=.5*(graduh+np.swapaxes(graduh,1,2))
                    strain_error=np.linalg.norm(eps-strain[None,:,:],axis=(1,2))
                    stressq=lam*np.trace(eps,axis1=1,axis2=2)[:,None,None]*np.eye(3)[None,:,:]+2*mu*eps
                    stress_error=np.linalg.norm(stressq-stress[None,:,:],axis=(1,2))
                    max_strain=max(max_strain,float(np.max(strain_error))/max(np.linalg.norm(strain),1e-30))
                    max_stress=max(max_stress,float(np.max(stress_error))/max(np.linalg.norm(stress),1e-30))
    resultant=Fload.reshape(-1,3).sum(axis=0)
    force_scale=max(float(np.sum(np.linalg.norm(Fload.reshape(-1,3),axis=1))),1e-30)
    result={'case':'M1_affine_patch','body_sha256':__import__('hashlib').sha256(Path(body_path).read_bytes()).hexdigest(),
            'parents':len(parents),'refinement':refinement,'quadrature':order,'scalar_dofs':ndof,
            'volume_mm3':total_volume,'jacobian_signs':{k:int(v) for k,v in signs.items()},
            'jacobian_abs_range':jrange,'max_relative_displacement_reproduction':max_disp,
            'max_relative_strain_error':max_strain,'max_relative_stress_error':max_stress,
            'relative_weak_residual':residual_rel,'integrated_force_resultant_n':resultant.tolist(),
            'relative_force_imbalance':float(np.linalg.norm(resultant)/force_scale)}
    if verbose: print(json.dumps(result,sort_keys=True,indent=2))
    return result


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
    ap.add_argument('--m1-order', type=int, help='run the affine patch experiment at this Gauss order')
    ap.add_argument('--m1-refinement', type=int, default=1)
    ap.add_argument('--m2', action='store_true', help='run the manufactured-solution experiment')
    ap.add_argument('--m2-duffy', action='store_true', help='run M2 with the separately preregistered Duffy reference rule')
    ap.add_argument('--m3', action='store_true', help='run the top-pressure/bottom-clamp experiment')
    ap.add_argument('--orders', nargs='+', type=int, default=[5,8,12])
    ap.add_argument('--reference-order', type=int, default=20)
    ap.add_argument('--reference-max-depth', type=int, default=8)
    args = ap.parse_args()
    for path in args.bodies:
        raw = Path(path).read_bytes()
        print(f'\nBODY {path} SHA256={hashlib.sha256(raw).hexdigest()}')
        data = json.loads(raw)
        print('PARENTS', len(data.get('parents', [])), 'INTERFACES', len(data.get('interfaces', [])))
        for level in args.refinements:
            print('REFINEMENT', level)
            build_analysis_mesh(path, refinement=level, verbose=True)
        if args.m1_order:
            print('M1_AFFINE_PATCH')
            run_affine_patch(path, refinement=args.m1_refinement, order=args.m1_order)
        for level in args.refinements:
            if args.m2 or args.m2_duffy:
                for order in args.orders:
                    print(f'M2_MANUFACTURED refinement={level} quadrature={order} duffy={args.m2_duffy}')
                    run_m2_case(path,level,order,args.reference_order,args.reference_max_depth,duffy=args.m2_duffy)
            if args.m3:
                for order in args.orders:
                    print(f'M3_PRESSURE refinement={level} quadrature={order}')
                    run_m3_case(path,level,order)
