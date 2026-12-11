"""Sample polynomial Q2 displacements on original NURBS maps for display.

This adapts the independent S5.5 chamfer field receiver (render_solution.py).
Tensor stresses are evaluated only at interior display-cell centers.
"""
from itertools import product

import numpy as np
from scipy.interpolate import BSpline


def tensor(factors, coefficients):
    return np.einsum("ui,vj,wk,ijkh->uvwh", *factors, coefficients, optimize=True)


def evaluate(parent, cell, x, material, *, stresses):
    bounds = np.asarray(cell["domain"])
    widths = bounds[:, 1] - bounds[:, 0]
    knots = [[a / b for a, b in axis] for axis in parent["knots"]]
    bases = [BSpline(k, np.eye(n), d, extrapolate=False)
             for k, n, d in zip(knots, parent["shape"], parent["degrees"])]
    params = [lower + x * width for lower, width in zip(bounds[:, 0], widths)]
    native = [basis(t) for basis, t in zip(bases, params)]
    net = np.asarray(parent["controls"], dtype=float).reshape(*parent["shape"], 4)
    h = tensor(native, net)
    xyz = h[..., :3] / h[..., 3:]
    lag = np.stack((2*(x-.5)*(x-1), 4*x*(1-x), 2*x*(x-.5)), axis=1)
    nodes = np.asarray(cell["u_mm"]).reshape(3, 3, 3, 3)
    displacement = tensor([lag]*3, nodes)
    if not stresses:
        return xyz, displacement
    if np.any((x <= 0) | (x >= 1)):
        raise ValueError("stress samples must lie strictly inside each cell")
    jac, du = [], []
    deriv = np.stack((4*x-3, 4-8*x, 4*x-1), axis=1)
    for i in range(3):
        factors = native.copy()
        factors[i] = bases[i](params[i], nu=1) * widths[i]
        dh = tensor(factors, net)
        jac.append((dh[..., :3] - xyz*dh[..., 3:]) / h[..., 3:])
        du.append(tensor([deriv if j == i else lag for j in range(3)], nodes))
    jac = np.stack(jac, axis=-1)
    if not np.all(np.linalg.det(jac) > 0):
        raise ValueError("invalid interior geometry in display sampling")
    grad = np.stack(du, axis=-1) @ np.linalg.inv(jac)
    strain = (grad + grad.swapaxes(-1, -2))/2
    shear2 = material["young_mpa"] / (1 + material["poisson"])
    lam = shear2 * material["poisson"] / (1 - 2*material["poisson"])
    stress = shear2*strain + lam*np.trace(strain, axis1=-1, axis2=-2)[..., None, None]*np.eye(3)
    dev = stress - np.trace(stress, axis1=-1, axis2=-2)[..., None, None]*np.eye(3)/3
    return strain, stress, np.sqrt(1.5*np.sum(dev**2, axis=(-2, -1)))


def spans(parent):
    spans = []
    for axis in parent["knots"]:
        distinct = sorted(set(a/b for a, b in axis))
        spans.append(list(zip(distinct, distinct[1:])))
    return spans


def cells(result, parents, order):
    """Translate the two external polynomial conventions to tensor nodal Q2."""
    if "sampled_cells" in result:
        for cell in result["sampled_cells"]:
            name = cell.get("native_parent_id") or order[cell["patch"]]
            yield parents[name], cell
        return
    if result.get("field_space") != "polynomial-q2-c0":
        raise ValueError("the viewer requires a polynomial Q2 displacement field")
    # G+Smo exposes C0 quadratic Bernstein coefficients; evaluate all nodal values.
    lag = np.array([[1., 0, 0], [.25, .5, .25], [0, 0, 1.]])
    for i, (values, shape) in enumerate(zip(result["patch_displacements_mm"], result["patch_field_shapes"], strict=True)):
        parent = parents[order[i]]
        axes = spans(parent)
        if tuple(shape) != tuple(2*len(s)+1 for s in axes):
            raise ValueError("incompatible G+Smo field lattice")
        net = np.asarray(values).reshape(*shape, 3)
        for indices in product(*(range(len(s)) for s in axes)):
            ranges = tuple(slice(2*k, 2*k+3) for k in indices)
            yield parent, {"domain": [axis[k] for axis, k in zip(axes, indices)],
                           "u_mm": tensor([lag]*3, net[ranges]).reshape(27, 3)}
