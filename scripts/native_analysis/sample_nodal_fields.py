"""Sample polynomial Q2 displacements on original NURBS maps for display.

This adapts the independent S5.5 chamfer field receiver (render_solution.py).
Stress samples use the gradient on the selected cell.
"""
from itertools import product

import numpy as np
from scipy.interpolate import BSpline


def tensor(factors, coefficients):
    return np.einsum("ui,vj,wk,ijkh->uvwh", *factors, coefficients, optimize=True)


def evaluate(parent, cell, x, material, *, stresses, point_cloud=False, trace=False,
             field_weights=None):
    """Sample a tensor grid or the chart-local coordinates of distinct points."""
    if field_weights is None:
        field_weights = cell.get("field_weights")
    axes = x.T if point_cloud else [x] * 3

    def contract(factors, net):
        if point_cloud:
            return np.einsum("ni,nj,nk,ijkh->nh", *factors, net, optimize=True)
        return tensor(factors, net)

    bounds = np.asarray(cell["domain"])
    widths = bounds[:, 1] - bounds[:, 0]
    knots = [[a / b for a, b in axis] for axis in parent["knots"]]
    bases = [BSpline(k, np.eye(n), d, extrapolate=False)
             for k, n, d in zip(knots, parent["shape"], parent["degrees"])]
    params = [lower + t * width for t, lower, width in zip(axes, bounds[:, 0], widths)]
    if stresses and point_cloud:
        # Select the interior span at a repeated upper knot (left derivative).
        for i, t in enumerate(axes):
            upper = bounds[i, 1]
            params[i][t == 1] = np.nextafter(upper, bounds[i, 0])
    native = [basis(t) for basis, t in zip(bases, params)]
    net = np.asarray(parent["controls"], dtype=float).reshape(*parent["shape"], 4)
    h = contract(native, net)
    xyz = h[..., :3] / h[..., 3:]
    lag = [np.stack((2*(t-.5)*(t-1), 4*t*(1-t), 2*t*(t-.5)), axis=1) for t in axes]
    nodes = np.asarray(cell["u_mm"]).reshape(3, 3, 3, 3)
    if field_weights is not None:
        weights = np.asarray(field_weights, dtype=float).reshape(3, 3, 3, 1)
        den = contract(lag, weights)
        if not np.all(np.isfinite(den) & (den > 0)):
            raise ValueError("invalid sampled Q2 denominator")
        nodes = nodes * weights
        displacement = contract(lag, nodes) / den
    else:
        displacement = contract(lag, nodes)
    lift = cell.get("rail_coefficients")
    if lift is not None:
        from experiments.network_field import correction
        points = x if point_cloud else np.array(list(product(x, repeat=3)))
        delta, ddelta = correction(cell, lift, points)
        delta = delta.reshape(displacement.shape)
    if not stresses:
        return xyz, displacement if lift is None else displacement + delta
    if not point_cloud and np.any((x <= 0) | (x >= 1)):
        raise ValueError("stress samples must lie strictly inside each cell")
    jac, du = [], []
    deriv = [np.stack((4*t-3, 4-8*t, 4*t-1), axis=1) for t in axes]
    for i in range(3):
        factors = native.copy()
        factors[i] = bases[i](params[i], nu=1) * widths[i]
        dh = contract(factors, net)
        jac.append((dh[..., :3] - xyz*dh[..., 3:]) / h[..., 3:])
        factors = [deriv[j] if j == i else lag[j] for j in range(3)]
        derivative = contract(factors, nodes)
        if field_weights is not None:
            derivative = (derivative - displacement * contract(factors, weights)) / den
        du.append(derivative)
    jac = np.stack(jac, axis=-1)
    if not np.all(np.linalg.det(jac) > 0):
        raise ValueError("invalid interior geometry in display sampling")
    derivatives = np.stack(du, axis=-1)
    if lift is not None:
        displacement += delta
        derivatives += ddelta.reshape(derivatives.shape)
    grad = derivatives @ np.linalg.inv(jac)
    strain = (grad + grad.swapaxes(-1, -2))/2
    shear2 = material["young_mpa"] / (1 + material["poisson"])
    lam = shear2 * material["poisson"] / (1 - 2*material["poisson"])
    stress = shear2*strain + lam*np.trace(strain, axis1=-1, axis2=-2)[..., None, None]*np.eye(3)
    dev = stress - np.trace(stress, axis1=-1, axis2=-2)[..., None, None]*np.eye(3)/3
    if trace:
        return xyz, displacement, stress, jac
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
