"""Numerical H1-energy probe for the fixed-topology annulus fillet chart.

This is an independent analytic-map diagnostic, not a full elasticity solve.
It integrates one tensor-product quadratic scalar basis function over one
quarter-annulus fillet chart using Gauss-Legendre quadrature.
"""

from __future__ import annotations

import json
import math

import numpy as np
from numpy.polynomial.legendre import leggauss


RADIUS = 0.25


def lagrange_q2(x: np.ndarray) -> np.ndarray:
    return np.stack(
        (2.0 * (x - 0.5) * (x - 1.0), 4.0 * x * (1.0 - x), 2.0 * x * (x - 0.5)),
        axis=-1,
    )


def lagrange_q2_derivative(x: np.ndarray) -> np.ndarray:
    return np.stack((4.0 * x - 3.0, 4.0 - 8.0 * x, 4.0 * x - 1.0), axis=-1)


def local_map_jacobian(a: np.ndarray, t: np.ndarray, angle: np.ndarray) -> np.ndarray:
    """Return physical Jacobian columns for the analytic fillet chart."""
    r = RADIUS
    k = r / 2.0
    denominator = 1.0 + t * t
    setback = r * (1.0 - t) ** 2 / denominator
    setback_derivative = r * (
        -2.0 * (1.0 - t) * denominator - 2.0 * t * (1.0 - t) ** 2
    ) / denominator**2
    b = 1.0 - setback
    b_derivative = -setback_derivative
    e = t * (1.0 - t) / denominator
    e_derivative = (
        (1.0 - 2.0 * t) * denominator - 2.0 * t * t * (1.0 - t)
    ) / denominator**2

    rho = 3.0 - a * b
    rho_a = -b
    rho_t = -a * b_derivative
    z_a = -2.0 * a * k * e
    z_t = 4.0 * r * t / denominator**2 + k * (1.0 - a * a) * e_derivative

    cosine = np.cos(angle)
    sine = np.sin(angle)
    jacobian = np.empty(a.shape + (3, 3), dtype=float)
    jacobian[..., 0, 0] = rho_a * cosine
    jacobian[..., 1, 0] = rho_a * sine
    jacobian[..., 2, 0] = z_a
    jacobian[..., 0, 1] = rho_t * cosine
    jacobian[..., 1, 1] = rho_t * sine
    jacobian[..., 2, 1] = z_t
    jacobian[..., 0, 2] = -rho * sine
    jacobian[..., 1, 2] = rho * cosine
    jacobian[..., 2, 2] = 0.0
    return jacobian


def energy_integral(order: int) -> float:
    """Integrate |grad_x N|^2 over the singular quarter-annulus chart."""
    roots, weights = leggauss(order)
    a_nodes, a_weights = roots, weights
    t_nodes, t_weights = (roots + 1.0) / 2.0, weights / 2.0
    angle_nodes, angle_weights = (roots + 1.0) * math.pi / 4.0, weights * math.pi / 4.0
    a, t, angle = np.meshgrid(a_nodes, t_nodes, angle_nodes, indexing="ij")
    wa, wt, wangle = np.meshgrid(a_weights, t_weights, angle_weights, indexing="ij")

    radial_parameter = (a + 1.0) / 2.0
    radial_values = lagrange_q2(radial_parameter)[..., 2]
    radial_derivatives = lagrange_q2_derivative(radial_parameter)[..., 2] / 2.0
    axial_values = lagrange_q2(t)[..., 0]
    axial_derivatives = lagrange_q2_derivative(t)[..., 0]
    angular_parameter = 2.0 * angle / math.pi
    angular_values = lagrange_q2(angular_parameter)[..., 1]
    angular_derivatives = lagrange_q2_derivative(angular_parameter)[..., 1] * 2.0 / math.pi

    # A representative endpoint basis function touching one singular contact.
    parameter_gradient = np.stack(
        (
            radial_derivatives * axial_values * angular_values,
            radial_values * axial_derivatives * angular_values,
            radial_values * axial_values * angular_derivatives,
        ),
        axis=-1,
    )
    jacobian = local_map_jacobian(a, t, angle)
    determinant = np.linalg.det(jacobian)
    physical_gradient = np.linalg.solve(
        np.swapaxes(jacobian, -1, -2), parameter_gradient[..., None]
    )[..., 0]
    integrand = np.abs(determinant) * np.sum(physical_gradient**2, axis=-1)
    return float(np.sum(wa * wt * wangle * integrand))


def main() -> None:
    orders = (4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128)
    values = [{"order": order, "integral": energy_integral(order)} for order in orders]
    print(json.dumps({"quantity": "one Q2 scalar basis H1 seminorm squared", "orders": values}, indent=2))


if __name__ == "__main__":
    main()
