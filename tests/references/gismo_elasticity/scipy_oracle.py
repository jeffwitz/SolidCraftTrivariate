"""Independent SciPy elasticity routines for neutral rational Q2 manifests.

FieldCraft solves remain gated in ``solve_fieldcraft_reference``. The matrix
and boundary routines are also used by synthetic affine-patch qualification
tests; they do not call production Rust or G+Smo code.
"""

from __future__ import annotations

from dataclasses import dataclass
import itertools
import platform
from pathlib import Path
from typing import Callable, Iterable

import numpy as np
import scipy
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import spsolve


LOCKED_PYTHON = "3.12.3"
LOCKED_NUMPY = "2.4.4"
LOCKED_SCIPY = "1.17.1"
FROZEN_CASES = {"x64_y64", "x40_y80", "x80_y40", "x50_y74", "x51_y74"}
FIELDCRAFT_BLOCKED_GATES = (
    "independent analytic geometry-oracle audit for the five fixtures",
    "explicit pinned G+Smo and gsElasticity build",
    "actual gsDofMapper to canonical permutation for all 15 manifests",
    "FieldCraft h0 q16 agreement with the qualified independent oracle",
)


class OracleEnvironmentError(RuntimeError):
    pass


class FieldCraftGateError(RuntimeError):
    pass


@dataclass(frozen=True)
class OracleSolution:
    displacement: np.ndarray
    free_dofs: np.ndarray
    residual_ratio: float
    strain_energy: float


@dataclass(frozen=True)
class SurfaceLoad:
    vector: np.ndarray
    area: float
    resultant: np.ndarray
    moment: np.ndarray


def verify_environment() -> dict[str, str]:
    found = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
    expected = {"python": LOCKED_PYTHON, "numpy": LOCKED_NUMPY, "scipy": LOCKED_SCIPY}
    if found != expected:
        details = ", ".join(f"{key}={found[key]} (expected {expected[key]})" for key in expected if found[key] != expected[key])
        raise OracleEnvironmentError(f"SciPy oracle environment mismatch: {details}")
    return found


def gauss01(order: int) -> tuple[np.ndarray, np.ndarray]:
    if order < 1:
        raise ValueError("quadrature order must be positive")
    points, weights = np.polynomial.legendre.leggauss(order)
    return (points + 1.0) * 0.5, weights * 0.5


def _bernstein_q2(t: float) -> tuple[np.ndarray, np.ndarray]:
    return (
        np.array([(1.0 - t) ** 2, 2.0 * t * (1.0 - t), t**2]),
        np.array([-2.0 * (1.0 - t), 2.0 - 4.0 * t, 2.0 * t]),
    )


def rational_q2_basis(
    controls_homogeneous: Iterable[Iterable[float]], uvw: Iterable[float]
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Return rational basis, parametric derivatives, point, Jacobian, detJ.

    Local controls are u-major, v-middle, w-fastest homogeneous tuples
    ``(w*x, w*y, w*z, w)``. The Jacobian columns are physical derivatives with
    respect to ``(u, v, w)``.
    """
    control = np.asarray(controls_homogeneous, dtype=float)
    param = np.asarray(tuple(uvw), dtype=float)
    if control.shape != (27, 4) or param.shape != (3,):
        raise ValueError("Q2 evaluation requires 27 homogeneous controls and three parameters")
    if not np.all(np.isfinite(control)) or not np.all(np.isfinite(param)):
        raise ValueError("nonfinite Q2 input")
    if np.any(control[:, 3] <= 0.0):
        raise ValueError("rational Q2 weights must be positive")
    one_d = [_bernstein_q2(float(t)) for t in param]
    polynomial = np.empty(27, dtype=float)
    derivative = np.empty((27, 3), dtype=float)
    for i, j, k in itertools.product(range(3), repeat=3):
        local = (i * 3 + j) * 3 + k
        bu, du = one_d[0]
        bv, dv = one_d[1]
        bw, dw = one_d[2]
        polynomial[local] = bu[i] * bv[j] * bw[k]
        derivative[local] = (
            du[i] * bv[j] * bw[k],
            bu[i] * dv[j] * bw[k],
            bu[i] * bv[j] * dw[k],
        )
    weight = control[:, 3]
    denominator = float(polynomial @ weight)
    if not np.isfinite(denominator) or denominator <= 0.0:
        raise ValueError("nonpositive rational denominator")
    basis = polynomial * weight / denominator
    denominator_derivative = derivative.T @ weight
    d_basis = (derivative * weight[:, None] - basis[:, None] * denominator_derivative[None, :]) / denominator
    physical_control = control[:, :3] / weight[:, None]
    point = basis @ physical_control
    jacobian = physical_control.T @ d_basis
    determinant = float(np.linalg.det(jacobian))
    if not np.isfinite(determinant) or determinant <= 0.0:
        raise ValueError("nonpositive rational Q2 geometry Jacobian")
    return basis, d_basis, point, jacobian, determinant


def _map_by_patch(manifest: dict) -> dict[str, list[int]]:
    mapping = manifest["implementation_maps"]["rust"]
    if mapping["scalar_ndof"] != manifest["space"]["scalar_ndof"]:
        raise ValueError("manifest scalar map count mismatch")
    return dict(zip(mapping["patch_order"], mapping["local_to_global_scalar"], strict=True))


def _elasticity_local_matrix(
    controls: np.ndarray, young_mpa: float, poisson: float, order: int
) -> np.ndarray:
    if young_mpa <= 0.0 or not (-1.0 < poisson < 0.5):
        raise ValueError("invalid isotropic elastic material constants")
    shear = young_mpa / (2.0 * (1.0 + poisson))
    lame = young_mpa * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    nodes, weights = gauss01(order)
    local = np.zeros((81, 81), dtype=float)
    block = local.reshape(27, 3, 27, 3)
    for iu, u in enumerate(nodes):
        for iv, v in enumerate(nodes):
            for iw, w in enumerate(nodes):
                _basis, d_basis, _point, jacobian, det_j = rational_q2_basis(controls, (u, v, w))
                grad = d_basis @ np.linalg.inv(jacobian)
                dot = grad @ grad.T
                weight = weights[iu] * weights[iv] * weights[iw] * det_j
                for component_a in range(3):
                    for component_b in range(3):
                        term = shear * (
                            (dot if component_a == component_b else 0.0)
                            + np.outer(grad[:, component_b], grad[:, component_a])
                        )
                        term += lame * np.outer(grad[:, component_a], grad[:, component_b])
                        block[:, component_a, :, component_b] += weight * term
    return local


def assemble_stiffness(
    manifest: dict, young_mpa: float, poisson: float, order: int
) -> csr_matrix:
    """Assemble an interleaved vector stiffness matrix from neutral Q2 cells."""
    verify_environment()
    scalar_ndof = int(manifest["space"]["scalar_ndof"])
    patch_map = _map_by_patch(manifest)
    rows: list[np.ndarray] = []
    cols: list[np.ndarray] = []
    values: list[np.ndarray] = []
    for cell in manifest["cells"]:
        local_scalar = np.asarray(patch_map[cell["id"]], dtype=np.int64)
        if local_scalar.shape != (27,):
            raise ValueError(f"invalid local Q2 map for {cell['id']}")
        local_vector = (3 * local_scalar[:, None] + np.arange(3, dtype=np.int64)).ravel()
        controls = np.asarray(cell["controls_homogeneous"], dtype=float)
        matrix = _elasticity_local_matrix(controls, young_mpa, poisson, order)
        row, col = np.meshgrid(local_vector, local_vector, indexing="ij")
        rows.append(row.ravel())
        cols.append(col.ravel())
        values.append(matrix.ravel())
    assembled = coo_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
        shape=(3 * scalar_ndof, 3 * scalar_ndof),
    ).tocsr()
    assembled.sum_duplicates()
    return assembled


def load_fieldcraft_manifest(path: Path, index_path: Path | None = None) -> dict:
    """Load only an index-hash-checked manifest validated against source data."""
    verify_environment()
    import oracle as structural_oracle

    if index_path is None:
        raise ValueError("a frozen manifest index is required for FieldCraft assembly")
    return structural_oracle.load_manifest(path, index_path)


def assemble_fieldcraft_stiffness(
    manifest_path: Path,
    index_path: Path | None = None,
    young_mpa: float = 210000.0,
    poisson: float = 0.3,
    order: int = 16,
) -> csr_matrix:
    """Assemble K from one validated frozen manifest; this does not solve."""
    manifest = load_fieldcraft_manifest(manifest_path, index_path)
    if manifest.get("case") not in FROZEN_CASES:
        raise ValueError("expected a protocol-frozen FieldCraft manifest")
    return assemble_stiffness(manifest, young_mpa, poisson, order)


def _parse_side(side: str) -> tuple[int, bool]:
    if len(side) != 2 or side[0] not in "uvw" or side[1] not in "01":
        raise ValueError(f"invalid Q2 face side: {side}")
    return "uvw".index(side[0]), side[1] == "1"


def _face_nodes(axis: int, upper: bool) -> list[int]:
    free = [coordinate for coordinate in range(3) if coordinate != axis]
    result = []
    for a, b in itertools.product(range(3), repeat=2):
        q = [0, 0, 0]
        q[axis] = 2 if upper else 0
        q[free[0]], q[free[1]] = a, b
        result.append((q[0] * 3 + q[1]) * 3 + q[2])
    return result


def integrate_surface_load(
    manifest: dict,
    faces: Iterable[dict[str, str]],
    traction: Callable[[np.ndarray, np.ndarray], Iterable[float]],
    order: int,
) -> SurfaceLoad:
    """Integrate a physical traction callback on the listed oriented faces."""
    verify_environment()
    ndof = int(manifest["space"]["scalar_ndof"])
    patch_map = _map_by_patch(manifest)
    cells = {cell["id"]: cell for cell in manifest["cells"]}
    rhs = np.zeros(3 * ndof, dtype=float)
    nodes, weights = gauss01(order)
    area_total = 0.0
    resultant = np.zeros(3, dtype=float)
    moment = np.zeros(3, dtype=float)
    for face in faces:
        patch, side = face["patch"], face["side"]
        axis, upper = _parse_side(side)
        free = [coordinate for coordinate in range(3) if coordinate != axis]
        controls = np.asarray(cells[patch]["controls_homogeneous"], dtype=float)
        scalar_ids = np.asarray(patch_map[patch], dtype=np.int64)
        for ia, a in enumerate(nodes):
            for ib, b in enumerate(nodes):
                uvw = np.zeros(3, dtype=float)
                uvw[axis] = float(upper)
                uvw[free[0]], uvw[free[1]] = a, b
                basis, _d_basis, point, jacobian, _det_j = rational_q2_basis(controls, uvw)
                tangent_a, tangent_b = jacobian[:, free[0]], jacobian[:, free[1]]
                oriented = np.cross(tangent_a, tangent_b)
                sign = ((-1) ** axis) * (1 if upper else -1)
                oriented *= sign
                area_j = float(np.linalg.norm(oriented))
                if not np.isfinite(area_j) or area_j <= 0.0:
                    raise ValueError(f"degenerate surface map on {patch}:{side}")
                normal = oriented / area_j
                measure = area_j * weights[ia] * weights[ib]
                value = np.asarray(tuple(traction(point, normal)), dtype=float)
                if value.shape != (3,) or not np.all(np.isfinite(value)):
                    raise ValueError("traction callback must return a finite 3-vector")
                local_force = basis[:, None] * value[None, :] * measure
                local_vector = (3 * scalar_ids[:, None] + np.arange(3, dtype=np.int64)).ravel()
                np.add.at(rhs, local_vector, local_force.ravel())
                area_total += measure
                resultant += value * measure
                moment += np.cross(point, value) * measure
    return SurfaceLoad(rhs, area_total, resultant, moment)


def assemble_frozen_load(manifest: dict, order: int = 16) -> SurfaceLoad:
    """Integrate the protocol's uniform 6.25 MPa x-traction on y=50 mm."""
    faces = manifest["frozen_boundary_sets"]["load_faces"]
    return integrate_surface_load(
        manifest,
        faces,
        lambda _point, _normal: (6.25, 0.0, 0.0),
        order,
    )


def assemble_fieldcraft_load(manifest_path: Path, index_path: Path | None = None, order: int = 16) -> SurfaceLoad:
    """Assemble the frozen FieldCraft load from a validated manifest."""
    manifest = load_fieldcraft_manifest(manifest_path, index_path)
    if manifest.get("case") not in FROZEN_CASES:
        raise ValueError("expected a protocol-frozen FieldCraft manifest")
    return assemble_frozen_load(manifest, order)


def fixed_vector_dofs(manifest: dict, faces: Iterable[dict[str, str]]) -> np.ndarray:
    patch_map = _map_by_patch(manifest)
    fixed = set()
    for face in faces:
        axis, upper = _parse_side(face["side"])
        for local in _face_nodes(axis, upper):
            scalar = int(patch_map[face["patch"]][local])
            fixed.update((3 * scalar, 3 * scalar + 1, 3 * scalar + 2))
    return np.asarray(sorted(fixed), dtype=np.int64)


def frozen_support_dofs(manifest: dict) -> np.ndarray:
    """Return the three constrained components on the protocol's y=0 support."""
    return fixed_vector_dofs(manifest, manifest["frozen_boundary_sets"]["support_faces"])


def solve_reduced_system(
    stiffness: csr_matrix,
    rhs: np.ndarray,
    fixed_dofs: Iterable[int],
    fixed_values: np.ndarray | None = None,
) -> OracleSolution:
    """Solve a synthetic/test system with exact prescribed displacement DOFs."""
    verify_environment()
    force = np.asarray(rhs, dtype=float)
    if stiffness.shape != (len(force), len(force)):
        raise ValueError("stiffness and right-hand side dimensions differ")
    fixed = np.asarray(sorted(set(int(x) for x in fixed_dofs)), dtype=np.int64)
    if np.any(fixed < 0) or np.any(fixed >= len(force)):
        raise ValueError("fixed DOF outside the assembled system")
    values = np.zeros(len(fixed), dtype=float) if fixed_values is None else np.asarray(fixed_values, dtype=float)
    if values.shape != (len(fixed),):
        raise ValueError("fixed values must have one scalar per fixed DOF")
    mask = np.ones(len(force), dtype=bool)
    mask[fixed] = False
    free = np.flatnonzero(mask)
    displacement = np.zeros(len(force), dtype=float)
    displacement[fixed] = values
    reduced = stiffness[free][:, free].tocsc()
    reduced_rhs = force[free] - stiffness[free][:, fixed] @ values
    if len(free):
        displacement[free] = np.asarray(spsolve(reduced, reduced_rhs), dtype=float)
    residual = reduced @ displacement[free] - reduced_rhs
    residual_ratio = float(np.linalg.norm(residual) / max(np.linalg.norm(reduced_rhs), 1.0))
    energy = float(0.5 * displacement @ (stiffness @ displacement))
    return OracleSolution(displacement, free, residual_ratio, energy)


def solve_fieldcraft_reference(*_args, **_kwargs) -> OracleSolution:
    """Fail closed until the manifest/production correspondence gates pass."""
    missing = "; ".join(FIELDCRAFT_BLOCKED_GATES)
    raise FieldCraftGateError(f"FieldCraft SciPy reference solve remains locked: {missing}")
