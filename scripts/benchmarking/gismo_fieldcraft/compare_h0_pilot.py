#!/usr/bin/env python3
"""Compare the frozen FieldCraft h0 Rust/G+Smo pilot outputs.

This program is a post-run verifier only. It never assembles or solves a
mechanical system. Its gates are taken verbatim from the frozen S5.1 protocol
and h0 pilot sequence; missing or incompatible fields are an error.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.sparse import csr_matrix

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from h0_pilot_matrices import (
    MatrixSchemaError as ComparisonError,
    csr_from_gismo,
    csr_from_rust_assembly,
    csr_from_scipy,
)


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_MANIFEST = ROOT / "tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json"
DEFAULT_INDEX = ROOT / "tests/references/gismo_elasticity/manifests/index.json"
SCIPY_ORACLE_PATH = ROOT / "tests/references/gismo_elasticity/scipy_oracle.py"
BOUNDARY_LOAD_AUDIT = ROOT / "tests/references/gismo_elasticity/boundary_load_audit.json"
DEFAULT_AUTHORIZATION = ROOT / "tests/references/gismo_elasticity/fieldcraft_h0_pilot_authorization.json"
DEFAULT_GATE = ROOT / "tests/references/gismo_elasticity/fieldcraft_pre_run_gate_status.json"
DEFAULT_ENVIRONMENT = ROOT / "tests/references/gismo_elasticity/campaign_environment.json"
DEFAULT_SEQUENCE = ROOT / "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md"
EXPECTED_CASE = "x64_y64"
EXPECTED_LEVEL = 0
EXPECTED_QUADRATURES = (16, 32)
EXPECTED_SCALAR_DOFS = 171
EXPECTED_YOUNG_MPA = 210000.0
EXPECTED_POISSON = 0.3
EXPECTED_LOAD_N = np.array([2000.0, 0.0, 0.0])
THRESHOLDS = {
    "stiffness_relative_frobenius": 2.0e-8,
    "force_relative_l2": 2.0e-10,
    "displacement_coefficient_relative_l2": 2.0e-8,
    "displacement_physical_l2_relative": 2.0e-8,
    "strain_energy_relative": 2.0e-8,
    "independent_reduced_residual": 1.0e-9,
    "work_energy_balance": 1.0e-8,
    "force_balance": 1.0e-8,
    "moment_balance": 1.0e-8,
    "matrix_symmetry": 1.0e-12,
    "quadrature_energy_q16_q32_relative": 5.0e-8,
    "load_area_relative": 1.0e-10,
    "load_resultant_relative": 1.0e-10,
}
_SCIPY_ORACLE: Any | None = None


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read_json(path: Path, label: str) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ComparisonError(f"cannot read {label} JSON at {path}: {error}") from error
    if not isinstance(value, dict):
        raise ComparisonError(f"{label} must be a JSON object")
    return value


def _require(mapping: dict[str, Any], key: str, where: str) -> Any:
    if key not in mapping:
        raise ComparisonError(f"missing {where}.{key}")
    return mapping[key]


def _number(value: Any, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ComparisonError(f"{where} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise ComparisonError(f"{where} must be finite")
    return result


def _vector(value: Any, length: int, where: str) -> np.ndarray:
    if not isinstance(value, list) or len(value) != length:
        raise ComparisonError(f"{where} must be a list of {length} values")
    result = np.asarray([_number(item, f"{where}[{i}]") for i, item in enumerate(value)], dtype=float)
    return result


def _same_ids(value: Any, expected: np.ndarray, where: str) -> None:
    if not isinstance(value, list):
        raise ComparisonError(f"{where} must be an integer list")
    try:
        actual = np.asarray(value, dtype=np.int64)
    except (TypeError, ValueError, OverflowError) as error:
        raise ComparisonError(f"{where} must contain integer IDs") from error
    if actual.ndim != 1 or len(actual) != len(value) or not np.array_equal(actual, expected):
        raise ComparisonError(f"{where} does not match the frozen canonical IDs")


def _load_scipy_oracle():
    global _SCIPY_ORACLE
    if _SCIPY_ORACLE is not None:
        return _SCIPY_ORACLE
    spec = importlib.util.spec_from_file_location("sct_s51_scipy_oracle", SCIPY_ORACLE_PATH)
    if spec is None or spec.loader is None:
        raise ComparisonError("cannot load the frozen independent SciPy geometry evaluator")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    _SCIPY_ORACLE = module
    return _SCIPY_ORACLE


def _validate_manifest(manifest_path: Path, index_path: Path) -> dict[str, Any]:
    oracle_path = ROOT / "tests/references/gismo_elasticity/oracle.py"
    sys.path.insert(0, str(oracle_path.parent))
    import oracle as structure  # pylint: disable=import-outside-toplevel

    try:
        manifest = structure.load_manifest(manifest_path, index_path)
    except Exception as error:  # noqa: BLE001 - preserve oracle's exact refusal as context
        raise ComparisonError(f"frozen manifest validation failed: {error}") from error
    if manifest.get("schema") != "fieldcraft_rational_q2_c0_manifest_v1":
        raise ComparisonError("manifest is not the frozen rational Q2 C0 format")
    if manifest.get("case") != EXPECTED_CASE or manifest.get("space", {}).get("level") != EXPECTED_LEVEL:
        raise ComparisonError("manifest is not the frozen x64_y64 h0 case")
    if manifest.get("space", {}).get("scalar_ndof") != EXPECTED_SCALAR_DOFS:
        raise ComparisonError("frozen h0 manifest scalar DOF count is not 171")
    return manifest


@dataclass
class Run:
    engine: str
    order: int
    matrix: csr_matrix
    force: np.ndarray
    displacement: np.ndarray
    record: dict[str, Any]
    fixed: np.ndarray
    free: np.ndarray


def _expected_fixed(manifest: dict[str, Any]) -> np.ndarray:
    oracle = _load_scipy_oracle()
    return np.asarray(oracle.frozen_support_dofs(manifest), dtype=np.int64)


def _validate_rust_dof_map(record: dict[str, Any], manifest: dict[str, Any]) -> None:
    blocks = _require(record, "analysis_blocks", "rust_solve")
    if not isinstance(blocks, list):
        raise ComparisonError("rust_solve.analysis_blocks must be an array")
    rust_map = manifest["implementation_maps"]["rust"]
    expected_order = rust_map["patch_order"]
    expected_maps = dict(zip(expected_order, rust_map["local_to_global_scalar"], strict=True))
    expected_cells = {cell["id"]: cell for cell in manifest["cells"]}
    actual: dict[str, list[int]] = {}
    for i, block in enumerate(blocks):
        if not isinstance(block, dict):
            raise ComparisonError(f"rust_solve.analysis_blocks[{i}] must be an object")
        name = _require(block, "id", f"rust_solve.analysis_blocks[{i}]")
        dofs = _require(block, "dofs", f"rust_solve.analysis_blocks[{i}]")
        controls = _require(block, "controls", f"rust_solve.analysis_blocks[{i}]")
        if not isinstance(name, str) or name in actual or not isinstance(dofs, list) or not isinstance(controls, list):
            raise ComparisonError("Rust analysis blocks must have unique IDs and control/DOF arrays")
        if block.get("degrees") != [2, 2, 2] or block.get("control_order") != "u-major,v-major,w-fast":
            raise ComparisonError(f"Rust solve-job basis or control order differs for patch {name}")
        expected = expected_cells.get(name)
        if expected is None or not _projective_nets_equal(controls, expected["controls_homogeneous"]):
            raise ComparisonError(f"Rust solve-job homogeneous controls disagree with manifest for patch {name}")
        actual[name] = dofs
    if set(actual) != set(expected_maps):
        raise ComparisonError("Rust solve-job block IDs differ from the frozen manifest patch set")
    for name, expected in expected_maps.items():
        if actual[name] != expected:
            raise ComparisonError(f"Rust solve-job local-to-global map differs for patch {name}")


def _projective_nets_equal(left: Any, right: Any) -> bool:
    if not isinstance(left, list) or not isinstance(right, list) or len(left) != len(right):
        return False
    for lhs, rhs in zip(left, right, strict=True):
        if (not isinstance(lhs, list) or len(lhs) != 4 or not isinstance(rhs, list) or len(rhs) != 4
                or any(isinstance(v, bool) or not isinstance(v, int) for v in (*lhs, *rhs))
                or lhs[3] <= 0 or rhs[3] <= 0):
            return False
        if any(lhs[axis] * rhs[3] != rhs[axis] * lhs[3] for axis in range(3)):
            return False
    return True


def _validate_gismo_dof_map(record: dict[str, Any], manifest: dict[str, Any]) -> None:
    actual_rows = _require(record, "canonical_vector_maps_by_patch", "gismo")
    if not isinstance(actual_rows, list):
        raise ComparisonError("gismo.canonical_vector_maps_by_patch must be an array")
    expected_map = manifest["implementation_maps"]["gismo_expected"]
    expected_order = expected_map["patch_order"]
    expected_scalar = dict(zip(expected_order, expected_map["local_to_global_scalar"], strict=True))
    actual: dict[str, list[int]] = {}
    for i, row in enumerate(actual_rows):
        if not isinstance(row, dict):
            raise ComparisonError(f"gismo.canonical_vector_maps_by_patch[{i}] must be an object")
        patch = _require(row, "patch", f"gismo.canonical_vector_maps_by_patch[{i}]")
        ids = _require(row, "local_to_global_interleaved_xyz", f"gismo.canonical_vector_maps_by_patch[{i}]")
        if not isinstance(patch, str) or patch in actual or not isinstance(ids, list):
            raise ComparisonError("G+Smo patch maps must have unique patch names and ID arrays")
        actual[patch] = ids
    if set(actual) != set(expected_scalar):
        raise ComparisonError("G+Smo canonical patch map differs from the frozen patch set")
    for patch, scalar_ids in expected_scalar.items():
        expected = [3 * scalar + component for scalar in scalar_ids for component in range(3)]
        if actual[patch] != expected:
            raise ComparisonError(f"G+Smo canonical vector map differs for patch {patch}")


def _rust_faces(record: dict[str, Any], field: str) -> list[tuple[str, str]]:
    groups = record.get(field)
    if not isinstance(groups, list):
        raise ComparisonError(f"rust_solve.{field} must be an array")
    result: list[tuple[str, str]] = []
    for i, group in enumerate(groups):
        if not isinstance(group, dict) or not isinstance(group.get("faces"), list):
            raise ComparisonError(f"rust_solve.{field}[{i}].faces must be an array")
        for face in group["faces"]:
            if not isinstance(face, list) or len(face) != 2 or not all(isinstance(v, str) for v in face):
                raise ComparisonError(f"rust_solve.{field}[{i}] has an invalid semantic face identity")
            result.append((face[0], face[1]))
        if field == "supports" and group.get("components") != [0, 1, 2]:
            raise ComparisonError("Rust support must constrain all three displacement components")
    return result


def _validate_rust_boundary_identity(record: dict[str, Any], manifest: dict[str, Any]) -> None:
    expected_support = sorted((face["patch"], face["side"]) for face in manifest["frozen_boundary_sets"]["support_faces"])
    expected_load = sorted((face["patch"], face["side"]) for face in manifest["frozen_boundary_sets"]["load_faces"])
    if sorted(_rust_faces(record, "supports")) != expected_support:
        raise ComparisonError("Rust solve-job support identities differ from the frozen semantic selection")
    if sorted(_rust_faces(record, "loads")) != expected_load:
        raise ComparisonError("Rust solve-job load identities differ from the frozen semantic selection")


def _validate_metadata(record: dict[str, Any], engine: str, order: int, manifest_sha: str) -> None:
    expected_schema = {
        "scipy": "fieldcraft_scipy_h0_reference_v1",
        "rust_assembly": "rust_gismo_fieldcraft_h0_assembly_v1",
        "rust_solve": "solidcraft_mechanical_result_v1",
        "gismo": "gismo_fieldcraft_elasticity_run_v1",
    }[engine]
    if record.get("schema") != expected_schema:
        raise ComparisonError(f"{engine} schema must be {expected_schema}")
    if engine in ("scipy", "rust_assembly"):
        if record.get("case") != EXPECTED_CASE or record.get("level") != EXPECTED_LEVEL:
            raise ComparisonError(f"{engine} result is not x64_y64 h0")
        order_value = record.get("quadrature_order")
        source_hash = record.get("manifest_sha256") if engine == "scipy" else record.get("source_manifest_sha256")
    elif engine == "rust_solve":
        job = _require(record, "job", "rust_solve")
        if not isinstance(job, dict) or job.get("schema") != "solidcraft_mechanical_job_v1" or job.get("order") != order:
            raise ComparisonError("Rust solve-job result does not carry the requested quadrature job")
        order_value = job.get("order")
        source_hash = None
        if record.get("scalar_dofs") != EXPECTED_SCALAR_DOFS:
            raise ComparisonError("Rust solve-job scalar DOF count is not 171")
    else:
        if record.get("case") != EXPECTED_CASE or record.get("level") != EXPECTED_LEVEL:
            raise ComparisonError("G+Smo result is not x64_y64 h0")
        order_value = record.get("quadrature_order_per_direction")
        source_hash = record.get("input_hashes", {}).get("source_manifest_json")
        if record.get("status") != "mechanics_solved" or record.get("solver_invoked") is not True:
            raise ComparisonError("G+Smo record is not a completed mechanics solve")
        if record.get("solver") != "gsSparseSolver<>::CGDiagonal":
            raise ComparisonError("G+Smo solver is not the frozen CGDiagonal solver")
        if record.get("solver_tolerance") != 1.0e-10 or record.get("solver_max_iterations") != 20000:
            raise ComparisonError("G+Smo solver controls differ from the frozen protocol")
    if order_value != order:
        raise ComparisonError(f"{engine} output quadrature order differs from q{order}")
    if source_hash is not None and source_hash != manifest_sha:
        raise ComparisonError(f"{engine} output manifest hash differs from the frozen manifest")
    if engine == "scipy" and record.get("mechanics_solved") is not True:
        raise ComparisonError("SciPy result is not a solved record")
    if engine == "rust_assembly" and record.get("mechanics_solved") is not False:
        raise ComparisonError("Rust assembly driver must identify its output as unsolved")
    if engine == "rust_assembly" and record.get("scalar_dof_count") != EXPECTED_SCALAR_DOFS:
        raise ComparisonError("Rust assembly scalar DOF count is not 171")


def _make_run(
    engine: str,
    order: int,
    record: dict[str, Any],
    manifest: dict[str, Any],
    manifest_sha: str,
    matrix: csr_matrix | None = None,
    force: np.ndarray | None = None,
    fixed: np.ndarray | None = None,
) -> Run:
    _validate_metadata(record, engine, order, manifest_sha)
    ndof = 3 * EXPECTED_SCALAR_DOFS
    fixed_expected = _expected_fixed(manifest)
    if engine == "scipy":
        matrix = csr_from_scipy(record, EXPECTED_SCALAR_DOFS)
        force = _vector(record.get("rhs_interleaved_xyz"), ndof, "scipy.rhs_interleaved_xyz")
        displacement = _vector(record.get("displacement_interleaved_xyz"), ndof, "scipy.displacement_interleaved_xyz")
        fixed = np.asarray(record.get("fixed_vector_dofs"), dtype=np.int64)
        free = np.asarray(record.get("free_vector_dofs"), dtype=np.int64)
    elif engine == "rust_assembly":
        matrix = csr_from_rust_assembly(record, EXPECTED_SCALAR_DOFS, 10)
        force = _vector(record.get("rhs_interleaved_xyz"), ndof, "rust_assembly.rhs_interleaved_xyz")
        displacement = np.zeros(ndof)
        fixed = fixed_expected
        free = np.setdiff1d(np.arange(ndof, dtype=np.int64), fixed)
    elif engine == "rust_solve":
        _validate_rust_dof_map(record, manifest)
        _validate_rust_boundary_identity(record, manifest)
        displacement = _vector(record.get("displacement_mm_xyz"), ndof, "rust_solve.displacement_mm_xyz")
        force = _vector(record.get("force_n_xyz"), ndof, "rust_solve.force_n_xyz")
        if matrix is None:
            raise ComparisonError("Rust solve result requires its paired assembly-only K/F record")
        fixed = fixed_expected
        free = np.setdiff1d(np.arange(ndof, dtype=np.int64), fixed)
    else:
        _validate_gismo_dof_map(record, manifest)
        matrix = csr_from_gismo(record, EXPECTED_SCALAR_DOFS)
        force = _vector(record.get("canonical_full_force"), ndof, "gismo.canonical_full_force")
        displacement = _vector(record.get("canonical_displacement_xyz_interleaved"), ndof, "gismo.canonical_displacement_xyz_interleaved")
        fixed = np.asarray(_require(record, "canonical_fixed_ids", "gismo"), dtype=np.int64)
        free = np.asarray(_require(record, "canonical_free_ids", "gismo"), dtype=np.int64)
    assert matrix is not None and force is not None and fixed is not None
    if matrix.shape != (ndof, ndof) or force.shape != (ndof,):
        raise ComparisonError(f"{engine} matrix/vector dimensions do not match 513 vector DOFs")
    if not np.all(np.isfinite(matrix.data)):
        raise ComparisonError(f"{engine} stiffness matrix contains nonfinite entries")
    if not np.array_equal(np.sort(fixed), fixed_expected):
        raise ComparisonError(f"{engine} fixed vector DOFs differ from the frozen support faces")
    expected_free = np.setdiff1d(np.arange(ndof, dtype=np.int64), fixed_expected)
    if not np.array_equal(np.sort(free), expected_free):
        raise ComparisonError(f"{engine} free vector DOFs differ from the frozen support complement")
    return Run(engine, order, matrix, force, displacement, record, fixed_expected, expected_free)


def _relative(actual: np.ndarray, expected: np.ndarray, norm: str = "l2") -> float:
    difference = actual - expected
    if norm == "frobenius":
        numerator = float(np.linalg.norm(difference.data))
        denominator = float(np.linalg.norm(expected.data))
    else:
        numerator = float(np.linalg.norm(difference))
        denominator = float(np.linalg.norm(expected))
    if denominator == 0.0:
        return 0.0 if numerator == 0.0 else math.inf
    return numerator / denominator


def _vector_relative(a: np.ndarray, b: np.ndarray) -> float:
    denominator = float(np.linalg.norm(b))
    numerator = float(np.linalg.norm(a - b))
    return 0.0 if denominator == 0.0 and numerator == 0.0 else (math.inf if denominator == 0.0 else numerator / denominator)


def _matrix_energy(run: Run) -> float:
    return 0.5 * float(run.displacement @ (run.matrix @ run.displacement))


def _physical_l2_error(manifest: dict[str, Any], candidate: np.ndarray, reference: np.ndarray, order: int = 32) -> float:
    """Integrate displacement difference with the independent q32 Q2 evaluator."""
    oracle = _load_scipy_oracle()
    gauss, weights = oracle.gauss01(order)
    patch_map = dict(zip(
        manifest["implementation_maps"]["rust"]["patch_order"],
        manifest["implementation_maps"]["rust"]["local_to_global_scalar"],
        strict=True,
    ))
    cells_by_id = {cell["id"]: cell for cell in manifest["cells"]}
    error2 = 0.0
    reference2 = 0.0
    for cell in manifest["cells"]:
        controls = cell["controls_homogeneous"]
        scalar_ids = np.asarray(patch_map[cell["id"]], dtype=np.int64)
        vector_ids = (3 * scalar_ids[:, None] + np.arange(3, dtype=np.int64)).ravel()
        candidate_local = candidate[vector_ids].reshape(27, 3)
        reference_local = reference[vector_ids].reshape(27, 3)
        for i, u in enumerate(gauss):
            for j, v in enumerate(gauss):
                for k, w in enumerate(gauss):
                    basis, _db, _point, _jac, det = oracle.rational_q2_basis(controls, (u, v, w))
                    measure = det * weights[i] * weights[j] * weights[k]
                    error = basis @ (candidate_local - reference_local)
                    ref = basis @ reference_local
                    error2 += measure * float(error @ error)
                    reference2 += measure * float(ref @ ref)
    if reference2 <= 0.0:
        raise ComparisonError("q32 physical L2 reference displacement norm is zero")
    return math.sqrt(error2 / reference2)


def _coordinates(manifest: dict[str, Any]) -> list[tuple[Fraction, Fraction, Fraction]]:
    count = EXPECTED_SCALAR_DOFS
    homogeneous_points: list[tuple[int, int, int, int] | None] = [None] * count
    patch_map = dict(zip(
        manifest["implementation_maps"]["rust"]["patch_order"],
        manifest["implementation_maps"]["rust"]["local_to_global_scalar"],
        strict=True,
    ))
    for cell in manifest["cells"]:
        ids = patch_map[cell["id"]]
        homogeneous = cell["controls_homogeneous"]
        if len(homogeneous) != len(ids):
            raise ComparisonError(f"manifest control count differs from scalar map for {cell['id']}")
        for scalar, raw in zip(ids, homogeneous, strict=True):
            if not isinstance(raw, list) or len(raw) != 4:
                raise ComparisonError("manifest homogeneous control must have four integer coefficients")
            if any(isinstance(value, bool) or not isinstance(value, int) for value in raw):
                raise ComparisonError("manifest homogeneous controls must retain their exact integer coefficients")
            point = tuple(raw)
            if point[3] <= 0:
                raise ComparisonError("manifest homogeneous control has a nonpositive weight")
            previous = homogeneous_points[scalar]
            if previous is not None and any(point[axis] * previous[3] != previous[axis] * point[3] for axis in range(3)):
                raise ComparisonError(f"manifest gives inexactly inconsistent physical controls for scalar DOF {scalar}")
            if previous is None:
                homogeneous_points[scalar] = point
    if any(point is None for point in homogeneous_points):
        raise ComparisonError("manifest does not provide a physical point for every canonical scalar DOF")
    return [
        tuple(Fraction(point[axis], point[3]) for axis in range(3))
        for point in homogeneous_points
    ]


def _coordinates_from_rust(record: dict[str, Any]) -> list[tuple[Fraction, Fraction, Fraction]]:
    points: list[tuple[int, int, int, int] | None] = [None] * EXPECTED_SCALAR_DOFS
    for block in _require(record, "analysis_blocks", "rust_solve"):
        controls = _require(block, "controls", "rust_solve.analysis_block")
        dofs = _require(block, "dofs", "rust_solve.analysis_block")
        if len(controls) != len(dofs):
            raise ComparisonError("Rust analysis block controls and DOFs have different lengths")
        for dof, raw in zip(dofs, controls, strict=True):
            if (isinstance(dof, bool) or not isinstance(dof, int) or not 0 <= dof < len(points)
                    or not isinstance(raw, list) or len(raw) != 4
                    or any(isinstance(v, bool) or not isinstance(v, int) for v in raw) or raw[3] <= 0):
                raise ComparisonError("Rust analysis controls/DOFs are not exact positive-weight homogeneous data")
            current = tuple(raw)
            previous = points[dof]
            if previous is not None and any(current[a] * previous[3] != previous[a] * current[3] for a in range(3)):
                raise ComparisonError(f"Rust blocks disagree on the exact position of scalar DOF {dof}")
            points[dof] = current if previous is None else previous
    if any(point is None for point in points):
        raise ComparisonError("Rust analysis blocks do not cover every canonical scalar DOF")
    return [tuple(Fraction(point[axis], point[3]) for axis in range(3)) for point in points]


def _reaction_moments(
    coords: list[tuple[Fraction, Fraction, Fraction]], applied_nodes: np.ndarray,
    support_nodes: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float]:
    applied_moment = np.zeros(3)
    support_moment = np.zeros(3)
    arm = 1.0
    for point, applied_node, support_node in zip(coords, applied_nodes, support_nodes, strict=True):
        x, y, z = (float(component) for component in point)
        applied_moment += np.array([y * applied_node[2] - z * applied_node[1],
                                    z * applied_node[0] - x * applied_node[2],
                                    x * applied_node[1] - y * applied_node[0]])
        support_moment += np.array([y * support_node[2] - z * support_node[1],
                                    z * support_node[0] - x * support_node[2],
                                    x * support_node[1] - y * support_node[0]])
        arm = max(arm, math.sqrt(x * x + y * y + z * z))
    return applied_moment, support_moment, arm


def _validate_reported_reactions(
    run: Run, residual: np.ndarray, support_nodes: np.ndarray, support: np.ndarray,
    support_moment: np.ndarray,
) -> None:
    if run.engine == "scipy":
        for field in ("reaction_interleaved_xyz", "support_reaction_interleaved_xyz"):
            recorded = _vector(run.record.get(field), len(residual), f"scipy.{field}")
            if _vector_relative(recorded, support_nodes.reshape(-1)) > THRESHOLDS["independent_reduced_residual"]:
                raise ComparisonError(f"SciPy {field} differs from independently reconstructed K*u-F reactions")
    if run.engine == "rust_solve":
        recorded = _vector(run.record.get("support_reaction_n"), 3, "rust_solve.support_reaction_n")
        if _vector_relative(recorded, support) > THRESHOLDS["force_balance"]:
            raise ComparisonError("Rust reported support resultant differs from fixed-DOF K*u-F reactions")
        recorded_moment = _vector(run.record.get("support_moment_n_mm"), 3, "rust_solve.support_moment_n_mm")
        if _vector_relative(recorded_moment, support_moment) > THRESHOLDS["moment_balance"]:
            raise ComparisonError("Rust support moment differs from moment reconstructed from fixed residuals")


def _validate_gismo_residuals(run: Run, residual: np.ndarray, support: np.ndarray) -> None:
    recorded = _vector(run.record.get("canonical_full_residual"), len(residual), "gismo.canonical_full_residual")
    error = float(np.linalg.norm(recorded - residual) / max(float(np.linalg.norm(run.force)), 1.0))
    if error > THRESHOLDS["independent_reduced_residual"]:
        raise ComparisonError("G+Smo recorded full residual differs from independently reconstructed K*u-F")
    reaction_rows = run.record.get("canonical_fixed_reactions")
    if not isinstance(reaction_rows, list):
        raise ComparisonError("gismo.canonical_fixed_reactions must be an array")
    reaction_by_id = {}
    for row in reaction_rows:
        if not isinstance(row, dict) or not isinstance(row.get("canonical_vector_id"), int):
            raise ComparisonError("G+Smo fixed-reaction entries must have canonical vector IDs")
        reaction_by_id[row["canonical_vector_id"]] = _number(row.get("reaction_n"), "gismo fixed reaction")
    if set(reaction_by_id) != set(run.fixed.tolist()):
        raise ComparisonError("G+Smo fixed-reaction IDs differ from the frozen support set")
    delta = np.asarray([reaction_by_id[int(i)] - residual[int(i)] for i in run.fixed])
    if float(np.linalg.norm(delta) / max(float(np.linalg.norm(residual[run.fixed])), 1.0)) > THRESHOLDS["independent_reduced_residual"]:
        raise ComparisonError("G+Smo per-DOF support reactions differ from K*u-F")
    if _vector_relative(_vector(run.record.get("support_reaction_resultant_n"), 3, "gismo.support_reaction_resultant_n"), support) > THRESHOLDS["force_balance"]:
        raise ComparisonError("G+Smo support reaction resultant differs from fixed residual sum")
    reduced_force = _vector(run.record.get("canonical_reduced_force"), len(run.force), "gismo.canonical_reduced_force")
    if float(np.linalg.norm(reduced_force[run.fixed])) > THRESHOLDS["force_relative_l2"] * max(float(np.linalg.norm(run.force)), 1.0):
        raise ComparisonError("G+Smo reduced force is nonzero on fixed canonical DOFs")
    if _vector_relative(reduced_force[run.free], run.force[run.free]) > THRESHOLDS["force_relative_l2"]:
        raise ComparisonError("G+Smo reduced force differs from the canonical full force on free DOFs")
    difference = _number(run.record.get("reduced_force_vs_full_free_max_abs_difference"), "gismo.reduced_force_vs_full_free_max_abs_difference")
    if difference > THRESHOLDS["force_relative_l2"] * max(float(np.linalg.norm(run.force)), 1.0):
        raise ComparisonError("G+Smo internal full/reduced force difference exceeds the frozen force gate")


def _evaluate_run(run: Run, coords: list[tuple[Fraction, Fraction, Fraction]]) -> dict[str, float]:
    residual = np.asarray(run.matrix @ run.displacement - run.force, dtype=float)
    residual_ratio = float(np.linalg.norm(residual[run.free]) / max(float(np.linalg.norm(run.force[run.free])), 1.0))
    symmetry = float(np.linalg.norm((run.matrix - run.matrix.T).data) / max(float(np.linalg.norm(run.matrix.data)), 1.0))
    energy = _matrix_energy(run)
    work = float(run.force @ run.displacement)
    work_error = abs(work - 2.0 * energy) / max(abs(work), abs(2.0 * energy), 1.0)
    applied_nodes = run.force.reshape(-1, 3)
    applied = applied_nodes.sum(axis=0)
    support_nodes = np.zeros_like(applied_nodes)
    fixed_mask = np.zeros(3 * len(coords), dtype=bool)
    fixed_mask[run.fixed] = True
    support_nodes.reshape(-1)[fixed_mask] = residual[run.fixed]
    support = support_nodes.sum(axis=0)
    applied_moment, support_moment, arm = _reaction_moments(coords, applied_nodes, support_nodes)
    _validate_reported_reactions(run, residual, support_nodes, support, support_moment)
    if run.engine == "gismo":
        _validate_gismo_residuals(run, residual, support)
    force_balance = float(np.linalg.norm(applied + support) / max(float(np.linalg.norm(applied)), 1.0))
    moment_balance = float(np.linalg.norm(applied_moment + support_moment) / max(float(np.linalg.norm(applied)) * arm, 1.0))
    return {
        "energy_n_mm": energy, "work_n_mm": work,
        "reduced_residual_ratio": residual_ratio, "symmetry_defect": symmetry,
        "work_energy_balance": work_error, "force_balance": force_balance,
        "moment_balance": moment_balance,
        "applied_resultant_n_xyz": [float(x) for x in applied],
        "applied_moment_n_mm_xyz": [float(x) for x in applied_moment],
        "support_reaction_resultant_n_xyz": [float(x) for x in support],
        "support_reaction_moment_n_mm_xyz": [float(x) for x in support_moment],
    }


def _gate(report: dict[str, Any], name: str, value: float, limit: float, comparator: str = "<=") -> None:
    passed = value <= limit
    report["gates"][name] = {"value": value, "limit": limit, "comparator": comparator, "passed": passed}
    if not passed:
        report["failures"].append(f"{name}={value:.17g} exceeds {limit:.17g}")


def _assert_close_vector(actual: Any, expected: np.ndarray, name: str, limit: float, report: dict[str, Any]) -> None:
    got = _vector(actual, len(expected), name)
    error = _vector_relative(got, expected)
    _gate(report, name, error, limit)


def _build_runs(
    manifest: dict[str, Any],
    manifest_sha: str,
    records: dict[str, dict[int, dict[str, Any]]],
) -> tuple[dict[str, dict[int, Run]], list[tuple[Fraction, Fraction, Fraction]]]:
    engines = ("scipy", "rust_assembly", "rust_solve", "gismo")
    for engine in engines:
        if set(records.get(engine, {})) != set(EXPECTED_QUADRATURES):
            raise ComparisonError(f"{engine} requires exactly q16 and q32 records")
    coords = _coordinates(manifest)
    runs: dict[str, dict[int, Run]] = {engine: {} for engine in engines}
    for q in EXPECTED_QUADRATURES:
        for engine in ("scipy", "rust_assembly", "gismo"):
            runs[engine][q] = _make_run(engine, q, records[engine][q], manifest, manifest_sha)
        runs["rust_solve"][q] = _make_run(
            "rust_solve", q, records["rust_solve"][q], manifest, manifest_sha,
            matrix=runs["rust_assembly"][q].matrix,
            force=runs["rust_assembly"][q].force,
        )
    return runs, coords


def _evaluate_all_runs(
    report: dict[str, Any], runs: dict[str, dict[int, Run]], records: dict[str, dict[int, dict[str, Any]]],
    coords: list[tuple[Fraction, Fraction, Fraction]],
) -> None:
    for q in EXPECTED_QUADRATURES:
        for engine in ("scipy", "rust_solve", "gismo"):
            run = runs[engine][q]
            run_coords = _coordinates_from_rust(records[engine][q]) if engine == "rust_solve" else coords
            metrics = _evaluate_run(run, run_coords)
            report["runs"].setdefault(engine, {})[f"q{q}"] = metrics
            for key, threshold in (("reduced_residual_ratio", "independent_reduced_residual"),
                                   ("symmetry_defect", "matrix_symmetry"),
                                   ("work_energy_balance", "work_energy_balance"),
                                   ("force_balance", "force_balance"), ("moment_balance", "moment_balance")):
                _gate(report, f"{engine}_q{q}_{key}", metrics[key], THRESHOLDS[threshold])
            reported_field, threshold = {
                "scipy": ("solver_residual_ratio", "independent_reduced_residual"),
                "rust_solve": ("relative_residual", "independent_reduced_residual"),
                "gismo": ("reduced_residual_ratio", "independent_reduced_residual"),
            }[engine]
            _gate(report, f"{engine}_q{q}_reported_solver_residual",
                  _number(records[engine][q].get(reported_field), f"{engine}.{reported_field}"), THRESHOLDS[threshold])
            if engine == "gismo":
                _gate(report, f"gismo_q{q}_reported_cg_error",
                      _number(records[engine][q].get("cg_reported_error"), "gismo.cg_reported_error"), 1.0e-10)
                iterations = records[engine][q].get("cg_iterations")
            elif engine == "rust_solve":
                iterations = records[engine][q].get("iterations")
            else:
                iterations = 1
            if isinstance(iterations, bool) or not isinstance(iterations, int) or not 1 <= iterations <= 20000:
                report["failures"].append(f"{engine}_q{q} iteration count is invalid")


def _compare_q16_matrices_and_displacements(
    report: dict[str, Any], manifest: dict[str, Any], runs: dict[str, dict[int, Run]],
) -> None:
    reference = runs["scipy"][16]
    for engine in ("rust_assembly", "gismo"):
        _gate(report, f"{engine}_q16_stiffness_vs_scipy",
              _relative(runs[engine][16].matrix, reference.matrix, norm="frobenius"), THRESHOLDS["stiffness_relative_frobenius"])
        _gate(report, f"{engine}_q16_force_vs_scipy",
              _vector_relative(runs[engine][16].force, reference.force), THRESHOLDS["force_relative_l2"])
    _gate(report, "rust_gismo_q16_stiffness_cross_defect",
          _relative(runs["rust_assembly"][16].matrix, runs["gismo"][16].matrix, norm="frobenius"), THRESHOLDS["stiffness_relative_frobenius"])
    _gate(report, "rust_gismo_q16_force_cross_defect",
          _vector_relative(runs["rust_assembly"][16].force, runs["gismo"][16].force), THRESHOLDS["force_relative_l2"])
    for q in EXPECTED_QUADRATURES:
        _gate(report, f"rust_solve_q{q}_force_vs_assembly",
              _vector_relative(runs["rust_solve"][q].force, runs["rust_assembly"][q].force), THRESHOLDS["force_relative_l2"])
    for engine in ("rust_solve", "gismo"):
        _gate(report, f"{engine}_q16_displacement_coefficient_vs_scipy",
              _vector_relative(runs[engine][16].displacement, reference.displacement), THRESHOLDS["displacement_coefficient_relative_l2"])
        error = _physical_l2_error(manifest, runs[engine][16].displacement, reference.displacement, order=32)
        _gate(report, f"{engine}_q16_displacement_physical_l2_vs_scipy", error, THRESHOLDS["displacement_physical_l2_relative"])


def _compare_energy_gates(
    report: dict[str, Any], runs: dict[str, dict[int, Run]], records: dict[str, dict[int, dict[str, Any]]],
) -> None:
    energy_by_engine: dict[str, dict[int, float]] = {}
    for engine in ("scipy", "rust_solve", "gismo"):
        energy_by_engine[engine] = {}
        for q in EXPECTED_QUADRATURES:
            computed = _matrix_energy(runs[engine][q])
            energy_by_engine[engine][q] = computed
            reported = _number(records[engine][q].get("strain_energy_n_mm"), f"{engine}.q{q}.strain_energy_n_mm")
            error = abs(reported - computed) / max(abs(computed), 1.0)
            _gate(report, f"{engine}_q{q}_reported_energy_vs_matrix", error, THRESHOLDS["strain_energy_relative"])
        delta = abs(energy_by_engine[engine][16] - energy_by_engine[engine][32]) / max(abs(energy_by_engine[engine][32]), 1.0)
        _gate(report, f"{engine}_q16_q32_energy_adequacy", delta, THRESHOLDS["quadrature_energy_q16_q32_relative"])
    for engine in ("rust_solve", "gismo"):
        error = abs(energy_by_engine[engine][16] - energy_by_engine["scipy"][16]) / max(abs(energy_by_engine["scipy"][16]), 1.0)
        _gate(report, f"{engine}_q16_energy_vs_scipy", error, THRESHOLDS["strain_energy_relative"])
    cross = abs(energy_by_engine["rust_solve"][16] - energy_by_engine["gismo"][16]) / max(
        abs(energy_by_engine["scipy"][16]), 1.0
    )
    _gate(report, "rust_gismo_q16_energy_cross_defect", cross, 2.0e-8)


def _compare_reported_equilibrium(report: dict[str, Any], records: dict[str, dict[int, dict[str, Any]]]) -> None:
    for q in EXPECTED_QUADRATURES:
        rust = records["rust_solve"][q]
        _gate(report, f"rust_solve_q{q}_reported_force_balance",
              _number(rust.get("relative_force_balance"), "rust_solve.relative_force_balance"), THRESHOLDS["force_balance"])
        _gate(report, f"rust_solve_q{q}_reported_moment_balance",
              _number(rust.get("relative_moment_balance"), "rust_solve.relative_moment_balance"), THRESHOLDS["moment_balance"])
        gismo = records["gismo"][q]
        _gate(report, f"gismo_q{q}_reported_force_balance",
              _number(gismo.get("force_balance_relative_error"), "gismo.force_balance_relative_error"), THRESHOLDS["force_balance"])


def _validate_gismo_boundaries(record: dict[str, Any], manifest: dict[str, Any]) -> None:
    for key, manifest_key in (("load", "load_faces"), ("support", "support_faces")):
        boundary = record.get("boundary", {}).get(key, {})
        expected = sorted((face["patch"], face["side"]) for face in manifest["frozen_boundary_sets"][manifest_key])
        actual = boundary.get("faces")
        if boundary.get("face_count") != len(expected) or boundary.get("identities_verified") is not True:
            raise ComparisonError(f"G+Smo {key} boundary identities are not verified")
        if not isinstance(actual, list) or sorted((face.get("patch"), face.get("side")) for face in actual) != expected:
            raise ComparisonError(f"G+Smo {key} boundary identities differ from the frozen manifest")


def _computed_applied_moment(
    engine: str, order: int, report: dict[str, Any], runs: dict[str, dict[int, Run]],
    coords: list[tuple[Fraction, Fraction, Fraction]],
) -> np.ndarray:
    if engine == "rust_assembly":
        # Assembly-only records have no solved-run metrics. Reconstruct the applied
        # moment directly from their canonical nodal force and the frozen coordinates.
        applied_nodes = runs[engine][order].force.reshape(-1, 3)
        return _reaction_moments(coords, applied_nodes, np.zeros_like(applied_nodes))[0]
    return np.asarray(report["runs"][engine][f"q{order}"]["applied_moment_n_mm_xyz"], dtype=float)


def _compare_load_and_boundary_gates(
    report: dict[str, Any], manifest: dict[str, Any], records: dict[str, dict[int, dict[str, Any]]],
    runs: dict[str, dict[int, Run]], coords: list[tuple[Fraction, Fraction, Fraction]],
    boundary_audit: dict[str, Any] | None, enforce_fieldcraft: bool,
) -> None:
    scipy = records["scipy"][16]
    resultant = _vector(scipy.get("applied_resultant_n_xyz"), 3, "scipy.applied_resultant_n_xyz")
    rust_assembly = records["rust_assembly"][16]
    computed_force = runs["rust_assembly"][16].force.reshape(-1, 3).sum(axis=0)
    _gate(report, "rust_assembly_q16_reported_applied_resultant",
          _vector_relative(_vector(rust_assembly.get("applied_resultant_n_xyz"), 3, "rust_assembly.applied_resultant_n_xyz"), computed_force),
          THRESHOLDS["load_resultant_relative"])
    gismo = records["gismo"][16]
    _validate_gismo_boundaries(gismo, manifest)
    if enforce_fieldcraft:
        _gate(report, "scipy_q16_loaded_area", abs(_number(scipy.get("loaded_area_mm2"), "scipy.loaded_area_mm2") - 320.0) / 320.0, THRESHOLDS["load_area_relative"])
        _gate(report, "scipy_q16_applied_resultant", _vector_relative(resultant, EXPECTED_LOAD_N), THRESHOLDS["load_resultant_relative"])
        for engine in ("rust_assembly", "rust_solve", "gismo"):
            record = records[engine][16]
            field = "applied_resultant_n_xyz" if engine == "rust_assembly" else "applied_resultant_n"
            engine_resultant = _vector(record.get(field), 3, f"{engine}.{field}")
            _gate(report, f"{engine}_q16_applied_resultant_vs_target", _vector_relative(engine_resultant, EXPECTED_LOAD_N), THRESHOLDS["load_resultant_relative"])
            _gate(report, f"{engine}_q16_applied_resultant_vs_scipy", _vector_relative(engine_resultant, resultant), THRESHOLDS["load_resultant_relative"])
            if engine == "rust_assembly":
                area = _number(record.get("loaded_area_mm2"), "rust_assembly.loaded_area_mm2")
                _gate(report, "rust_assembly_q16_loaded_area", abs(area - 320.0) / 320.0, THRESHOLDS["load_area_relative"])
        if boundary_audit is None:
            raise ComparisonError("boundary_load_audit is required for the frozen FieldCraft area/moment gate")
        entry = boundary_audit.get("entries", {}).get("x64_y64_h0")
        if not isinstance(entry, dict) or entry.get("manifest_sha256") != report["manifest_sha256"]:
            raise ComparisonError("boundary load audit is missing or not pinned to the frozen manifest")
        audit_q16 = entry.get("q16_surface_integral", {})
        if audit_q16.get("all_relative_errors_le_1e-10") is not True:
            raise ComparisonError("independent q16 surface-integral audit did not pass")
        gismo_surface = audit_q16.get("gismo_geometry", {})
        scipy_surface = audit_q16.get("scipy_independent", {})
        for source, surface in (("gismo", gismo_surface), ("scipy", scipy_surface)):
            _gate(report, f"{source}_q16_audited_load_area", abs(_number(surface.get("area_mm2"), f"audit.{source}.area_mm2") - 320.0) / 320.0, THRESHOLDS["load_area_relative"])
            _gate(report, f"{source}_q16_audited_resultant", _vector_relative(_vector(surface.get("resultant_n"), 3, f"audit.{source}.resultant_n"), EXPECTED_LOAD_N), THRESHOLDS["load_resultant_relative"])
        gismo_surface_resultant = _vector(gismo_surface.get("resultant_n"), 3, "audit.gismo.resultant_n")
        gismo_resultant = _vector(gismo.get("applied_resultant_n"), 3, "gismo.applied_resultant_n")
        _gate(report, "gismo_q16_resultant_vs_surface_audit", _vector_relative(gismo_resultant, gismo_surface_resultant), THRESHOLDS["load_resultant_relative"])
        expected_moment = _vector(gismo_surface.get("moment_n_mm"), 3, "audit.gismo.moment_n_mm")
        computed_moment = _computed_applied_moment("gismo", 16, report, runs, coords)
        _gate(report, "gismo_q16_moment_vs_surface_audit", _vector_relative(computed_moment, expected_moment), THRESHOLDS["moment_balance"])
        for engine in ("scipy", "rust_assembly", "rust_solve"):
            source = records[engine][16]
            field = "applied_moment_n_mm_xyz" if engine != "rust_solve" else "applied_moment_n_mm"
            reported = _vector(source.get(field), 3, f"{engine}.{field}")
            computed = _computed_applied_moment(engine, 16, report, runs, coords)
            _gate(report, f"{engine}_q16_reported_applied_moment", _vector_relative(reported, computed), THRESHOLDS["moment_balance"])


def compare_pilot(
    manifest: dict[str, Any], manifest_sha: str,
    records: dict[str, dict[int, dict[str, Any]]], *,
    boundary_audit: dict[str, Any] | None = None, enforce_fieldcraft: bool = True,
) -> dict[str, Any]:
    report: dict[str, Any] = {
        "schema": "fieldcraft_h0_pilot_comparison_v1", "case": EXPECTED_CASE,
        "level": EXPECTED_LEVEL, "quadrature_orders": list(EXPECTED_QUADRATURES),
        "manifest_sha256": manifest_sha, "thresholds": THRESHOLDS,
        "runs": {}, "gates": {}, "failures": [],
    }
    runs, coords = _build_runs(manifest, manifest_sha, records)
    _evaluate_all_runs(report, runs, records, coords)
    _compare_q16_matrices_and_displacements(report, manifest, runs)
    _compare_energy_gates(report, runs, records)
    _compare_reported_equilibrium(report, records)
    _compare_load_and_boundary_gates(report, manifest, records, runs, coords, boundary_audit, enforce_fieldcraft)
    report["status"] = "passed" if not report["failures"] else "failed"
    return report



if __name__ == "__main__":
    from h0_pilot_cli import main as cli_main

    try:
        raise SystemExit(cli_main(sys.argv[1:], sys.modules[__name__]))
    except (ComparisonError, OSError, KeyError, TypeError, ValueError) as error:
        print(f"h0 pilot comparison refused: {error}", file=sys.stderr)
        raise SystemExit(2) from error
