"""Pre-run reader for the independent SciPy elasticity oracle.

This checkpoint validates only the neutral manifest and its input/mapping hashes.
Assembly, solution, residual, and energy routines are intentionally unavailable
until the preregistered G+Smo and independent-oracle gates are approved.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
from fractions import Fraction
from typing import Any


SCHEMA = "fieldcraft_rational_q2_c0_manifest_v1"
INDEX_SCHEMA = "fieldcraft_rational_q2_c0_manifest_index_v1"
PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
EXPECTED_SCALAR_DOFS = {0: 171, 1: 975, 2: 6399}
EXPECTED_FACE_PAIRS = {0: 11, 1: 164, 2: 1616}
FROZEN_CASES = {
    "x64_y64": (
        "5dc34f4b0a41efe68a4bb7886695b7a2c36d7edc41686956591a486412ff6971",
        "82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09",
        "corpus",
    ),
    "x40_y80": (
        "7cd26167c2354110dd867709e80a97bb472a8220d54f8a4a51a2c16ee44be2cb",
        "ea1b7b4c23f053824dbaf50624a7d4842f6333181806bba2ca8e99f5383faa08",
        "corpus",
    ),
    "x80_y40": (
        "56b129e5557f9980045f34b7abf1d7ff84f962f11864e5fe14d4daf75e07f6ea",
        "0550567e45d3a33d8a0b1c0d0b80b70706047e78507b590662ef069ad5ea3a9a",
        "corpus",
    ),
    "x50_y74": (
        "c60db6b353933a7055386cfe7d2ebc153be54d534357e04573a265513187173f",
        "c30d5f13dd53b3aa9e239b6ce02989269e50d905962cbfa727ac79e6cc46eb39",
        "corpus",
    ),
    "x51_y74": (
        "b33b5b247294ce177dbcffe5510eba0f35a4314d205e0e1df121653a486fe7a4",
        "a8235e58da852af1e949f4a4c73bf0440fa5c219c1880495e9248e43d6f6ac15",
        "held_out",
    ),
}


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[3]


def _flat(q: tuple[int, int, int] | list[int]) -> int:
    return (q[0] * 3 + q[1]) * 3 + q[2]


def _side(value: list[str] | tuple[str, str]) -> tuple[str, int, bool]:
    root, name = value
    if len(name) != 2 or name[0] not in "uvw" or name[1] not in "01":
        raise ValueError(f"invalid whole-face source side: {value}")
    return root, "uvw".index(name[0]), name[1] == "1"


def _face_node(axis: int, upper: bool, a: int, b: int) -> int:
    free = [coordinate for coordinate in range(3) if coordinate != axis]
    q = [0, 0, 0]
    q[axis] = 2 if upper else 0
    q[free[0]], q[free[1]] = a, b
    return _flat(q)


def _cell_id(root: str, index: tuple[int, int, int], level: int) -> str:
    path = [
        [((index[axis] >> (level - depth - 1)) & 1) for axis in range(3)]
        for depth in range(level)
    ]
    return root if not path else f"{root}/" + "/".join("".join(map(str, bits)) for bits in path)


def _elevate_source_block(block: dict[str, Any]) -> list[tuple[Fraction, ...]]:
    """Independent exact Bernstein elevation using the convex degree formula."""
    degree = list(block["degrees"])
    controls = [tuple(Fraction(value) for value in point) for point in block["controls"]]
    for axis in range(3):
        if degree[axis] == 2:
            continue
        if degree[axis] != 1:
            raise ValueError(f"unsupported source degree for {block['id']}: {degree}")
        old_degree = degree.copy()
        degree[axis] = 2
        elevated = []
        for q in itertools.product(*(range(d + 1) for d in degree)):
            m = q[axis]
            lower = list(q)
            upper = list(q)
            lower[axis] = max(m - 1, 0)
            upper[axis] = min(m, 1)
            a = controls[(lower[0] * (old_degree[1] + 1) + lower[1]) * (old_degree[2] + 1) + lower[2]]
            b = controls[(upper[0] * (old_degree[1] + 1) + upper[1]) * (old_degree[2] + 1) + upper[2]]
            elevated.append(tuple(Fraction(m, 2) * x + Fraction(2 - m, 2) * y for x, y in zip(a, b)))
        controls = elevated
    if degree != [2, 2, 2] or len(controls) != 27:
        raise ValueError(f"source block did not elevate to Q2: {block['id']}")
    return controls


def _split_q2_axis(net: list[tuple[Fraction, ...]], axis: int) -> tuple[list[tuple[Fraction, ...]], list[tuple[Fraction, ...]]]:
    lower = [None] * 27
    upper = [None] * 27
    for i, j, k in itertools.product(range(3), repeat=3):
        q = [i, j, k]
        if q[axis] != 0:
            continue
        middle, end = q.copy(), q.copy()
        middle[axis], end[axis] = 1, 2
        a = net[_flat(q)]
        b = net[_flat(middle)]
        c = net[_flat(end)]
        low_values = (a, tuple((x + y) / 2 for x, y in zip(a, b)),
                      tuple((x + 2 * y + z) / 4 for x, y, z in zip(a, b, c)))
        high_values = (low_values[2], tuple((x + y) / 2 for x, y in zip(b, c)), c)
        for coordinate in range(3):
            q[axis] = coordinate
            lower[_flat(q)] = low_values[coordinate]
            upper[_flat(q)] = high_values[coordinate]
    return lower, upper  # type: ignore[return-value]


def _independent_child_controls(
    elevated: list[tuple[Fraction, ...]], index: tuple[int, int, int], level: int
) -> list[tuple[Fraction, ...]]:
    net = elevated
    path = [
        [((index[axis] >> (level - depth - 1)) & 1) for axis in range(3)]
        for depth in range(level)
    ]
    for octant in path:
        for axis, bit in enumerate(octant):
            left, right = _split_q2_axis(net, axis)
            net = left if bit == 0 else right
    return net


class _UnionFind:
    def __init__(self, size: int):
        self.parent = list(range(size))

    def find(self, item: int) -> int:
        while self.parent[item] != item:
            self.parent[item] = self.parent[self.parent[item]]
            item = self.parent[item]
        return item

    def join(self, first: int, second: int) -> None:
        a, b = self.find(first), self.find(second)
        if a != b:
            self.parent[max(a, b)] = min(a, b)


def _read_json(path: Path) -> tuple[dict[str, Any], bytes]:
    data = path.read_bytes()
    value = json.loads(data)
    if not isinstance(value, dict):
        raise ValueError(f"expected JSON object: {path}")
    return value, data


def _derived_source_faces(model: dict[str, Any], cells: list[dict[str, Any]], level: int) -> list[dict[str, Any]]:
    """Rebuild C0 child-face pairs from source incidences, not manifest faces."""
    width = 1 << level
    by_address = {(cell["root"], tuple(cell["index"])): cell for cell in cells}
    identity = {"flip_first": False, "flip_second": False, "swap": False}
    faces: list[dict[str, Any]] = []

    def append_pair(
        first: dict[str, Any], first_side: tuple[int, bool],
        second: dict[str, Any], second_side: tuple[int, bool],
        orientation: dict[str, bool], kind: str,
    ) -> None:
        first_axis, first_upper = first_side
        second_axis, second_upper = second_side
        pairs = []
        for a in range(3):
            for b in range(3):
                s = 2 - a if orientation["flip_first"] else a
                t = 2 - b if orientation["flip_second"] else b
                r, c = (t, s) if orientation["swap"] else (s, t)
                pairs.append([
                    _face_node(first_axis, first_upper, a, b),
                    _face_node(second_axis, second_upper, r, c),
                ])
        faces.append({
            "kind": kind,
            "first": {"patch": first["id"], "side": "uvw"[first_axis] + str(int(first_upper))},
            "second": {"patch": second["id"], "side": "uvw"[second_axis] + str(int(second_upper))},
            "orientation": orientation,
            "local_node_pairs": pairs,
        })

    for root in sorted({cell["root"] for cell in cells}):
        for index in itertools.product(range(width), repeat=3):
            for axis in range(3):
                if index[axis] + 1 == width:
                    continue
                neighbor = list(index)
                neighbor[axis] += 1
                append_pair(
                    by_address[(root, tuple(index))], (axis, True),
                    by_address[(root, tuple(neighbor))], (axis, False),
                    identity, "dyadic_interface",
                )

    for interface_index, interface in enumerate(model["topology"]["interfaces"]):
        first_root, first_axis, first_upper = _side(interface["first"])
        second_root, second_axis, second_upper = _side(interface["second"])
        orientation = interface["orientation"]
        first_free = [coordinate for coordinate in range(3) if coordinate != first_axis]
        second_free = [coordinate for coordinate in range(3) if coordinate != second_axis]
        for i, j in itertools.product(range(width), repeat=2):
            s = width - 1 - i if orientation["flip_first"] else i
            t = width - 1 - j if orientation["flip_second"] else j
            r, c = (t, s) if orientation["swap"] else (s, t)
            first_index = [0, 0, 0]
            second_index = [0, 0, 0]
            first_index[first_axis] = width - 1 if first_upper else 0
            second_index[second_axis] = width - 1 if second_upper else 0
            first_index[first_free[0]], first_index[first_free[1]] = i, j
            second_index[second_free[0]], second_index[second_free[1]] = r, c
            append_pair(
                by_address[(first_root, tuple(first_index))], (first_axis, first_upper),
                by_address[(second_root, tuple(second_index))], (second_axis, second_upper),
                orientation, f"source_interface_{interface_index}",
            )
    return faces


def _canonical_source_map(cells: list[dict[str, Any]], faces: list[dict[str, Any]]) -> tuple[int, list[list[int]]]:
    local_index = {cell["id"]: index for index, cell in enumerate(cells)}
    union = _UnionFind(len(cells) * 27)
    for face in faces:
        first = local_index[face["first"]["patch"]] * 27
        second = local_index[face["second"]["patch"]] * 27
        for local_a, local_b in face["local_node_pairs"]:
            union.join(first + local_a, second + local_b)

    representatives: dict[int, tuple[str, int]] = {}
    for cell_index, cell in enumerate(cells):
        for local in range(27):
            root = union.find(cell_index * 27 + local)
            key = (cell["id"], local)
            representatives[root] = min(representatives.get(root, key), key)
    ordered = sorted(representatives, key=lambda root: representatives[root])
    canonical = {root: scalar_id for scalar_id, root in enumerate(ordered)}
    mapping = [
        [canonical[union.find(cell_index * 27 + local)] for local in range(27)]
        for cell_index in range(len(cells))
    ]
    return len(ordered), mapping


def _verify_face_geometry(cells: list[dict[str, Any]], faces: list[dict[str, Any]]) -> None:
    by_id = {cell["id"]: cell for cell in cells}
    for face in faces:
        first = by_id[face["first"]["patch"]]["controls_homogeneous"]
        second = by_id[face["second"]["patch"]]["controls_homogeneous"]
        ratios = set()
        for local_a, local_b in face["local_node_pairs"]:
            a, b = first[local_a], second[local_b]
            if a[3] <= 0 or b[3] <= 0:
                raise ValueError("nonpositive rational weight on a derived C0 face")
            if any(a[axis] * b[3] != b[axis] * a[3] for axis in range(3)):
                raise ValueError("source incidence does not give a projectively equal Q2 face trace")
            divisor = math.gcd(a[3], b[3])
            ratios.add((a[3] // divisor, b[3] // divisor))
        if len(ratios) != 1:
            raise ValueError("derived C0 face has a nonconstant rational weight ratio")
        if list(next(iter(ratios))) != face["weight_ratio_first_over_second"]:
            raise ValueError("manifest face weight ratio disagrees with source-derived trace")


def _source_boundary_sets(
    model: dict[str, Any], cells: list[dict[str, Any]], level: int
) -> tuple[list[dict[str, Any]], list[dict[str, str]], list[dict[str, str]]]:
    width = 1 << level
    by_address = {(cell["root"], tuple(cell["index"])): cell for cell in cells}
    boundary: list[dict[str, Any]] = []
    support: list[dict[str, str]] = []
    load: list[dict[str, str]] = []
    designs = sorted(model["design_faces"], key=lambda face: (face["block"], face["side"], face["feature"]))
    for design in designs:
        root, axis, upper = _side((design["block"], design["side"]))
        free = [coordinate for coordinate in range(3) if coordinate != axis]
        for i, j in itertools.product(range(width), repeat=2):
            index = [0, 0, 0]
            index[axis] = width - 1 if upper else 0
            index[free[0]], index[free[1]] = i, j
            cell = by_address[(root, tuple(index))]
            nodes = [_face_node(axis, upper, a, b) for a in range(3) for b in range(3)]
            controls = [cell["controls_homogeneous"][node] for node in nodes]
            tags = [
                {"axis": coordinate_axis, "coordinate_mm": coordinate}
                for coordinate_axis in range(3)
                for coordinate in (0, 50)
                if all(point[coordinate_axis] == coordinate * point[3] for point in controls)
            ]
            record = {
                "patch": cell["id"], "side": "uvw"[axis] + str(int(upper)),
                "root": root, "feature": design["feature"], "plane_tags": tags,
            }
            boundary.append(record)
            selected = {"patch": record["patch"], "side": record["side"]}
            if design["feature"] == "outer/profile" and {"axis": 1, "coordinate_mm": 0} in tags:
                support.append(selected)
            if design["feature"] == "outer/profile" and {"axis": 1, "coordinate_mm": 50} in tags:
                load.append(selected)
    return boundary, support, load


def _validate_source_topology(manifest: dict[str, Any], root: Path) -> None:
    case = manifest["case"]
    level = manifest["space"]["level"]
    if case not in FROZEN_CASES:
        raise ValueError(f"case is not in the frozen protocol: {case}")
    expected_recipe_sha, expected_model_sha, expected_set = FROZEN_CASES[case]
    source = manifest["source"]
    expected_directory = f"docs/site/data/fieldcraft_{case}"
    if source["recipe_path"] != f"{expected_directory}/fieldcraft_{case}.recipe.json":
        raise ValueError(f"unexpected frozen recipe path for {case}")
    if source["model_path"] != f"{expected_directory}/fieldcraft_{case}.model.json":
        raise ValueError(f"unexpected frozen model path for {case}")
    if source["recipe_sha256"] != expected_recipe_sha or source["model_sha256"] != expected_model_sha:
        raise ValueError(f"source hashes disagree with the frozen protocol for {case}")
    if manifest["case_set"] != expected_set:
        raise ValueError(f"case corpus/held-out assignment changed for {case}")
    recipe_path = root / source["recipe_path"]
    model_path = root / source["model_path"]
    if sha256_bytes(recipe_path.read_bytes()) != source["recipe_sha256"]:
        raise ValueError(f"frozen recipe hash mismatch for {case}")
    if sha256_bytes(model_path.read_bytes()) != source["model_sha256"]:
        raise ValueError(f"frozen model hash mismatch for {case}")
    model, _ = _read_json(model_path)
    if len(model.get("blocks", [])) != 10 or len(model["topology"]["interfaces"]) != 11:
        raise ValueError(f"unexpected frozen topology for {case}")
    if source["source_blocks"] != len(model["blocks"]) or source["source_interfaces"] != len(model["topology"]["interfaces"]):
        raise ValueError(f"manifest source counts disagree with frozen model for {case}")
    space = manifest["space"]
    if (
        space["basis"] != "rational_tensor_product_bernstein_q2"
        or space["degree"] != [2, 2, 2]
        or space["continuity"] != "C0"
        or space["internal_knot_multiplicity"] != 2
        or space["local_control_order"] != "u-major_v-middle_w-fastest"
        or space["vector_component_order"] != ["x", "y", "z"]
        or space["vector_ndof"] != 3 * space["scalar_ndof"]
    ):
        raise ValueError("manifest basis, multiplicity, control order, or vector mapping changed")

    cells = manifest["cells"]
    width = 1 << level
    expected_cells = sorted(
        _cell_id(block["id"], tuple(index), level)
        for block in model["blocks"]
        for index in itertools.product(range(width), repeat=3)
    )
    if [cell["id"] for cell in cells] != expected_cells:
        raise ValueError("manifest cells do not match source block and child addresses")
    for cell in cells:
        index = tuple(cell["index"])
        if (
            cell["level"] != level
            or cell["id"] != _cell_id(cell["root"], index, level)
            or cell["degrees"] != [2, 2, 2]
            or len(cell["controls_homogeneous"]) != 27
        ):
            raise ValueError(f"inconsistent child address for {cell['id']}")

    elevated = {block["id"]: _elevate_source_block(block) for block in model["blocks"]}
    for cell in cells:
        expected = _independent_child_controls(elevated[cell["root"]], tuple(cell["index"]), level)
        actual = cell["controls_homogeneous"]
        common_scale = None
        for expected_point, actual_point in zip(expected, actual):
            if expected_point[3] <= 0 or actual_point[3] <= 0:
                raise ValueError(f"nonpositive rational weight in independent child check: {cell['id']}")
            scale = expected_point[3] / actual_point[3]
            if common_scale is None:
                common_scale = scale
            if scale != common_scale or any(
                expected_component != scale * actual_component
                for expected_component, actual_component in zip(expected_point, actual_point)
            ):
                raise ValueError(f"manifest controls do not match exact source restriction: {cell['id']}")

    derived_faces = _derived_source_faces(model, cells, level)
    topology_keys = ("kind", "first", "second", "orientation", "local_node_pairs")
    expected_topology = sorted(canonical_json({key: face[key] for key in topology_keys}) for face in derived_faces)
    actual_topology = sorted(canonical_json({key: face[key] for key in topology_keys}) for face in manifest["c0_faces"])
    if expected_topology != actual_topology:
        raise ValueError("manifest C0 faces disagree with source incidence/orientation")
    if len(derived_faces) != EXPECTED_FACE_PAIRS[level]:
        raise ValueError("source-derived C0 face-pair count mismatch")
    _verify_face_geometry(cells, manifest["c0_faces"])

    scalar_ndof, local_to_global = _canonical_source_map(cells, derived_faces)
    if scalar_ndof != EXPECTED_SCALAR_DOFS[level] or scalar_ndof != manifest["space"]["scalar_ndof"]:
        raise ValueError("source-derived canonical scalar count mismatch")
    for name in ("rust", "gismo_expected"):
        mapping = manifest["implementation_maps"][name]
        if mapping["local_to_global_scalar"] != local_to_global:
            raise ValueError(f"{name} local-to-canonical map disagrees with source topology")
        if mapping["scalar_ndof"] != scalar_ndof:
            raise ValueError(f"{name} scalar count disagrees with source topology")
        if mapping["vector_rule"] != "canonical_vector_id=3*canonical_scalar_id+component_xyz":
            raise ValueError(f"unexpected vector mapping rule for {name}")

    boundary, support, load = _source_boundary_sets(model, cells, level)
    if boundary != manifest["boundary_faces"]:
        raise ValueError("manifest boundary faces disagree with source design faces")
    expected_sets = manifest["frozen_boundary_sets"]
    if support != expected_sets["support_faces"] or load != expected_sets["load_faces"]:
        raise ValueError("manifest support/load faces disagree with source design faces")


def load_index(path: Path) -> dict[str, Any]:
    index, _ = _read_json(path)
    if index.get("schema") != INDEX_SCHEMA:
        raise ValueError("unexpected manifest index schema")
    if index.get("frozen_protocol_commit") != PROTOCOL_COMMIT:
        raise ValueError("manifest index does not match the frozen protocol commit")
    if index.get("frozen_input_revision") != INPUT_REVISION:
        raise ValueError("manifest index does not match the frozen input revision")
    return index


def load_manifest(path: Path, index_path: Path | None = None) -> dict[str, Any]:
    manifest, file_bytes = _read_json(path)
    if manifest.get("schema") != SCHEMA:
        raise ValueError("unexpected neutral manifest schema")
    if manifest.get("frozen_protocol_commit") != PROTOCOL_COMMIT:
        raise ValueError("manifest does not match the frozen protocol commit")
    if manifest.get("frozen_input_revision") != INPUT_REVISION:
        raise ValueError("manifest does not match the frozen input revision")
    if index_path is not None:
        index = load_index(index_path)
        record = next((entry for entry in index["entries"] if entry["path"] == path.name), None)
        if record is None or record["manifest_sha256"] != sha256_bytes(file_bytes):
            raise ValueError("manifest hash does not match the frozen index")
    _validate_structure(manifest)
    _validate_source_topology(manifest, _repo_root())
    return manifest


def _validate_structure(manifest: dict[str, Any]) -> None:
    space = manifest["space"]
    cells = manifest["cells"]
    if len(cells) != space["cell_count"]:
        raise ValueError("manifest cell count mismatch")
    if len({cell["id"] for cell in cells}) != len(cells):
        raise ValueError("duplicate cell id")
    scalar_ndof = space["scalar_ndof"]
    for cell in cells:
        if len(cell["controls_homogeneous"]) != 27 or len(cell["scalar_dofs"]) != 27:
            raise ValueError(f"invalid local Q2 data for {cell['id']}")
        if any(point[3] <= 0 for point in cell["controls_homogeneous"]):
            raise ValueError(f"nonpositive rational weight for {cell['id']}")
        if any(not 0 <= dof < scalar_ndof for dof in cell["scalar_dofs"]):
            raise ValueError(f"out-of-range canonical scalar id for {cell['id']}")

    expected_by_patch = {cell["id"]: cell["scalar_dofs"] for cell in cells}
    for backend, mapping in manifest["implementation_maps"].items():
        if mapping["scalar_ndof"] != scalar_ndof:
            raise ValueError(f"{backend} scalar count mismatch")
        if mapping["patch_order"] != [cell["id"] for cell in cells]:
            raise ValueError(f"{backend} patch order mismatch")
        if mapping["local_to_global_scalar"] != [expected_by_patch[cell["id"]] for cell in cells]:
            raise ValueError(f"{backend} local-to-canonical map mismatch")
        expected_sha = manifest["mapping_hashes"]["rust" if backend == "rust" else "gismo_expected"]
        if sha256_bytes(canonical_json(mapping)) != expected_sha:
            raise ValueError(f"{backend} mapping SHA mismatch")

    for face in manifest["c0_faces"]:
        first = expected_by_patch[face["first"]["patch"]]
        second = expected_by_patch[face["second"]["patch"]]
        for left_local, right_local in face["local_node_pairs"]:
            if first[left_local] != second[right_local]:
                raise ValueError("C0 face pair does not share a canonical scalar id")
    if not manifest["frozen_boundary_sets"]["support_faces"]:
        raise ValueError("frozen support set is empty")
    if not manifest["frozen_boundary_sets"]["load_faces"]:
        raise ValueError("frozen load set is empty")


def assemble_reference(*_args: Any, **_kwargs: Any) -> None:
    raise RuntimeError("reference assembly is locked until all preregistered pre-run gates are approved")


def solve_reference(*_args: Any, **_kwargs: Any) -> None:
    raise RuntimeError("reference resolution is locked until the frozen protocol authorizes it")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--index", type=Path)
    args = parser.parse_args(argv)
    value = load_manifest(args.manifest, args.index)
    print(
        json.dumps(
            {
                "status": "manifest_valid",
                "case": value["case"],
                "level": value["space"]["level"],
                "cells": value["space"]["cell_count"],
                "scalar_ndof": value["space"]["scalar_ndof"],
                "manifest_sha256": sha256_bytes(args.manifest.read_bytes()),
                "assembly_performed": False,
                "resolution_performed": False,
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
