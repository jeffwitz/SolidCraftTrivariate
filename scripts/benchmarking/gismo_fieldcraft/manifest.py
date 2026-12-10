#!/usr/bin/env python3
"""Build the frozen, solver-neutral FieldCraft Q2 C0 benchmark manifests.

This is benchmark support only. It reads the pinned model JSON, exactly elevates
and subdivides homogeneous control nets, glues C0 face coefficients from the
stored incidence/orientation data, and writes inputs for Rust and G+Smo adapters.
It does not assemble a mechanical operator or run a solver.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
from typing import Any, Iterable


FROZEN_PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
FROZEN_INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
CASES = {
    "x64_y64": {
        "recipe": "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json",
        "model": "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json",
        "recipe_sha256": "5dc34f4b0a41efe68a4bb7886695b7a2c36d7edc41686956591a486412ff6971",
        "model_sha256": "82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09",
        "set": "corpus",
    },
    "x40_y80": {
        "recipe": "docs/site/data/fieldcraft_x40_y80/fieldcraft_x40_y80.recipe.json",
        "model": "docs/site/data/fieldcraft_x40_y80/fieldcraft_x40_y80.model.json",
        "recipe_sha256": "7cd26167c2354110dd867709e80a97bb472a8220d54f8a4a51a2c16ee44be2cb",
        "model_sha256": "ea1b7b4c23f053824dbaf50624a7d4842f6333181806bba2ca8e99f5383faa08",
        "set": "corpus",
    },
    "x80_y40": {
        "recipe": "docs/site/data/fieldcraft_x80_y40/fieldcraft_x80_y40.recipe.json",
        "model": "docs/site/data/fieldcraft_x80_y40/fieldcraft_x80_y40.model.json",
        "recipe_sha256": "56b129e5557f9980045f34b7abf1d7ff84f962f11864e5fe14d4daf75e07f6ea",
        "model_sha256": "0550567e45d3a33d8a0b1c0d0b80b70706047e78507b590662ef069ad5ea3a9a",
        "set": "corpus",
    },
    "x50_y74": {
        "recipe": "docs/site/data/fieldcraft_x50_y74/fieldcraft_x50_y74.recipe.json",
        "model": "docs/site/data/fieldcraft_x50_y74/fieldcraft_x50_y74.model.json",
        "recipe_sha256": "c60db6b353933a7055386cfe7d2ebc153be54d534357e04573a265513187173f",
        "model_sha256": "c30d5f13dd53b3aa9e239b6ce02989269e50d905962cbfa727ac79e6cc46eb39",
        "set": "corpus",
    },
    "x51_y74": {
        "recipe": "docs/site/data/fieldcraft_x51_y74/fieldcraft_x51_y74.recipe.json",
        "model": "docs/site/data/fieldcraft_x51_y74/fieldcraft_x51_y74.model.json",
        "recipe_sha256": "b33b5b247294ce177dbcffe5510eba0f35a4314d205e0e1df121653a486fe7a4",
        "model_sha256": "a8235e58da852af1e949f4a4c73bf0440fa5c219c1880495e9248e43d6f6ac15",
        "set": "held_out",
    },
}
EXPECTED_SCALAR_DOFS = {0: 171, 1: 975, 2: 6399}
LOCAL_DOF_COUNT = 27
Q2_DEGREE = (2, 2, 2)


def repo_root() -> Path:
    return Path(__file__).resolve().parents[3]


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def flat_index(q: tuple[int, int, int] | list[int], degrees: tuple[int, int, int]) -> int:
    return (q[0] * (degrees[1] + 1) + q[1]) * (degrees[2] + 1) + q[2]


def elevate_to_q2(block: dict[str, Any]) -> list[list[int]]:
    """Match the exact integer degree elevation in src/analysis_space.rs."""
    degrees = [int(x) for x in block["degrees"]]
    controls = [list(map(int, point)) for point in block["controls"]]
    if len(controls) != math.prod(d + 1 for d in degrees):
        raise ValueError(f"bad source control count for {block['id']}")
    if any(d not in (1, 2) for d in degrees):
        raise ValueError(f"unsupported source degree for {block['id']}: {degrees}")

    for axis in range(3):
        if degrees[axis] == 2:
            continue
        old_degrees = tuple(degrees)
        degrees[axis] = 2
        new_degrees = tuple(degrees)
        elevated: list[list[int]] = []
        for i in range(new_degrees[0] + 1):
            for j in range(new_degrees[1] + 1):
                for k in range(new_degrees[2] + 1):
                    q = [i, j, k]
                    m = q[axis]
                    left = q.copy()
                    right = q.copy()
                    left[axis] = max(m - 1, 0)
                    right[axis] = min(m, new_degrees[axis] - 1)
                    a = controls[flat_index(left, old_degrees)]
                    b = controls[flat_index(right, old_degrees)]
                    elevated.append(
                        [m * a[c] + (new_degrees[axis] - m) * b[c] for c in range(4)]
                    )
        controls = elevated

    if tuple(degrees) != Q2_DEGREE or len(controls) != LOCAL_DOF_COUNT:
        raise ValueError(f"degree elevation did not produce Q2 for {block['id']}")
    if any(point[3] <= 0 for point in controls):
        raise ValueError(f"nonpositive rational weight in {block['id']}")
    return controls


def split_axis(controls: list[list[int]], axis: int) -> tuple[list[list[int]], list[list[int]]]:
    """Exact scaled midpoint split matching src/h_refine.rs split_axis."""
    if len(controls) != LOCAL_DOF_COUNT or axis not in range(3):
        raise ValueError("invalid Q2 net or split axis")
    lower = [[0] * 4 for _ in range(LOCAL_DOF_COUNT)]
    upper = [[0] * 4 for _ in range(LOCAL_DOF_COUNT)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                point = [i, j, k]
                if point[axis] != 0:
                    continue
                middle = point.copy()
                end = point.copy()
                middle[axis] = 1
                end[axis] = 2
                a = controls[flat_index(point, Q2_DEGREE)]
                b = controls[flat_index(middle, Q2_DEGREE)]
                c = controls[flat_index(end, Q2_DEGREE)]
                low_values = [[4 * x for x in a], [2 * (a[x] + b[x]) for x in range(4)],
                              [a[x] + 2 * b[x] + c[x] for x in range(4)]]
                high_values = [[a[x] + 2 * b[x] + c[x] for x in range(4)],
                               [2 * (b[x] + c[x]) for x in range(4)], [4 * x for x in c]]
                for coordinate in range(3):
                    point[axis] = coordinate
                    lower[flat_index(point, Q2_DEGREE)] = low_values[coordinate]
                    upper[flat_index(point, Q2_DEGREE)] = high_values[coordinate]
    return lower, upper


def child_path(index: tuple[int, int, int], level: int) -> list[list[int]]:
    return [
        [((index[axis] >> (level - depth - 1)) & 1) for axis in range(3)]
        for depth in range(level)
    ]


def restrict_child(controls: list[list[int]], path: list[list[int]]) -> list[list[int]]:
    """Match exact dyadic Q2 restriction and per-octant homogeneous gcd removal."""
    net = [point.copy() for point in controls]
    for octant in path:
        for axis, bit in enumerate(octant):
            lower, upper = split_axis(net, axis)
            net = lower if bit == 0 else upper
        divisor = 0
        for point in net:
            for component in point:
                divisor = math.gcd(divisor, abs(component))
        if divisor <= 0:
            raise ValueError("invalid homogeneous scale after dyadic restriction")
        net = [[component // divisor for component in point] for point in net]
        if any(point[3] <= 0 for point in net):
            raise ValueError("nonpositive weight after dyadic restriction")
    return net


class DisjointSet:
    def __init__(self, size: int):
        self.parent = list(range(size))
        self.rank = [0] * size

    def find(self, value: int) -> int:
        if self.parent[value] != value:
            self.parent[value] = self.find(self.parent[value])
        return self.parent[value]

    def join(self, left: int, right: int) -> None:
        a = self.find(left)
        b = self.find(right)
        if a == b:
            return
        if self.rank[a] < self.rank[b]:
            a, b = b, a
        self.parent[b] = a
        if self.rank[a] == self.rank[b]:
            self.rank[a] += 1


def side_info(pair: list[str] | tuple[str, str]) -> tuple[str, int, bool]:
    block, name = pair
    if len(name) != 2 or name[0] not in "uvw" or name[1] not in "01":
        raise ValueError(f"invalid whole-face side: {pair}")
    return block, "uvw".index(name[0]), name[1] == "1"


def face_axes(axis: int) -> tuple[int, int]:
    return tuple(i for i in range(3) if i != axis)  # type: ignore[return-value]


def face_local(axis: int, upper: bool, a: int, b: int) -> int:
    q = [0, 0, 0]
    free = face_axes(axis)
    q[axis] = 2 if upper else 0
    q[free[0]] = a
    q[free[1]] = b
    return flat_index(q, Q2_DEGREE)


def cell_id(root: str, index: tuple[int, int, int], level: int) -> str:
    path = child_path(index, level)
    return root if not path else f"{root}/" + "/".join("".join(map(str, bits)) for bits in path)


def local_control_equal(left: list[int], right: list[int]) -> bool:
    if left[3] <= 0 or right[3] <= 0:
        return False
    return all(left[axis] * right[3] == right[axis] * left[3] for axis in range(3))


def check_face_trace(
    first: dict[str, Any],
    first_side: tuple[int, bool],
    second: dict[str, Any],
    second_side: tuple[int, bool],
    orientation: dict[str, bool],
) -> list[list[int]]:
    first_axis, first_upper = first_side
    second_axis, second_upper = second_side
    pairs: list[list[int]] = []
    ratios: set[tuple[int, int]] = set()
    for a in range(3):
        for b in range(3):
            s = 2 - a if orientation["flip_first"] else a
            t = 2 - b if orientation["flip_second"] else b
            r, c = (t, s) if orientation["swap"] else (s, t)
            left = first["controls"][face_local(first_axis, first_upper, a, b)]
            right = second["controls"][face_local(second_axis, second_upper, r, c)]
            if not local_control_equal(left, right):
                raise ValueError(f"projective trace mismatch: {first['id']} -> {second['id']}")
            divisor = math.gcd(left[3], right[3])
            ratios.add((left[3] // divisor, right[3] // divisor))
            pairs.append([face_local(first_axis, first_upper, a, b),
                          face_local(second_axis, second_upper, r, c)])
    if len(ratios) != 1:
        raise ValueError(f"nonconstant face weight ratio: {first['id']} -> {second['id']}")
    return pairs


def _validate_input(root: Path, case: str) -> tuple[dict[str, Any], dict[str, Any], str, str]:
    if case not in CASES:
        raise ValueError(f"unknown frozen case: {case}")
    entry = CASES[case]
    recipe_path = root / entry["recipe"]
    model_path = root / entry["model"]
    recipe_sha = sha256_bytes(recipe_path.read_bytes())
    model_sha = sha256_bytes(model_path.read_bytes())
    if recipe_sha != entry["recipe_sha256"] or model_sha != entry["model_sha256"]:
        raise ValueError(f"frozen source hash mismatch for {case}")
    model = json.loads(model_path.read_text())
    recipe = json.loads(recipe_path.read_text())
    if len(model.get("blocks", [])) != 10 or len(model["topology"]["interfaces"]) != 11:
        raise ValueError(f"unexpected frozen partition for {case}")
    for block in model["blocks"]:
        if block["degrees"] != [2, 1, 1] or len(block["controls"]) != 12:
            raise ValueError(f"unexpected source block degree/count for {case}/{block['id']}")
    return model, recipe, recipe_sha, model_sha


def _build_cells(model: dict[str, Any], level: int) -> tuple[list[dict[str, Any]], dict[tuple[str, tuple[int, int, int]], dict[str, Any]]]:
    width = 1 << level
    cells: list[dict[str, Any]] = []
    by_address: dict[tuple[str, tuple[int, int, int]], dict[str, Any]] = {}
    roots = sorted(model["blocks"], key=lambda block: block["id"])
    for block in roots:
        root = block["id"]
        q2 = elevate_to_q2(block)
        for index in itertools.product(range(width), repeat=3):
            idx = tuple(index)
            path = child_path(idx, level)
            cell = {
                "id": cell_id(root, idx, level),
                "root": root,
                "index": list(idx),
                "level": level,
                "child_path": path,
                "degrees": list(Q2_DEGREE),
                "controls_homogeneous": restrict_child(q2, path),
            }
            by_address[(root, idx)] = cell
            cells.append(cell)
    cells.sort(key=lambda cell: cell["id"])
    return cells, by_address


def _pair_face(
    first_cell: dict[str, Any],
    first_side: tuple[int, bool],
    second_cell: dict[str, Any],
    second_side: tuple[int, bool],
    orientation: dict[str, bool],
    kind: str,
) -> dict[str, Any]:
    first_axis, first_upper = first_side
    second_axis, second_upper = second_side
    pairs: list[list[int]] = []
    ratios: set[tuple[int, int]] = set()
    for a in range(3):
        for b in range(3):
            s = 2 - a if orientation["flip_first"] else a
            t = 2 - b if orientation["flip_second"] else b
            r, c = (t, s) if orientation["swap"] else (s, t)
            left_local = face_local(first_axis, first_upper, a, b)
            right_local = face_local(second_axis, second_upper, r, c)
            left = first_cell["controls_homogeneous"][left_local]
            right = second_cell["controls_homogeneous"][right_local]
            if not local_control_equal(left, right):
                raise ValueError(f"child trace mismatch: {first_cell['id']} -> {second_cell['id']}")
            divisor = math.gcd(left[3], right[3])
            ratios.add((left[3] // divisor, right[3] // divisor))
            pairs.append([left_local, right_local])
    if len(ratios) != 1:
        raise ValueError(f"child face weights are not proportional: {first_cell['id']} -> {second_cell['id']}")
    return {
        "kind": kind,
        "first": {"patch": first_cell["id"], "side": "uvw"[first_axis] + str(int(first_upper))},
        "second": {"patch": second_cell["id"], "side": "uvw"[second_axis] + str(int(second_upper))},
        "orientation": orientation,
        "weight_ratio_first_over_second": list(next(iter(ratios))),
        "local_node_pairs": pairs,
    }


def _all_face_pairs(
    model: dict[str, Any],
    cells: list[dict[str, Any]],
    by_address: dict[tuple[str, tuple[int, int, int]], dict[str, Any]],
    level: int,
) -> list[dict[str, Any]]:
    width = 1 << level
    identity = {"flip_first": False, "flip_second": False, "swap": False}
    faces: list[dict[str, Any]] = []

    # C0 faces between dyadic children of the same source patch.
    for root in sorted({cell["root"] for cell in cells}):
        for index in itertools.product(range(width), repeat=3):
            for axis in range(3):
                if index[axis] + 1 >= width:
                    continue
                other = list(index)
                other[axis] += 1
                first = by_address[(root, tuple(index))]
                second = by_address[(root, tuple(other))]
                faces.append(
                    _pair_face(first, (axis, True), second, (axis, False), identity, "dyadic_interface")
                )

    # C0 faces inherited from each exact whole-face source incidence.
    for interface_index, interface in enumerate(model["topology"]["interfaces"]):
        first_root, first_side_name = interface["first"]
        second_root, second_side_name = interface["second"]
        first_root, first_axis, first_upper = side_info((first_root, first_side_name))
        second_root, second_axis, second_upper = side_info((second_root, second_side_name))
        orientation = interface["orientation"]
        first_free = face_axes(first_axis)
        second_free = face_axes(second_axis)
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
            first = by_address[(first_root, tuple(first_index))]
            second = by_address[(second_root, tuple(second_index))]
            faces.append(
                _pair_face(
                    first,
                    (first_axis, first_upper),
                    second,
                    (second_axis, second_upper),
                    orientation,
                    f"source_interface_{interface_index}",
                )
            )
    return faces


def _canonical_dofs(cells: list[dict[str, Any]], faces: list[dict[str, Any]]) -> tuple[int, list[dict[str, Any]]]:
    local_index = {cell["id"]: i for i, cell in enumerate(cells)}
    uf = DisjointSet(len(cells) * LOCAL_DOF_COUNT)
    for face in faces:
        a = local_index[face["first"]["patch"]] * LOCAL_DOF_COUNT
        b = local_index[face["second"]["patch"]] * LOCAL_DOF_COUNT
        for left, right in face["local_node_pairs"]:
            uf.join(a + left, b + right)

    representatives: dict[int, tuple[str, int]] = {}
    for block_i, cell in enumerate(cells):
        for local in range(LOCAL_DOF_COUNT):
            root = uf.find(block_i * LOCAL_DOF_COUNT + local)
            key = (cell["id"], local)
            if root not in representatives or key < representatives[root]:
                representatives[root] = key
    ordered = sorted(representatives.items(), key=lambda item: item[1])
    ids = {root: scalar_id for scalar_id, (root, _) in enumerate(ordered)}
    for block_i, cell in enumerate(cells):
        cell["scalar_dofs"] = [ids[uf.find(block_i * LOCAL_DOF_COUNT + local)] for local in range(LOCAL_DOF_COUNT)]
    mappings = [{"patch": cell["id"], "local_to_global_scalar": cell["scalar_dofs"]} for cell in cells]
    return len(ids), mappings


def _boundary_faces(model: dict[str, Any], by_address: dict[tuple[str, tuple[int, int, int]], dict[str, Any]], level: int) -> list[dict[str, Any]]:
    width = 1 << level
    result: list[dict[str, Any]] = []
    for design in sorted(model["design_faces"], key=lambda face: (face["block"], face["side"], face["feature"])):
        root, axis, upper = side_info((design["block"], design["side"]))
        free = face_axes(axis)
        for i, j in itertools.product(range(width), repeat=2):
            index = [0, 0, 0]
            index[axis] = width - 1 if upper else 0
            index[free[0]], index[free[1]] = i, j
            cell = by_address[(root, tuple(index))]
            node_ids = [face_local(axis, upper, a, b) for a in range(3) for b in range(3)]
            controls = [cell["controls_homogeneous"][node] for node in node_ids]
            plane_tags = [
                {"axis": coordinate_axis, "coordinate_mm": coord}
                for coordinate_axis in range(3)
                for coord in (0, 50)
                if all(point[coordinate_axis] == coord * point[3] for point in controls)
            ]
            result.append(
                {
                    "patch": cell["id"],
                    "side": "uvw"[axis] + str(int(upper)),
                    "root": root,
                    "feature": design["feature"],
                    "plane_tags": plane_tags,
                }
            )
    return result


def _mapping_hash(implementation: str, mapping: list[dict[str, Any]], scalar_ndof: int) -> tuple[dict[str, Any], str]:
    payload = {
        "implementation": implementation,
        "scalar_ndof": scalar_ndof,
        "patch_order": [entry["patch"] for entry in mapping],
        "local_to_global_scalar": [entry["local_to_global_scalar"] for entry in mapping],
        "vector_rule": "canonical_vector_id=3*canonical_scalar_id+component_xyz",
    }
    return payload, sha256_bytes(canonical_json(payload))


def build_manifest(root: Path, case: str, level: int) -> dict[str, Any]:
    if level not in (0, 1, 2):
        raise ValueError("only frozen levels h0, h1, h2 are admitted")
    model, _recipe, recipe_sha, model_sha = _validate_input(root, case)
    cells, by_address = _build_cells(model, level)
    faces = _all_face_pairs(model, cells, by_address, level)
    scalar_ndof, mapping = _canonical_dofs(cells, faces)
    if scalar_ndof != EXPECTED_SCALAR_DOFS[level]:
        raise ValueError(f"unexpected h{level} scalar count for {case}: {scalar_ndof}")
    boundary = _boundary_faces(model, by_address, level)
    support = [face for face in boundary if face["feature"] == "outer/profile" and {"axis": 1, "coordinate_mm": 0} in face["plane_tags"]]
    load = [face for face in boundary if face["feature"] == "outer/profile" and {"axis": 1, "coordinate_mm": 50} in face["plane_tags"]]
    if not support or not load:
        raise ValueError(f"missing frozen support/load faces for {case} h{level}")

    rust_map, rust_map_sha = _mapping_hash("rust", mapping, scalar_ndof)
    gismo_map, gismo_map_sha = _mapping_hash("gismo_expected", mapping, scalar_ndof)
    for cell in cells:
        if len(cell["controls_homogeneous"]) != LOCAL_DOF_COUNT or len(cell["scalar_dofs"]) != LOCAL_DOF_COUNT:
            raise ValueError(f"bad local Q2 cell in {case} h{level}/{cell['id']}")
        if any(point[3] <= 0 for point in cell["controls_homogeneous"]):
            raise ValueError(f"bad rational weight in {case} h{level}/{cell['id']}")

    payload = {
        "schema": "fieldcraft_rational_q2_c0_manifest_v1",
        "frozen_protocol_commit": FROZEN_PROTOCOL_COMMIT,
        "frozen_input_revision": FROZEN_INPUT_REVISION,
        "generator_sha256": sha256_bytes(Path(__file__).read_bytes()),
        "case": case,
        "case_set": CASES[case]["set"],
        "source": {
            "recipe_path": CASES[case]["recipe"],
            "recipe_sha256": recipe_sha,
            "model_path": CASES[case]["model"],
            "model_sha256": model_sha,
            "source_blocks": len(model["blocks"]),
            "source_interfaces": len(model["topology"]["interfaces"]),
        },
        "space": {
            "level": level,
            "width_per_axis": 1 << level,
            "degree": list(Q2_DEGREE),
            "basis": "rational_tensor_product_bernstein_q2",
            "continuity": "C0",
            "internal_knot_multiplicity": 2,
            "local_control_order": "u-major_v-middle_w-fastest",
            "cell_count": len(cells),
            "scalar_ndof": scalar_ndof,
            "vector_ndof": scalar_ndof * 3,
            "vector_component_order": ["x", "y", "z"],
            "vector_id_rule": "3*scalar_id+component_index",
        },
        "mapping_hashes": {"rust": rust_map_sha, "gismo_expected": gismo_map_sha},
        "implementation_maps": {"rust": rust_map, "gismo_expected": gismo_map},
        "cells": cells,
        "c0_faces": faces,
        "boundary_faces": boundary,
        "frozen_boundary_sets": {
            "support_feature": "outer/profile",
            "support_plane": {"axis": 1, "coordinate_mm": 0},
            "support_faces": [{"patch": x["patch"], "side": x["side"]} for x in support],
            "load_feature": "outer/profile",
            "load_plane": {"axis": 1, "coordinate_mm": 50},
            "load_faces": [{"patch": x["patch"], "side": x["side"]} for x in load],
        },
    }
    return payload


def write_manifests(root: Path, output: Path) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=True)
    entries = []
    for case in CASES:
        for level in (0, 1, 2):
            payload = build_manifest(root, case, level)
            path = output / f"fieldcraft_{case}_h{level}.json"
            data = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii") + b"\n"
            path.write_bytes(data)
            entries.append(
                {
                    "case": case,
                    "case_set": CASES[case]["set"],
                    "level": level,
                    "path": path.name,
                    "manifest_sha256": sha256_bytes(data),
                    "rust_map_sha256": payload["mapping_hashes"]["rust"],
                    "gismo_expected_map_sha256": payload["mapping_hashes"]["gismo_expected"],
                    "cells": payload["space"]["cell_count"],
                    "scalar_ndof": payload["space"]["scalar_ndof"],
                }
            )
    index = {
        "schema": "fieldcraft_rational_q2_c0_manifest_index_v1",
        "frozen_protocol_commit": FROZEN_PROTOCOL_COMMIT,
        "frozen_input_revision": FROZEN_INPUT_REVISION,
        "generator_sha256": sha256_bytes(Path(__file__).read_bytes()),
        "entries": entries,
    }
    index_path = output / "index.json"
    index_data = json.dumps(index, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii") + b"\n"
    index_path.write_bytes(index_data)
    index["index_sha256"] = sha256_bytes(index_data)
    return index


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=repo_root())
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("tests/references/gismo_elasticity/manifests"),
    )
    args = parser.parse_args(argv)
    output = args.output if args.output.is_absolute() else args.root / args.output
    index = write_manifests(args.root, output)
    print(json.dumps({"index_sha256": index["index_sha256"], "entries": len(index["entries"])}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
