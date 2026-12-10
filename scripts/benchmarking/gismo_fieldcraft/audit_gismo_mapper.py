#!/usr/bin/env python3
"""Audit native G+Smo gsDofMapper numbering against frozen neutral manifests.

This program reads rational Q2 cell geometry and explicit C0 topology from the
15 preregistered manifests. It only constructs G+Smo bases and asks
gsDofMapper for local-to-global indices; it does not assemble or solve a
mechanics problem.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any


FROZEN_PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
FROZEN_INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
GIOSMO_SHA = "0cf223f37f1ccb367dd7253937cee01c22ef881e"
GSELASTICITY_SHA = "48967e96d7c38ec84df62f6cedae275c11a75570"
MANIFEST_INDEX_SHA = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
SCALAR_DOFS = {0: 171, 1: 975, 2: 6399}
CELLS = {0: 10, 1: 80, 2: 640}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def git_head(path: Path) -> str:
    return subprocess.check_output(
        ["git", "-C", str(path), "rev-parse", "HEAD"], text=True
    ).strip()


def key_value(cache: str, key: str) -> str:
    match = re.search(rf"^{re.escape(key)}:[^=]*=(.*)$", cache, re.MULTILINE)
    if not match:
        raise ValueError(f"missing {key} in G+Smo CMakeCache")
    return match.group(1).strip()


def verify_pinned_build(args: argparse.Namespace) -> dict[str, Any]:
    gismo_source = args.gismo_source.resolve()
    gselasticity_source = args.gselasticity_source.resolve()
    gismo_build = args.gismo_build.resolve()
    gismo_install = args.gismo_install.resolve()
    if git_head(gismo_source) != GIOSMO_SHA:
        raise ValueError("G+Smo source checkout does not match frozen SHA")
    if git_head(gselasticity_source) != GSELASTICITY_SHA:
        raise ValueError("gsElasticity source checkout does not match frozen SHA")

    cache_path = gismo_build / "CMakeCache.txt"
    cache = cache_path.read_text(encoding="utf-8")
    if Path(key_value(cache, "CMAKE_HOME_DIRECTORY")).resolve() != gismo_source:
        raise ValueError("G+Smo build cache points at a different source tree")
    settings = {
        "GISMO_OPTIONAL": key_value(cache, "GISMO_OPTIONAL"),
        "GISMO_OPTIONAL_HEAD": key_value(cache, "GISMO_OPTIONAL_HEAD"),
        "GISMO_WITH_OPENMP": key_value(cache, "GISMO_WITH_OPENMP"),
        "GISMO_WITH_PARDISO": key_value(cache, "GISMO_WITH_PARDISO"),
    }
    expected = {
        "GISMO_OPTIONAL": "gsElasticity",
        "GISMO_OPTIONAL_HEAD": "OFF",
        "GISMO_WITH_OPENMP": "OFF",
        "GISMO_WITH_PARDISO": "OFF",
    }
    if settings != expected:
        raise ValueError(f"G+Smo build configuration differs from frozen pins: {settings}")

    pc_path = gismo_install / "lib/pkgconfig/gismo.pc"
    pc_text = pc_path.read_text(encoding="utf-8")
    version_match = re.search(r"^Version:\s*(\S+)\s*$", pc_text, re.MULTILINE)
    if not version_match:
        raise ValueError("missing G+Smo Version field in installed gismo.pc")
    version = version_match.group(1)
    if version != "26.9.0":
        raise ValueError(f"installed G+Smo version is {version}, expected 26.9.0")
    library_path = (gismo_install / "lib/libgismo.so.26.9.0").resolve()
    if not library_path.is_file():
        raise ValueError("pinned G+Smo shared library was not found in install prefix")

    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = str(gismo_install / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    linked = subprocess.check_output(["ldd", str(args.binary.resolve())], text=True, env=env)
    gismo_link = next((line.strip() for line in linked.splitlines() if "libgismo.so" in line), "")
    if not gismo_link or str(gismo_install / "lib/libgismo.so.26") not in gismo_link:
        raise ValueError(f"mapper executable did not resolve G+Smo from pinned install: {gismo_link}")
    # ldd includes an ASLR-dependent load address; keep only the stable mapping.
    gismo_link = gismo_link.split(" (", 1)[0]

    return {
        "gismo_source_sha": GIOSMO_SHA,
        "gselasticity_source_sha": GSELASTICITY_SHA,
        "gismo_version": version,
        "configuration": settings,
        "cmake_cache_sha256": sha256(cache_path.read_bytes()),
        "pkg_config_sha256": sha256(pc_path.read_bytes()),
        "gismo_library_sha256": sha256(library_path.read_bytes()),
        "resolved_gismo_link": gismo_link,
        "mapper_binary_sha256": sha256(args.binary.resolve().read_bytes()),
    }


def side_info(side: str) -> tuple[int, int]:
    if len(side) != 2 or side[0] not in "uvw" or side[1] not in "01":
        raise ValueError(f"invalid whole-face side {side!r}")
    return "uvw".index(side[0]), int(side[1])


def write_topology(manifest: dict[str, Any], path: Path) -> None:
    cell_index = {cell["id"]: ordinal for ordinal, cell in enumerate(manifest["cells"])}
    lines = [f"P {len(manifest['cells'])}"]
    for face in manifest["c0_faces"]:
        first_axis, first_upper = side_info(face["first"]["side"])
        second_axis, second_upper = side_info(face["second"]["side"])
        orient = face["orientation"]
        fields = (
            cell_index[face["first"]["patch"]], first_axis, first_upper,
            cell_index[face["second"]["patch"]], second_axis, second_upper,
            int(orient["swap"]), int(orient["flip_first"]), int(orient["flip_second"]),
        )
        lines.append("I " + " ".join(map(str, fields)))
    for face in manifest["boundary_faces"]:
        axis, upper = side_info(face["side"])
        lines.append(f"B {cell_index[face['patch']]} {axis} {upper}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def fmt(value: float) -> str:
    return f"{value:.17e}"


def write_geometry(manifest: dict[str, Any], path: Path) -> None:
    lines = ['<?xml version="1.0" encoding="UTF-8"?>', "<xml>"]
    for patch_id, cell in enumerate(manifest["cells"]):
        controls = cell["controls_homogeneous"]
        if len(controls) != 27 or any(int(point[3]) <= 0 for point in controls):
            raise ValueError(f"invalid rational Q2 controls in {cell['id']}")
        weights: list[str] = []
        coefs: list[str] = []
        # gsTensorBasis::index(u,v,w) is u + 3*v + 9*w, whereas manifest
        # local controls use (u*3+v)*3+w. This is a material permutation.
        for w in range(3):
            for v in range(3):
                for u in range(3):
                    h_x, h_y, h_z, h_w = map(int, controls[(u * 3 + v) * 3 + w])
                    weights.append(fmt(float(h_w)))
                    coefs.append(" ".join(fmt(float(c) / float(h_w)) for c in (h_x, h_y, h_z)))
        lines.extend([
            f'  <Geometry type="TensorNurbs3" id="{patch_id}">',
            '    <Basis type="TensorNurbsBasis3">',
            '      <Basis type="TensorBSplineBasis3">',
        ])
        for axis in range(3):
            lines.extend([
                f'        <Basis type="BSplineBasis" index="{axis}">',
                '          <KnotVector degree="2">',
                '0 0 0 1 1 1',
                '          </KnotVector>',
                '        </Basis>',
            ])
        lines.extend([
            '      </Basis>',
            '      <weights>',
            ' '.join(weights),
            '      </weights>',
            '    </Basis>',
            '    <coefs geoDim="3">',
            *coefs,
            '    </coefs>',
            '  </Geometry>',
        ])
    lines.append("</xml>")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def read_native_map(binary: Path, manifest: dict[str, Any], env: dict[str, str]) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="gismo-mapper-") as temp_name:
        temp = Path(temp_name)
        geometry_path = temp / "geometry.xml"
        topology_path = temp / "topology.tsv"
        write_geometry(manifest, geometry_path)
        write_topology(manifest, topology_path)
        output = subprocess.check_output(
            [str(binary), str(geometry_path), str(topology_path)], text=True, env=env
        )

    lines = iter(output.splitlines())
    header = next(lines).split()
    if len(header) != 5 or header[0] != "H":
        raise ValueError("unexpected mapper audit header")
    patches, interfaces, boundary_sides, scalar_size = map(int, header[1:])
    local_rows: list[list[list[int] | None]] = [
        [[None for _ in range(27)] for _ in range(3)] for _ in range(patches)
    ]
    patch_sizes = [0] * patches
    for line in lines:
        fields = line.split()
        if fields[0] == "P":
            patch, basis_size = map(int, fields[1:])
            patch_sizes[patch] = basis_size
        elif fields[0] == "D":
            patch, local = map(int, fields[1:3])
            ids = list(map(int, fields[3:]))
            if len(ids) != 3 or not 0 <= patch < patches or not 0 <= local < 27:
                raise ValueError("malformed local mapper row")
            for component, global_id in enumerate(ids):
                if local_rows[patch][component][local] is not None:
                    raise ValueError("duplicate local mapper row")
                local_rows[patch][component][local] = global_id
        else:
            raise ValueError(f"unknown mapper audit output row {fields[0]!r}")
    if patches != len(manifest["cells"]) or interfaces != len(manifest["c0_faces"]):
        raise ValueError("G+Smo multipatch counts differ from the frozen manifest")
    if boundary_sides != len(manifest["boundary_faces"]):
        raise ValueError("G+Smo boundary count differs from the frozen manifest")
    if scalar_size != int(manifest["space"]["scalar_ndof"]):
        raise ValueError(f"G+Smo scalar mapper size {scalar_size} != frozen count")
    if patch_sizes != [27] * patches:
        raise ValueError("G+Smo did not retain 27 local Q2 basis functions per cell")
    if any(value is None for patch in local_rows for component in patch for value in component):
        raise ValueError("G+Smo mapper output omitted one or more cell-local indices")

    local_to_global = [
        [[int(value) for value in component] for component in patch]
        for patch in local_rows
    ]
    rust_cells = manifest["cells"]
    component_permutations: list[list[int]] = []
    for component in range(3):
        global_to_canonical: list[int | None] = [None] * scalar_size
        canonical_to_global: list[int | None] = [None] * scalar_size
        for patch, cell in enumerate(rust_cells):
            canonical_local = cell["scalar_dofs"]
            for local, canonical in enumerate(canonical_local):
                global_id = local_to_global[patch][component][local]
                if not 0 <= global_id < scalar_size:
                    raise ValueError("G+Smo mapper returned an out-of-range global index")
                old_canonical = global_to_canonical[global_id]
                old_global = canonical_to_global[canonical]
                if old_canonical not in (None, canonical):
                    raise ValueError("one G+Smo mapper ID aliases distinct Rust canonical IDs")
                if old_global not in (None, global_id):
                    raise ValueError("one Rust canonical ID maps to distinct G+Smo mapper IDs")
                global_to_canonical[global_id] = canonical
                canonical_to_global[canonical] = global_id
        if any(value is None for value in global_to_canonical + canonical_to_global):
            raise ValueError("G+Smo-to-Rust permutation is not complete and bijective")
        component_permutations.append([int(value) for value in global_to_canonical])

    if not (component_permutations[0] == component_permutations[1] == component_permutations[2]):
        raise ValueError("G+Smo scalar mapper numbering differs between vector components")
    if any(not (patch[0] == patch[1] == patch[2]) for patch in local_to_global):
        raise ValueError("G+Smo local-to-global mapper arrays differ between vector components")
    for face in manifest["c0_faces"]:
        first_patch = next(i for i, cell in enumerate(rust_cells) if cell["id"] == face["first"]["patch"])
        second_patch = next(i for i, cell in enumerate(rust_cells) if cell["id"] == face["second"]["patch"])
        for first_local, second_local in face["local_node_pairs"]:
            for component in range(3):
                if local_to_global[first_patch][component][first_local] != local_to_global[second_patch][component][second_local]:
                    raise ValueError("G+Smo mapper failed to identify a frozen C0 trace pair")

    vector_permutations = [
        [3 * canonical + component for canonical in component_permutations[component]]
        for component in range(3)
    ]
    return {
        "patch_count": patches,
        "interface_count": interfaces,
        "boundary_side_count": boundary_sides,
        "scalar_dof_count": scalar_size,
        "vector_dof_count": 3 * scalar_size,
        "component_scalar_maps_identical": True,
        "gismo_scalar_to_rust_canonical": ",".join(map(str, component_permutations[0])),
        "gismo_scalar_to_rust_canonical_vector_by_component": [
            ",".join(map(str, permutation)) for permutation in vector_permutations
        ],
        "cell_local_to_gismo_scalar": [
            ",".join(map(str, patch[0])) for patch in local_to_global
        ],
        "c0_component_pair_checks": sum(len(face["local_node_pairs"]) for face in manifest["c0_faces"]) * 3,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--gismo-source", type=Path, required=True)
    parser.add_argument("--gselasticity-source", type=Path, required=True)
    parser.add_argument("--gismo-build", type=Path, required=True)
    parser.add_argument("--gismo-install", type=Path, required=True)
    parser.add_argument("--manifest-dir", type=Path, default=Path("tests/references/gismo_elasticity/manifests"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[3]
    manifest_dir = args.manifest_dir if args.manifest_dir.is_absolute() else root / args.manifest_dir
    index_path = manifest_dir / "index.json"
    index_bytes = index_path.read_bytes()
    if sha256(index_bytes) != MANIFEST_INDEX_SHA:
        raise SystemExit("frozen manifest index SHA differs from protocol")
    index = json.loads(index_bytes)
    if index["frozen_protocol_commit"] != FROZEN_PROTOCOL_COMMIT or index["frozen_input_revision"] != FROZEN_INPUT_REVISION:
        raise SystemExit("manifest index does not match the frozen protocol inputs")

    binary = args.binary.resolve()
    build = verify_pinned_build(args)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = str(args.gismo_install.resolve() / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")

    entries: dict[str, Any] = {}
    for indexed in index["entries"]:
        manifest_path = manifest_dir / indexed["path"]
        manifest_bytes = manifest_path.read_bytes()
        if sha256(manifest_bytes) != indexed["manifest_sha256"]:
            raise SystemExit(f"manifest hash mismatch: {manifest_path.name}")
        manifest = json.loads(manifest_bytes)
        case_level = f"{indexed['case']}_h{indexed['level']}"
        if len(manifest["cells"]) != CELLS[indexed["level"]]:
            raise SystemExit(f"frozen cell count mismatch: {case_level}")
        if manifest["space"]["scalar_ndof"] != SCALAR_DOFS[indexed["level"]]:
            raise SystemExit(f"frozen scalar DOF count mismatch: {case_level}")
        maps = read_native_map(binary, manifest, env)
        mapping_payload = {
            "case": indexed["case"],
            "level": indexed["level"],
            "manifest_sha256": indexed["manifest_sha256"],
            "component_scalar_maps_identical": maps["component_scalar_maps_identical"],
            "gismo_scalar_to_rust_canonical": maps["gismo_scalar_to_rust_canonical"],
            "gismo_scalar_to_rust_canonical_vector_by_component": maps["gismo_scalar_to_rust_canonical_vector_by_component"],
            "cell_local_to_gismo_scalar": maps["cell_local_to_gismo_scalar"],
        }
        maps["mapping_sha256"] = sha256(canonical_json(mapping_payload))
        maps["manifest_sha256"] = indexed["manifest_sha256"]
        entries[case_level] = maps
        print(
            f"{case_level}: patches={maps['patch_count']} interfaces={maps['interface_count']} "
            f"scalar_dofs={maps['scalar_dof_count']} c0_component_pairs={maps['c0_component_pair_checks']} "
            f"mapping_sha256={maps['mapping_sha256']}"
        )

    if len(entries) != 15:
        raise SystemExit(f"expected 15 manifests, audited {len(entries)}")
    report = {
        "schema": "fieldcraft_gismo_dof_mapper_audit_v1",
        "qualification": "native_gsDofMapper_pre_run_only_no_assembly_no_solve",
        "frozen_protocol_commit": FROZEN_PROTOCOL_COMMIT,
        "frozen_input_revision": FROZEN_INPUT_REVISION,
        "manifest_index_sha256": MANIFEST_INDEX_SHA,
        "gismo_build": build,
        "vector_rule": "canonical_vector_id=3*canonical_scalar_id+component_xyz; each component uses the actual gsElasticity scalar mapper ordering",
        "entries": entries,
        "fieldcraft_mechanics_assembled_or_solved": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(json.dumps(report, sort_keys=True, indent=2).encode("ascii") + b"\n")
    print(f"wrote {args.output} sha256={sha256(args.output.read_bytes())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
