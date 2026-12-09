#!/usr/bin/env python3
"""Run the temporary-view XML through pinned G+Smo geometry and C0 readers."""

import argparse
import json
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path


TOLERANCE = 1e-10
SAMPLE_LINE = re.compile(
    r"sample\[(\d+)\] fraction=\[([^]]+)\] parameter=\[([^]]+)\] "
    r"position=\[([^]]+)\] dX_dparam=\[\[([^]]+)\], \[([^]]+)\], \[([^]]+)\]\]"
)


def rational(value):
    return Fraction(int(value[0]), int(value[1]))


def floats(value):
    return [float(part.strip()) for part in value.split(",")]


def parse_reader_output(output):
    patches = {}
    current = None
    for line in output.splitlines():
        patch = re.search(r"patch ordinal=(\d+)", line)
        if patch:
            current = int(patch.group(1))
            patches[current] = {}
            continue
        sample = SAMPLE_LINE.search(line)
        if sample is None or current is None:
            continue
        patches[current][int(sample.group(1))] = {
            "fraction": floats(sample.group(2)),
            "parameter": floats(sample.group(3)),
            "position": floats(sample.group(4)),
            "dX_dparam": [floats(sample.group(i)) for i in range(5, 8)],
        }
    return patches


def run(command, cwd=None):
    result = subprocess.run(command, check=True, text=True, capture_output=True, cwd=cwd)
    return result.stdout


def compare_exact_sample(reader, geometry_xml, geometry_map, exact_sample):
    output = run([reader, str(geometry_xml)])
    mapped = json.loads(geometry_map.read_text())
    oracle = json.loads(exact_sample.read_text())
    if mapped.get("schema") != "gismo_geometry_map_v1":
        raise ValueError("unexpected geometry-map schema")
    if oracle.get("schema") != "gismo_conforming_view_exact_sample_v1":
        raise ValueError("unexpected exact-sample schema")

    parents = sorted(mapped["parents"], key=lambda entry: entry["gismo_id"])
    xml_ids = [int(item.attrib["id"]) for item in ET.parse(geometry_xml).getroot().findall("Geometry")]
    ordinals = [int(parent["gismo_id"]) for parent in parents]
    if xml_ids != list(range(len(parents))) or ordinals != xml_ids:
        raise ValueError("XML Geometry IDs and geometry-map ordinals disagree")

    patches = parse_reader_output(output)
    if sorted(patches) != xml_ids:
        raise ValueError("G+Smo did not load every mapped temporary patch")
    by_block = {entry["temporary_block_id"]: entry for entry in parents}
    target_id = oracle["temporary_block_id"]
    if target_id not in by_block:
        raise ValueError("exact sample names an unknown temporary cell")
    ordinal = int(by_block[target_id]["gismo_id"])
    sample_index = int(oracle["sample_index"])
    actual = patches[ordinal].get(sample_index)
    if actual is None:
        raise ValueError("G+Smo reader omitted the exact-oracle sample")

    expected_fraction = [float(rational(value)) for value in oracle["fraction"]]
    expected_parameter = [float(rational(value)) for value in oracle["parameter"]]
    expected_position = [float(rational(value)) for value in oracle["position"]]
    expected_gradient = [
        [float(rational(value)) for value in row]
        for row in oracle["dX_dparam"]
    ]
    errors = {
        "fraction": max(abs(a - b) for a, b in zip(actual["fraction"], expected_fraction)),
        "parameter": max(abs(a - b) for a, b in zip(actual["parameter"], expected_parameter)),
        "position": max(abs(a - b) for a, b in zip(actual["position"], expected_position)),
        "derivative": max(
            abs(actual["dX_dparam"][row][column] - expected_gradient[row][column])
            for row in range(3)
            for column in range(3)
        ),
    }
    if max(errors.values()) > TOLERANCE:
        raise ValueError(f"G+Smo differs from exact rational sample: {errors}")
    print(
        "conforming_view_geometry_oracle "
        f"patches={len(parents)} sample={sample_index} ordinal={ordinal} "
        f"temporary_block={target_id} "
        f"max_fraction_error={errors['fraction']:.3e} "
        f"max_parameter_error={errors['parameter']:.3e} "
        f"max_position_error={errors['position']:.3e} "
        f"max_dX_error={errors['derivative']:.3e} "
        f"tolerance={TOLERANCE:.1e} status=pass"
    )
    return mapped, patches


def interval(value):
    return tuple(rational(endpoint) for endpoint in value)


def validate_boundary_map(geometry_map, boundary_map):
    if boundary_map.get("schema") != "gismo_boundary_map_v1":
        raise ValueError("unexpected boundary-map schema")
    if boundary_map.get("multipatch_requires_whole_side_interfaces") is not True:
        raise ValueError("boundary map does not declare whole-side interfaces")

    parents = {int(parent["gismo_id"]): parent for parent in geometry_map["parents"]}
    all_sides = {
        (patch, axis, upper)
        for patch in parents
        for axis in range(3)
        for upper in (False, True)
    }
    internal = set()
    specifications = []
    for interface in boundary_map["interfaces"]:
        if interface.get("continuity") != "exact_rational_c0_trace":
            raise ValueError("unsupported temporary-interface continuity")
        for side in (interface["first"], interface["second"]):
            key = (int(side["gismo_id"]), int(side["axis"]), bool(side["upper"]))
            if key not in all_sides or key in internal:
                raise ValueError("invalid or duplicate mapped interface side")
            internal.add(key)
            parent = parents[key[0]]
            if side["temporary_block_id"] != parent["temporary_block_id"]:
                raise ValueError("interface block ID disagrees with geometry-map ordinal")
            if side["native_parent_id"] != parent["native_parent_id"]:
                raise ValueError("interface native parent ID disagrees with geometry map")
            tangent_axes = [axis for axis in range(3) if axis != key[1]]
            expected_domain = [parent["active_domain"][axis] for axis in tangent_axes]
            if [interval(value) for value in side["domain"]] != [
                interval(value) for value in expected_domain
            ]:
                raise ValueError("temporary interface is not a full cell side")
        orientation = interface["orientation"]
        if set(orientation) != {"swap", "flip_first", "flip_second"}:
            raise ValueError("unsupported interface orientation")
        specifications.append((interface["first"], interface["second"], orientation))

    external = set()
    for side in boundary_map["external_sides"]:
        key = (int(side["gismo_id"]), int(side["axis"]), bool(side["upper"]))
        if key not in all_sides or key in external:
            raise ValueError("invalid or duplicate mapped exterior side")
        parent = parents[key[0]]
        if side["temporary_block_id"] != parent["temporary_block_id"]:
            raise ValueError("exterior block ID disagrees with geometry-map ordinal")
        if side["native_parent_id"] != parent["native_parent_id"]:
            raise ValueError("exterior native parent ID disagrees with geometry map")
        tangent_axes = [axis for axis in range(3) if axis != key[1]]
        expected_domain = [parent["active_domain"][axis] for axis in tangent_axes]
        if [interval(value) for value in side["domain"]] != [
            interval(value) for value in expected_domain
        ]:
            raise ValueError("exterior side domain disagrees with its temporary cell")
        external.add(key)
    if external & internal or external | internal != all_sides:
        raise ValueError("interface/exterior maps do not cover all cell sides exactly once")
    return external, specifications


def require_swapped_reversed_source_interface(boundary_map):
    interfaces = [
        interface
        for interface in boundary_map["interfaces"]
        if interface.get("kind") == "source_parent_interface"
    ]
    if len(interfaces) != 1:
        raise ValueError("expected one source-parent interface in orientation witness")
    orientation = interfaces[0]["orientation"]
    expected = {"swap": True, "flip_first": False, "flip_second": True}
    if orientation != expected:
        raise ValueError(f"exported orientation {orientation} differs from {expected}")
    print(
        "conforming_view_orientation "
        "swap=true flip_first=false flip_second=true status=pass"
    )


def run_explicit_interface_preflight(preflight, geometry_xml, geometry_map, boundary_map, output_dir):
    external, interfaces = validate_boundary_map(geometry_map, boundary_map)
    lines = [f"P {len(geometry_map['parents'])}"]
    for patch, axis, upper in sorted(external):
        lines.append(f"B {patch} {axis} {int(upper)}")
    for first, second, orientation in interfaces:
        lines.append(
            "I "
            f"{first['gismo_id']} {first['axis']} {int(first['upper'])} "
            f"{second['gismo_id']} {second['axis']} {int(second['upper'])} "
            f"{int(orientation['swap'])} {int(orientation['flip_first'])} "
            f"{int(orientation['flip_second'])}"
        )
    topology = output_dir / "explicit-topology.tsv"
    topology.write_text("\n".join(lines) + "\n")
    output = run([preflight, "mapped-export-c0", str(geometry_xml), str(topology)])
    if "topology_source=boundary_map_explicit" not in output:
        raise ValueError("preflight did not report explicit boundary-map topology")
    if f"patches={len(geometry_map['parents'])}" not in output:
        raise ValueError("preflight patch count disagrees with geometry map")
    if f"interfaces={len(interfaces)}" not in output or "status=pass" not in output:
        raise ValueError(f"explicit-interface preflight failed: {output.strip()}")
    values = dict(re.findall(r"([a-zA-Z_]+)=([^\s]+)", output))
    selected = [
        "mode",
        "topology_source",
        "patches",
        "interfaces",
        "shared_trace_pairs",
        "max_interface_trace_jump",
        "status",
    ]
    if any(key not in values for key in selected):
        raise ValueError("preflight omitted an expected geometry/topology field")
    print("gismo_explicit_interface_preflight " + " ".join(f"{key}={values[key]}" for key in selected))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reader", required=True)
    parser.add_argument("--preflight", required=True)
    parser.add_argument(
        "--orientation", choices=("identity", "swap-reversed"), default="identity"
    )
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    run(
        [
            "cargo",
            "run",
            "--locked",
            "--offline",
            "--example",
            "gismo_conforming_witness",
            "--",
            str(output_dir),
            args.orientation,
        ],
        cwd=root,
    )
    geometry_xml = output_dir / "geometry.xml"
    geometry_map_path = output_dir / "geometry-map.json"
    boundary_map_path = output_dir / "boundary-map.json"
    exact_sample_path = root / "tests/references/gismo_conforming_view/exact-sample.json"
    geometry_map, _ = compare_exact_sample(
        args.reader, geometry_xml, geometry_map_path, exact_sample_path
    )
    boundary_map = json.loads(boundary_map_path.read_text())
    if args.orientation == "swap-reversed":
        require_swapped_reversed_source_interface(boundary_map)
        compare_exact_sample(
            args.reader,
            geometry_xml,
            geometry_map_path,
            root / "tests/references/gismo_conforming_view/swapped-reversed-exact-sample.json",
        )
    run_explicit_interface_preflight(
        args.preflight, geometry_xml, geometry_map, boundary_map, output_dir
    )
    print(f"conforming_view_witness artifacts={output_dir}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        print(f"conforming_view_witness status=fail reason={error}", file=sys.stderr)
        if isinstance(error, subprocess.CalledProcessError) and error.stderr:
            print(error.stderr, file=sys.stderr)
        sys.exit(1)
