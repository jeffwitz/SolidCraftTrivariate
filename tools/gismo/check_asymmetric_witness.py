#!/usr/bin/env python3
"""Check G+Smo evaluation against the independent rational witness oracle."""

import argparse
import json
import math
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path


TOLERANCE = 1e-10
SAMPLE_LINE = re.compile(r"sample\[(\d+)\].*?parameter=\[([^]]+)\] position=\[([^]]+)\] dX_dparam=\[\[([^]]+)\], \[([^]]+)\], \[([^]]+)\]\]")


def rational(value):
    return Fraction(int(value[0]), int(value[1]))


def floats(text):
    return [float(part.strip()) for part in text.split(",")]


def parse_reader_output(output):
    patches = {}
    current = None
    for line in output.splitlines():
        patch_match = re.search(r"patch ordinal=(\d+)", line)
        if patch_match:
            current = int(patch_match.group(1))
            patches[current] = {}
            continue
        sample_match = SAMPLE_LINE.search(line)
        if current is None or sample_match is None:
            continue
        sample_index = int(sample_match.group(1))
        patches[current][sample_index] = {
            "parameter": floats(sample_match.group(2)),
            "position": floats(sample_match.group(3)),
            "dX_dparam": [floats(sample_match.group(i)) for i in range(4, 7)],
        }
    return patches


def compare_oracle(reader, geometry_xml, geometry_map_path, exact_values_path):
    result = subprocess.run([reader, geometry_xml], check=True, text=True, capture_output=True)
    geometry_map = json.loads(Path(geometry_map_path).read_text())
    oracle = json.loads(Path(exact_values_path).read_text())
    if geometry_map.get("schema") != "gismo_geometry_map_v1":
        raise ValueError("unexpected geometry-map schema")
    if oracle.get("schema") != "independent_exact_nurbs_witness_v1":
        raise ValueError("unexpected independent-oracle schema")

    xml_ids = [int(element.attrib["id"]) for element in ET.parse(geometry_xml).getroot().findall("Geometry")]
    mapped_parents = sorted(geometry_map["parents"], key=lambda parent: parent["gismo_id"])
    if xml_ids != list(range(len(mapped_parents))):
        raise ValueError("XML Geometry IDs are not contiguous zero-based ordinals")
    if [parent["gismo_id"] for parent in mapped_parents] != xml_ids:
        raise ValueError("geometry-map ordinals disagree with XML Geometry IDs")

    samples = parse_reader_output(result.stdout)
    if sorted(samples) != list(range(len(mapped_parents))):
        raise ValueError("G+Smo reader patch count/order disagrees with geometry-map")

    max_position_error = 0.0
    max_derivative_error = 0.0
    max_parameter_error = 0.0
    comparisons = 0
    expected_by_sample = oracle["samples"]
    for ordinal, parent in enumerate(mapped_parents):
        native_id = parent["native_parent_id"]
        for sample_index, expected_sample in enumerate(expected_by_sample):
            expected_parent = next(
                candidate for candidate in expected_sample["parents"]
                if candidate["native_parent_id"] == native_id
            )
            actual = samples[ordinal][sample_index]
            expected_parameter = [float(rational(value)) for value in expected_sample["parameter"]]
            expected_position = [float(rational(value)) for value in expected_parent["position"]]
            expected_gradient = [
                [float(rational(value)) for value in row]
                for row in expected_parent["dX_dparam"]
            ]
            max_parameter_error = max(max_parameter_error, *(
                abs(a - b) for a, b in zip(actual["parameter"], expected_parameter)
            ))
            max_position_error = max(max_position_error, *(
                abs(a - b) for a, b in zip(actual["position"], expected_position)
            ))
            max_derivative_error = max(max_derivative_error, *(
                abs(actual["dX_dparam"][row][column] - expected_gradient[row][column])
                for row in range(3) for column in range(3)
            ))
            comparisons += 1

    if comparisons != len(mapped_parents) * len(expected_by_sample):
        raise ValueError("not all exact position/derivative samples were compared")
    if max(max_parameter_error, max_position_error, max_derivative_error) > TOLERANCE:
        raise ValueError(
            "G+Smo differs from the independent exact oracle: "
            f"parameter={max_parameter_error:.3e}, position={max_position_error:.3e}, "
            f"derivative={max_derivative_error:.3e}"
        )
    print(
        "asymmetric_xml_oracle "
        f"patches={len(mapped_parents)} samples={comparisons} "
        f"max_parameter_error={max_parameter_error:.3e} "
        f"max_position_error={max_position_error:.3e} "
        f"max_derivative_error={max_derivative_error:.3e} "
        f"tolerance={TOLERANCE:.1e} status=pass"
    )
    return geometry_map, samples


def side_key(side):
    return (int(side["gismo_id"]), int(side["axis"]), bool(side["upper"]))


def domain_tuple(interval):
    return tuple(rational(endpoint) for endpoint in interval)


def validate_boundary_map(geometry_map, boundary_map):
    if boundary_map.get("schema") != "gismo_boundary_map_v1":
        raise ValueError("unexpected boundary-map schema")
    if not boundary_map.get("multipatch_requires_whole_side_interfaces"):
        raise ValueError("boundary map does not declare the whole-side interface contract")

    parents = {int(parent["gismo_id"]): parent for parent in geometry_map["parents"]}
    if sorted(parents) != list(range(len(parents))):
        raise ValueError("geometry-map IDs must be contiguous ordinals")
    all_sides = {
        (patch, axis, upper)
        for patch in parents for axis in range(3) for upper in (False, True)
    }
    interface_sides = set()
    interface_specs = []

    for interface in boundary_map["interfaces"]:
        if interface.get("continuity") != "exact_rational_c0_trace":
            raise ValueError("unsupported interface continuity contract")
        first = interface["first"]
        second = interface["second"]
        for side in (first, second):
            key = side_key(side)
            if key not in all_sides or key in interface_sides:
                raise ValueError("invalid or duplicate interface side in boundary map")
            interface_sides.add(key)
            tangent_axes = [axis for axis in range(3) if axis != key[1]]
            expected_domain = [parents[key[0]]["active_domain"][axis] for axis in tangent_axes]
            observed_domain = side["domain"]
            if [tuple(domain_tuple(interval)) for interval in observed_domain] != [
                tuple(domain_tuple(interval)) for interval in expected_domain
            ]:
                raise ValueError("partial interface cannot be represented by this G+Smo adapter")
        orientation = interface["orientation"]
        if set(orientation) != {"swap", "flip_first", "flip_second"}:
            raise ValueError("unsupported interface orientation schema")
        interface_specs.append((first, second, orientation))

    external_sides = [side_key(side) for side in boundary_map["external_sides"]]
    if len(external_sides) != len(set(external_sides)):
        raise ValueError("duplicate external side in boundary map")
    if set(external_sides) & interface_sides:
        raise ValueError("a side is both external and internal")
    if set(external_sides) | interface_sides != all_sides:
        raise ValueError("boundary map does not cover every parent side exactly once")

    return external_sides, interface_specs


def run_mapped_c0_gate(preflight, geometry_xml, geometry_map, boundary_map):
    external_sides, interfaces = validate_boundary_map(geometry_map, boundary_map)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8") as topology_file:
        topology_file.write(f"P {len(geometry_map['parents'])}\n")
        for patch, axis, upper in external_sides:
            topology_file.write(f"B {patch} {axis} {int(upper)}\n")
        for first, second, orientation in interfaces:
            topology_file.write(
                "I "
                f"{first['gismo_id']} {first['axis']} {int(first['upper'])} "
                f"{second['gismo_id']} {second['axis']} {int(second['upper'])} "
                f"{int(orientation['swap'])} {int(orientation['flip_first'])} "
                f"{int(orientation['flip_second'])}\n"
            )
        topology_file.flush()
        result = subprocess.run(
            [preflight, "mapped-export-c0", geometry_xml, topology_file.name],
            check=True,
            text=True,
            capture_output=True,
        )
    print(result.stdout.strip())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reader", required=True)
    parser.add_argument("--preflight", required=True)
    parser.add_argument("geometry_xml")
    parser.add_argument("geometry_map")
    parser.add_argument("boundary_map")
    parser.add_argument("exact_values")
    args = parser.parse_args()
    geometry_map, _ = compare_oracle(
        args.reader, args.geometry_xml, args.geometry_map, args.exact_values
    )
    boundary_map = json.loads(Path(args.boundary_map).read_text())
    run_mapped_c0_gate(args.preflight, args.geometry_xml, geometry_map, boundary_map)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, StopIteration, subprocess.CalledProcessError) as error:
        print(f"asymmetric_witness_check status=fail reason={error}", file=sys.stderr)
        if isinstance(error, subprocess.CalledProcessError) and error.stderr:
            print(error.stderr, file=sys.stderr)
        sys.exit(1)
