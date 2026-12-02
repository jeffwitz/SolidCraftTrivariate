#!/usr/bin/env python3
"""Regenerate the manual's parameterized educational SVGs with the stdlib.

The figures illustrate mathematical and architectural contracts. Their drawing
coordinates, samples and hashes do not certify a kernel body. No Rust build,
geometry corpus, browser, font service or network request is used.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

from kernel_figures import concepts, geometry
from kernel_figures.svg import SVG

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "docs/rtd/_figure_sources/kernel-figures.json"
OUTPUT = ROOT / "docs/rtd/_static/kernel-figures"
RENDERERS = {
    "construction-philosophy": concepts.philosophy,
    "persistent-parent": concepts.persistent_parent,
    "exact-interface": concepts.exact_interface,
    "embedded-edge": geometry.embedded_edge,
    "pocket-termination": geometry.pocket_termination,
    "proof-contract": concepts.proof_contract,
    "three-statuses": concepts.three_statuses,
    "rational-controls": geometry.rational_controls,
    "construction-recipes": geometry.construction_recipes,
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()


def validate(config):
    if config["canvas"] != [1120, 680]:
        raise ValueError("The page layouts use a 1120 by 680 viewBox.")
    figures = config["figures"]
    ids = [figure["id"] for figure in figures]
    if len(set(ids)) != len(ids) or set(ids) != set(RENDERERS):
        raise ValueError("Every registered renderer needs exactly one source record.")
    for figure in figures:
        for field in ("title", "subtitle", "description", "scope", "kind", "sources", "labels"):
            if not figure.get(field):
                raise ValueError(f"{figure['id']}: missing {field}")
        if figure["kind"] not in {"schematic", "analytic-example"}:
            raise ValueError("A figure must declare its illustrative scope.")
        if not figure["labels"].get("panels"):
            raise ValueError(f"{figure['id']}: panel labels are required")
        for source in figure["sources"]:
            path = (ROOT / source).resolve()
            if not path.is_relative_to(ROOT) or not path.is_file():
                raise ValueError(f"{figure['id']}: missing local source {source}")
    params = {figure["id"]: figure["parameters"] for figure in figures}
    embedded = params["embedded-edge"]
    if not (0 < embedded["core_half_width"] < embedded["width"] / 2
            and 0 < embedded["core_half_height"] < embedded["height"] / 2
            and 0 < embedded["fillet_radius"] < min(embedded["width"], embedded["height"]) / 2):
        raise ValueError("Embedded section extents or corner radius are inadmissible for this drawing.")
    pocket = params["pocket-termination"]
    if not (pocket["a"] > pocket["c"] > 0 and pocket["b"] > 0
            and 0 < pocket["radius"] < min(pocket["b"], pocket["c"])
            and min(pocket["lower_height"], pocket["upper_height"]) > 0):
        raise ValueError("The local W/F/R drawing needs a>c>0, b>0 and a small positive radius.")
    for key in ["left_knots", "right_knots"]:
        knots = params["exact-interface"][key]
        if knots != sorted(set(knots)) or not all(0 < value < 1 for value in knots):
            raise ValueError("Illustrative interface knots must be unique interior breaks.")
    knots = params["persistent-parent"]["knots"]
    if knots != sorted(set(knots)) or not (1 <= len(knots) <= 3) or not all(0 < value < 1 for value in knots):
        raise ValueError("The parent layout accepts one to three ordered interior knots.")
    curve = params["rational-controls"]
    if curve["homogeneous_controls"] != [[1, 0, 1], [1, 1, 1], [0, 2, 2]]:
        raise ValueError("The printed circle equation requires the documented homogeneous controls.")
    if not (16 <= curve["drawing_samples"] <= 1000 and all(0 <= t <= 1 for t in curve["parameter_samples"])):
        raise ValueError("Invalid curve display sampling.")
    proof = params["proof-contract"]
    if not (0 < proof["dip_center"] < 1 and 0 < proof["dip_width"] < 0.1
            and all(0 <= t <= 1 and 1 - 1.6 * math.exp(-((t - proof["dip_center"]) / proof["dip_width"]) ** 2) > 0
                    for t in proof["sample_positions"])):
        raise ValueError("The sampling example requires positive samples and an interior negative dip.")
    recipe = params["construction-recipes"]
    if not all(0 < cut < stock for cut, stock in zip(recipe["cut"], recipe["stock"])) or not 0 < recipe["height"] <= 3:
        raise ValueError("The recipe drawing requires a proper corner cut and height in (0,3].")


def render(config):
    generator_sources = [Path(__file__).resolve()] + sorted(
        (ROOT / "scripts/kernel_figures").glob("*.py"))
    generator_hash = digest(b"\n".join(path.read_bytes() for path in generator_sources))
    source_hash = digest(canonical(config))
    outputs = {}
    manifest = {
        "purpose": "Reproducible educational figures; not kernel certificates",
        "source": CONFIG.relative_to(ROOT).as_posix(),
        "source_sha256": source_hash,
        "generator_sha256": generator_hash,
        "figures": [],
    }
    for figure in config["figures"]:
        filename = figure["id"] + ".svg"
        parameter_hash = digest(canonical({"figure": figure, "palette": config["palette"], "canvas": config["canvas"]}))
        metadata = {
            "id": figure["id"],
            "kind": figure["kind"],
            "source": CONFIG.relative_to(ROOT).as_posix(),
            "parameters_sha256": parameter_hash,
            "generator_sha256": generator_hash,
            "references": figure["sources"],
            "scope": figure["scope"],
        }
        drawing = SVG(config, figure, metadata)
        RENDERERS[figure["id"]](drawing, figure["parameters"])
        data = drawing.finish().encode()
        outputs[filename] = data
        manifest["figures"].append({
            "id": figure["id"],
            "file": filename,
            "kind": figure["kind"],
            "parameters_sha256": parameter_hash,
            "svg_sha256": digest(data),
            "references": figure["sources"],
        })
    outputs["manifest.json"] = (json.dumps(manifest, ensure_ascii=False, indent=2) + "\n").encode()
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare regenerated bytes; do not write")
    parser.add_argument("--list", action="store_true", help="list figure IDs and their illustrative scope")
    parser.add_argument("--output", type=Path, default=OUTPUT, help="output directory for an optional local preview")
    args = parser.parse_args()
    config = json.loads(CONFIG.read_text())
    validate(config)
    if args.list:
        for figure in config["figures"]:
            print(f"{figure['id']}: {figure['kind']}")
        return 0
    outputs = render(config)
    if args.check:
        errors = [name for name, data in outputs.items()
                  if not (args.output / name).is_file() or (args.output / name).read_bytes() != data]
        extras = {path.name for path in args.output.glob("*.svg")} - set(outputs)
        if errors or extras:
            for name in sorted(errors):
                print(f"stale or missing: {name}", file=sys.stderr)
            for name in sorted(extras):
                print(f"unregistered figure: {name}", file=sys.stderr)
            return 1
        print(f"Verified {len(outputs) - 1} deterministic SVGs and their source manifest.")
        return 0
    args.output.mkdir(parents=True, exist_ok=True)
    for name, data in outputs.items():
        (args.output / name).write_bytes(data)
    print(f"Generated {len(outputs) - 1} SVGs and manifest in {args.output}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
