#!/usr/bin/env python3
"""Rebuild non-gallery geometry deliverables and check their source parity."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import tempfile
import zipfile
from pathlib import Path

from check_gallery_geometry import step_content

ROOT = Path(__file__).resolve().parents[1]

RESULTS = ROOT / "docs/results"
# These archives have dedicated checks in the complete publication replay.
SPECIAL = {
    "compact": RESULTS / "fieldcraft-replay/fieldcraft-compact.zip",
    "crossed": RESULTS / "crossed-localization/inputs.zip",
    "atlas": RESULTS / "atlas-global-fem/replay.zip",
    "bevel": RESULTS / "opening-bevel-fit/inputs.zip",
    "traces": RESULTS / "physical-trace-budget/maps.zip",
    "cavities": RESULTS / "general-sweeps/cavities.zip",
    "shells": RESULTS / "station-shells/evidence.zip",
}
PUBLIC_REPLAYS = {
    RESULTS / "public-fem-replay/drawings.zip": "9b7f6a4a8042f2bc640bc354f19307e92df3854153888adcab10e6234dfe2faf",
    RESULTS / "public-fem-replay/observations.zip": "e16e55f902d3eda8dd73900ceaa44fd1bf89ae878e4ddd1b5c434871157daccc",
    RESULTS / "turned-section-work/inputs.zip": "73d52ee75647cedd7caca56ad10ec6b5d1f8199fe57939858a60cd309c35a4ae",
}


def check_public_replays() -> set[Path]:
    """Fail on a missing archive or an unassigned ZIP before any rebuild."""
    expected = set(SPECIAL.values()) | set(PUBLIC_REPLAYS)
    present = {p for p in RESULTS.rglob("*.zip") if p.is_file()}
    if expected != present:
        raise RuntimeError(f"Uncovered or missing archives in results: {expected ^ present}")
    for path, digest in PUBLIC_REPLAYS.items():
        check_frozen_archive(path, digest)
    return set(PUBLIC_REPLAYS)


def run(command: list[str], *, cwd: Path = ROOT) -> bytes:
    result = subprocess.run(command, cwd=cwd, check=True, stdout=subprocess.PIPE)
    return result.stdout


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_json(data: bytes) -> object:
    return json.loads(data)


def build(cli: Path, recipe: Path, output: Path) -> None:
    run([str(cli), "build", str(recipe), str(output)])


def audit(cli: Path, model: Path) -> dict[str, object]:
    return load_json(run([str(cli), "audit", str(model)]))


def export_step(cli: Path, model: Path, output: Path) -> None:
    run([str(cli), "export-step", str(model), str(output)])


def compare(label: str, expected: bytes, actual: bytes) -> None:
    if expected != actual:
        raise RuntimeError(
            f"{label} differs: expected sha256={sha256(expected)}, "
            f"actual sha256={sha256(actual)}"
        )


def compare_step(label: str, expected: bytes, actual: bytes) -> None:
    compare(label, step_content(expected), step_content(actual))


def check_frozen_archive(path: Path, manifest_hash: str, external: tuple[str, ...] = ()) -> None:
    """Verify every member; some manifests also describe unbundled FEM outputs."""
    manifest = path.with_suffix(".sha256").read_bytes()
    if sha256(manifest) != manifest_hash:
        raise RuntimeError(f"Changed frozen manifest for {path}")
    expected = {}
    for line in manifest.decode().splitlines():
        digest, member = line.split(maxsplit=1)
        if member in expected:
            raise RuntimeError(f"Duplicate manifest entry in {path}: {member}")
        expected[member] = digest
    for name in external:
        del expected[name]
    check_archive_members(path, expected)


def check_station_evidence(path: Path) -> None:
    """Authenticate the retained shell draw. Never invoke the reserved generator."""
    table = path.with_name("audit.tsv").read_bytes()
    if sha256(table) != "b08339a5b7231dcfbcea3a7209edad10bd6584c99753c9790274a3966d8361d0":
        raise RuntimeError(f"Changed shell audit table for {path}")
    expected = {}
    for row in csv.DictReader(table.decode().splitlines(), delimiter="\t"):
        stem = row["key"].replace("/", "-")
        if stem + ".step" in expected:
            raise RuntimeError(f"Duplicate shell audit key: {stem}")
        expected[stem + ".recipe.json"] = row["recipe_sha256"]
        expected[stem + ".step"] = row["step_sha256"]
    check_archive_members(path, expected)


def check_archive_members(path: Path, expected: dict[str, str]) -> None:
    with zipfile.ZipFile(path) as archive:
        if sorted(archive.namelist()) != sorted(expected):
            raise RuntimeError(f"Missing, duplicate or unverified inputs in {path}")
        for name, digest in expected.items():
            if sha256(archive.read(name)) != digest:
                raise RuntimeError(f"Frozen input differs: {path}:{name}")


def check_station_outputs(cli: Path, folder: Path, work: Path) -> set[Path]:
    """Check the four report illustrations, separately from any scientific draws."""
    checked = set()
    for stem in ("plate", "square-round", "three-levels", "tube"):
        recipe = folder / f"{stem}.recipe.json"
        native, step = folder / f"{stem}.model.json", folder / f"{stem}.step"
        model, export = work / native.name, work / step.name
        run([str(cli), "compile-station-solid", str(recipe), str(model)])
        compare(native.name, native.read_bytes(), model.read_bytes())
        audit = load_json(run([str(cli), "audit-native-feature", str(model), str(export)]))
        if not audit["definition_reproduces_body"] or audit["revision"] != "sha256:" + sha256(model.read_bytes()):
            raise RuntimeError(f"Station replay failed: {native.name}")
        compare_step(step.name, step.read_bytes(), export.read_bytes())
        checked.update((native, step))
    return checked


def check_bevel_replay(cli: Path, path: Path, work: Path, before: Path) -> None:
    check_frozen_archive(
        path, "d882459b8b0c821ca57e8cc98fb821812670c3864d35704f743296dbca34568d",
        ("native.step", "L4.msh", "L5.msh"),
    )
    feature, step = work / "bevel.json", work / "bevel.step"
    with zipfile.ZipFile(path) as archive:
        # The pre-edit feature was independently replayed by the crossed check.
        compare("bevel source", before.read_bytes(), archive.read("before.json"))
        feature.write_bytes(archive.read("feature.json"))
    replay = load_json(run([str(cli), "audit-native-feature", str(feature), str(step)]))
    if not replay["definition_reproduces_body"] or replay["revision"] != "sha256:" + sha256(feature.read_bytes()):
        raise RuntimeError("Opening bevel input failed native replay")
    # Normalized from the independent frozen native.step (raw hash in inputs.sha256).
    if sha256(step_content(step.read_bytes())) != "18bf6f38b80321a517aff850aa024a61c37dfedac052fceb17cd94dec8c15035":
        raise RuntimeError("Opening bevel STEP differs from the frozen geometry")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cli", type=Path, default=ROOT / "target/release/solidcraft-trivariate")
    parser.add_argument("--cargo", default="cargo")
    args = parser.parse_args()
    cli = args.cli.resolve()
    if not cli.is_file():
        raise SystemExit(f"CLI binary not found: {cli}")

    replays = check_public_replays()
    checks = 0
    with tempfile.TemporaryDirectory(prefix="solidcraft-reference-geometry-") as temp:
        work = Path(temp)

        # Current cross-bore and pocket deliverables are rebuilt from their source recipes.
        direct_cases = [
            (
                "g2-cross",
                ROOT / "tests/references/g2_cross_sketches.recipe.json",
                ROOT / "docs/results/g2-cross-plate.model.json",
                ROOT / "docs/results/g2-cross-trivariate.step",
            ),
            (
                "s3-face-pocket",
                ROOT / "tests/references/s3_face_pocket.recipe.json",
                ROOT / "docs/results/s3-face-pocket.model.json",
                ROOT / "docs/results/s3-face-pocket.step",
            ),
        ]
        for name, recipe, saved_model, saved_step in direct_cases:
            model, step = work / f"{name}.model.json", work / f"{name}.step"
            build(cli, recipe, model)
            result = audit(cli, model)
            if result.get("status") != "valid":
                raise RuntimeError(f"{name} audit did not pass: {result}")
            compare(f"{name} model", saved_model.read_bytes(), model.read_bytes())
            export_step(cli, model, step)
            compare_step(f"{name} STEP", saved_step.read_bytes(), step.read_bytes())
            checks += 2

        # Preserve and distinguish the independently exported SolidCore B-rep input.
        reference_step = ROOT / "docs/results/g2-cross-solidcore.step"
        if not reference_step.is_file() or not direct_cases[0][3].is_file():
            raise RuntimeError("independent SolidCore STEP reference is missing")
        if reference_step.read_bytes() == direct_cases[0][3].read_bytes():
            raise RuntimeError("independent SolidCore and trivariate STEP unexpectedly coincide byte-for-byte")
        checks += 1

        open_recipe = ROOT / "tests/references/s3_face_pocket_open_side.recipe.json"
        open_model = ROOT / "docs/results/s3-face-pocket-open-side.model.json"
        rebuilt = work / "s3-open-side.model.json"
        build(cli, open_recipe, rebuilt)
        if audit(cli, rebuilt).get("status") != "valid":
            raise RuntimeError("S3 open-side model audit did not pass")
        compare("S3 open-side model", open_model.read_bytes(), rebuilt.read_bytes())
        checks += 1

        # Rebuild all five compact FieldCraft variants from gallery source recipes.
        compact_path = SPECIAL["compact"]
        cases = {
            "x40-y80": "fieldcraft_x40_y80",
            "x50-y74": "fieldcraft_x50_y74",
            "x51-y74": "fieldcraft_x51_y74",
            "x64-y64": "fieldcraft_x64_y64",
            "x80-y40": "fieldcraft_x80_y40",
        }
        # Every downloadable solid in results must have a replay above or below.
        results = RESULTS
        covered = {p for _, _, model, step in direct_cases for p in (model, step)}
        covered.update((compact_path, open_model, reference_step))
        rim_sources = [
            ("s3-stock", "edit-s3-stock-rim", work / "s3-face-pocket.model.json"),
            ("fieldcraft", "edit-fieldcraft-bore-rims", ROOT / "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json"),
        ]
        for stem, command, source in rim_sources:
            for state in ("chamfer", "fillet"):
                filename = f"{stem}-{state}.step"
                saved = results / "fixed-rims" / filename
                regenerated = work / filename
                run([str(cli), command, str(source), state, str(regenerated)])
                compare_step(filename, saved.read_bytes(), regenerated.read_bytes())
                covered.add(saved)
                checks += 1
        crossed = SPECIAL["crossed"]
        expected = {
            "feature.json": "64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81",
            "job.json": "e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f",
            "grid21q12.json": "81e5bd8ab1cf16bbd779bc9ba254ab9bb28de9eefa65117703876e6283ad3577",
        }
        with zipfile.ZipFile(crossed) as archive:
            if sorted(archive.namelist()) != sorted(expected) or any(
                sha256(archive.read(k)) != v for k, v in expected.items()
            ):
                raise RuntimeError("Crossed stress inputs differ from the frozen protocol")
            feature = work / "feature.json"
            feature.write_bytes(archive.read("feature.json"))
        replay = load_json(run([str(cli), "audit-native-feature", str(feature), str(work / "crossed.step")]))
        if not replay["definition_reproduces_body"] or replay["revision"] != "sha256:" + expected["feature.json"]:
            raise RuntimeError("Crossed stress input failed native replay")
        covered.add(crossed)
        checks += 1
        # Frozen analysis data and the two-cut design inputs are not gallery solids.
        atlas = SPECIAL["atlas"]
        check_frozen_archive(atlas, "ecb5c08421aabda81aef695530911befd39932e192241db22f5a77d6eb4196d0")
        bevel = SPECIAL["bevel"]
        check_bevel_replay(cli, bevel, work, feature)
        covered.update((atlas, bevel))
        checks += 2
        # Frozen physical trace diagnostics, not editable solids. Verify both
        # ParaView surfaces against the same bytes as the independent replay.
        traces = SPECIAL["traces"]
        check_frozen_archive(traces, "8ae7bbd5cd3b08055110d3372a29871855da0a7ca2790592b2484701be831f3f")
        covered.add(traces)
        checks += 1
        # These are retained observations, not inputs to a new reserved draw.
        cavities = SPECIAL["cavities"]
        check_frozen_archive(cavities, "5ccc34c9252cf112475b62158764564188c6aeda1219fb8b19e056581405ebbd")
        shells = SPECIAL["shells"]
        check_station_evidence(shells)
        covered.update((cavities, shells))
        checks += 2
        covered.update(replays)
        checks += len(replays)
        station_outputs = check_station_outputs(cli, results / "general-sweeps", work)
        covered.update(station_outputs)
        checks += len(station_outputs)
        shipped = {p for p in results.rglob("*") if p.is_file()
                   and p.name.endswith((".model.json", ".step", ".zip"))}
        if covered != shipped:
            raise RuntimeError(f"Uncovered or missing geometry in results: {covered ^ shipped}")

        with zipfile.ZipFile(compact_path) as archive:
            geometries = {f"{case}/{case}.{ext}" for case in cases for ext in ("step", "model.json")}
            geometries.update(("plate/four-sector-plate.model.json", "plate/four-sector-plate.step"))
            members = [name for name in archive.namelist() if name.endswith((".step", ".model.json"))]
            if sorted(members) != sorted(geometries):
                raise RuntimeError("Missing, duplicate or unverified solids inside the FieldCraft bundle")
            for case, site_id in cases.items():
                stem = case
                recipe_bytes = (ROOT / f"docs/site/data/{site_id}/{site_id}.recipe.json").read_bytes()
                compare(f"{case} compact recipe", recipe_bytes, archive.read(f"{case}/{stem}.recipe.json"))
                recipe = work / f"{case}.recipe.json"
                recipe.write_bytes(recipe_bytes)
                model, step = work / f"{case}.model.json", work / f"{case}.step"
                build(cli, recipe, model)
                result = audit(cli, model)
                if result.get("status") != "valid":
                    raise RuntimeError(f"{case} audit did not pass: {result}")
                expected_model = archive.read(f"{case}/{stem}.model.json")
                if load_json(expected_model) != load_json(model.read_bytes()):
                    raise RuntimeError(f"{case} compact model geometry differs from current build")
                expected_audit = load_json(archive.read(f"{case}/{stem}.audit.json"))
                if expected_audit != result:
                    raise RuntimeError(f"{case} compact audit differs from current build")
                export_step(cli, model, step)
                compare_step(f"{case} compact STEP", archive.read(f"{case}/{stem}.step"), step.read_bytes())
                checks += 4

            # The control-prism recipe is also checked against the canonical test recipe.
            plate_recipe = ROOT / "tests/references/four_sector_plate.recipe.json"
            compare("control-prism recipe", plate_recipe.read_bytes(), archive.read("plate/four_sector_plate.recipe.json"))
            model, step = work / "control-prism.model.json", work / "control-prism.step"
            build(cli, plate_recipe, model)
            plate_audit = audit(cli, model)
            if plate_audit.get("status") != "valid":
                raise RuntimeError(f"control-prism audit did not pass: {plate_audit}")
            compare("control-prism model", archive.read("plate/four-sector-plate.model.json"), model.read_bytes())
            control_audit_name = "plate/four-sector-plate.audit.json"
            if control_audit_name not in archive.namelist():
                raise RuntimeError("compact bundle is missing the control-prism audit")
            if load_json(archive.read(control_audit_name)) != plate_audit:
                raise RuntimeError("control-prism audit differs from current build")
            export_step(cli, model, step)
            compare_step("control-prism STEP", archive.read("plate/four-sector-plate.step"), step.read_bytes())
            checks += 3

        # The annulus prototype files are complete model nets produced by Rust examples.
        annulus = ROOT / "docs/results/annulus-fixed-topology"
        commands = [
            ("annulus_four_block_chamfer", "sharp", "four-sharp.json", 4),
            ("annulus_four_block_chamfer", "chamfer", "four-chamfer.json", 4),
            ("annulus_prepared_volumes", "sharp 2", "ten-sharp.json", 10),
            ("annulus_prepared_volumes", "chamfer 2", "ten-chamfer.json", 10),
            ("annulus_prepared_volumes", "fillet 2", "ten-fillet.json", 10),
        ]
        for example, mode, filename, expected_blocks in commands:
            output = run(
                [args.cargo, "run", "--locked", "--offline", "--quiet", "--example", example, "--", *mode.split()]
            )
            saved = (annulus / filename).read_bytes()
            compare(f"{filename} Rust example", saved, output)
            model = load_json(output)
            blocks = model.get("blocks", model.get("charts", []))
            if len(blocks) != expected_blocks or any(not b.get("xyzw") for b in blocks):
                raise RuntimeError(f"{filename} is not a complete {expected_blocks}-map model")
            checks += 1

    print(f"geometry parity passed: {checks} checks; STEP comparison ignores only the header timestamp")
    print("annulus four-/ten-map prototypes reproduce complete coefficient models from native Rust examples")
    print(f"independent SolidCore reference retained: {reference_step.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
