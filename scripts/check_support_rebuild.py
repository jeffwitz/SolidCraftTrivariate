"""Regress today's support census and reproduce the published one independently.

Ordinals belong to a fingerprinted model. Neither constructor nor any saved
model may stand in for the other constructor, even after an audit failure.
"""

from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

from census_support_interfaces import ROOT, sha256
from check_pair_parent_polygons import replay


PUBLISHED = "9942367ef0a0d3f926bdc11a195a12ea4eb7804a"
REFERENCE = ROOT / "docs/results/support-census"
PINS = ROOT / "tests/references/support-census/rebuild.json"


def published_cli(source):
    """Build the dependency-free study binary in a new private directory."""
    archive = subprocess.check_output([
        "git", "--no-replace-objects", "archive", "--format=tar", PUBLISHED,
        "Cargo.toml", "Cargo.lock", "src",
    ], cwd=ROOT)
    with tarfile.open(fileobj=BytesIO(archive)) as files:
        files.extractall(source, filter="data")
    target = source / "target"
    subprocess.run([
        "cargo", "build", "--release", "--locked", "--offline", "--bin",
        "solidcraft-trivariate", "--target-dir", target,
    ], cwd=source, check=True)
    return target / "release/solidcraft-trivariate"


def verify_pass(census, expected, cli_hash, count):
    """Require fresh models, exact traces and both fields from the indicated CLI."""
    origin = census["run_provenance"]
    if origin["model_execution"] != "built_and_audited" or origin["cli_sha256"] != cli_hash:
        raise ValueError("unexpected census provenance")
    entries = census["polygon_recipes"]["entries"]
    if len(entries) != len(expected) or {e["recipe_sha256"] for e in entries} != expected.keys():
        raise ValueError("different census membership")
    if sum(e["declared_interface_count"] for e in entries) != count:
        raise ValueError("different interface count")
    for entry in entries:
        key = entry["recipe_sha256"]
        if entry["build_reused_from_completed_run"] is not False or entry["status"] != "admitted":
            raise ValueError(f"missing fresh build: {key}")
        if entry["model_sha256"] != expected[key]["model_sha256"]:
            raise ValueError(f"incorrect model: {key}")
        if entry["exact_trace_count"] != entry["declared_interface_count"]:
            raise ValueError(f"incomplete trace coverage: {key}")
        fields = entry["native_inherited_space"]
        for field in ("pz2_c0", "pz2_inherited_c1"):
            if fields[field]["status"] != "exported":
                raise ValueError(f"failed {field} export: {key}")


def run(script, *args):
    subprocess.run([sys.executable, ROOT / "scripts" / script, *args], cwd=ROOT, check=True)


def exercise(cli, work, transitions, pairs, count, revision):
    census = work / "census.json"
    index = work / "role-index.json"
    digest = sha256(cli.read_bytes())
    print(f"Fresh support builds: {revision}, CLI SHA-256 {digest}", flush=True)
    run("census_support_interfaces.py", "--cli", cli, "--work", work, "--output", census)
    run("census_transverse_transitions.py", "--models", work / "models", "--work", transitions)
    run("index_support_roles.py", "--census", census, "--transitions", transitions, "--output", index)
    roles = json.loads(index.read_bytes())["polygons"]
    verify_pass(json.loads(census.read_bytes()), roles, digest, count)
    replay(census, pairs, count, cli)
    source = dict(compiler_revision=revision, cli_sha256=digest)
    (work / "compiler.json").write_text(json.dumps(source, indent=2) + "\n")
    return roles


def verify_rebuild(live, pins):
    for name, key in [("role-index.json", "role_index_sha256"),
                      ("pairs/summary.json", "pair_summary_sha256")]:
        if sha256((live / name).read_bytes()) != pins[key]:
            raise ValueError(f"{name} differs from {pins['revision']}")


def main():
    if not __debug__:
        raise RuntimeError("the independent oracles require Python assertions")
    build = ROOT / "build"
    live = build / "support-rebuild"
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    current = exercise(ROOT / "target/release/solidcraft-trivariate", live, live / "transitions",
                       live / "pairs", 3611, revision)
    verify_rebuild(live, json.loads(PINS.read_bytes()))
    expected = json.loads((REFERENCE / "role-index.json").read_bytes())["polygons"]
    if current.keys() != expected.keys():
        raise ValueError("published recipe membership differs from the current corpus")
    with TemporaryDirectory(prefix="support-source-", dir=build) as source:
        original = exercise(published_cli(Path(source)), build / "support-census",
                            build / "transverse-transitions", build / "pair-parent-expanded",
                            3136, PUBLISHED)
    if original != expected:
        raise ValueError("published model fingerprints or interface roles have changed")
    print(f"Verified {len(current)} current and {len(original)} published reconstructions")


if __name__ == "__main__":
    main()
