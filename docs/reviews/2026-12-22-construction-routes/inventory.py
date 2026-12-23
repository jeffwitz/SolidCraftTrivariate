"""Offline index of the reviewed dispatch tables, not a Rust parser or an admission test."""

import argparse
import collections
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests/references"))
import replay_geometry_recipes as replay  # noqa: E402 (project-local replay tool)


def files(*patterns):
    return subprocess.check_output(["git", "ls-files", *patterns], cwd=ROOT, text=True).splitlines()


def module(name):
    return (ROOT / "src" / (name + ".rs")).read_text()


def resolve(key):
    if key.startswith('"'):
        return json.loads(key)
    _, owner, name = key.split("::")
    return re.search(rf'const {name}: &str = "(\w+)";', module(owner))[1]


def group(owner, name):
    body = module(owner).split("const " + name + ":", 1)[1].split("= [", 1)[1].split("];", 1)[0]
    return re.findall(r'"(\w+)"', body)


def dispatch(method):
    # Restrict to the two top-level matches. Explicitly expand the guarded
    # bracket arm and the two local pair builders. Stop on unreviewed shapes.
    src = module("interchange").split("pub fn " + method + "(", 1)[1].split("\n}", 1)[0]
    arms = src.split(".text()? {\n", 1)[1].split("\n        _ =>", 1)[0]
    result = {}
    for arm in re.split(r"\n(?=        [^\s|{}])", arms):
        pattern, body = (s.strip() for s in arm.split("=>", 1))
        if pattern.startswith("family\n"):
            if not all(key in pattern for key in ["SECTION_FAMILIES", "PARAMETRIC_FAMILIES"]):
                raise ValueError(pattern)
            tags = re.findall(r'"(\w+)"', pattern) + group("interchange", "SECTION_FAMILIES")
            tags += group("bracket_json", "PARAMETRIC_FAMILIES")
        else:
            tags = [resolve(key.strip()) for key in pattern.split("|")]
        if tags == ["audited_treated_block_complex_v1"] and method == "audit":
            continue  # history verification only; not accepted as a recipe
        if tags in (["affine_pair_v1"], ["annular_pair_v1"]):
            adapter = "interchange"
        else:
            match = re.match(r"\{?\s*(?:crate|super)::(\w+)::" + method + r"\w*\(", body)
            if not match:
                raise ValueError(arm)
            adapter = match[1]
        for tag in tags:
            if tag in result:
                raise ValueError(f"duplicate {method}: {tag}")
            result[tag] = adapter
    return result


def evidence():
    inputs, excluded = replay.inventory()
    for source, recipe, ok in inputs:
        yield recipe["family"], "positive" if ok else "refusal", source
    for row in excluded:
        yield row["family"], "excluded", row["source"]
    # Outside the replay roots: named inputs, not arbitrarily embedded keys
    # in cached outputs, reports, .sc archives or scientific evidence ZIPs.
    for src in files("*.recipe.json", "tests/references/*jobs/*.json"):
        data = json.loads((ROOT / src).read_text())
        if src.endswith(".recipe.json"):
            if src.startswith(("tests/references/", "tests/regressions/")):
                continue
            category = "negative" if src.startswith("tests/counterexamples/") else src.split("/")[0]
            yield data.get("family") or data.get("schema"), category, src
        elif isinstance(data.get("recipe"), dict):
            yield data["recipe"]["family"], "mechanics", src + "#recipe"


def summary():
    table = dispatch("build")
    if table != dispatch("audit"):
        raise ValueError("review asymmetric dispatch before classifying routes")
    categories = ["positive", "refusal", "docs", "plugins", "mechanics", "negative"]
    by_tag = collections.defaultdict(collections.Counter)
    for tag, kind, src in evidence():
        if kind == "excluded" or tag in ("inclined_crossed_tools_v1", "station_solid_v1"):
            continue
        if tag not in table or kind not in categories:
            raise ValueError((tag, kind, src))
        by_tag[tag][kind] += 1
    yield ["family", "build_and_audit_module", *categories]
    for tag, adapter in sorted(table.items()):
        yield [tag, "src/" + adapter + ".rs", *(by_tag[tag][k] for k in categories)]


def modules():
    # Physical lines like wc -l. This includes comments and in-tree tests.
    result = collections.defaultdict(list)
    for path in files("src/*.rs"):
        parts = Path(path).with_suffix("").parts[1:]
        key = "/".join(parts[:2]) if parts[0] == "section_patches" else parts[0]
        result[key].append((ROOT / path).read_bytes().count(b"\n"))
    yield ["group", "files", "lines"]
    for group, sizes in sorted(result.items()):
        yield [group, len(sizes), sum(sizes)]


def dependencies(log):
    # Only use artifacts named by this invocation, not every old file in target/.
    # The reviewed dep-info uses relative paths without spaces on Linux.
    builds = {}
    record = None
    with log.open() as stream:
        for line in stream:
            record = json.loads(line)
            if record["reason"] != "compiler-artifact":
                continue
            target = record["target"]
            if target["src_path"] not in (str(ROOT / "src/lib.rs"), str(ROOT / "src/main.rs")):
                continue
            path = Path(record["filenames"][0])
            dep = path.with_name(path.stem.removeprefix("lib") + ".d")
            inputs = dep.read_text().splitlines()[0].split()[1:]
            key = (target["kind"][0], record["profile"]["test"])
            if key in builds:
                raise ValueError(f"duplicate Cargo artifact: {key}")
            builds[key] = {os.path.normpath(name) for name in inputs}
    if not record or record["reason"] != "build-finished" or record.get("success") is not True:
        raise ValueError("incomplete Cargo check")
    normal = builds["lib", False] | builds["bin", False]
    tests = builds["lib", True] | builds["bin", True]
    sources = set(files("src/*.rs"))
    if not {"src/lib.rs", "src/main.rs"} <= normal:
        raise ValueError("unexpected dep-info; review checkout paths")
    yield ["category", "path"]
    for path in sorted(sources | normal):
        if path not in sources:
            category = "resource"
        elif path in normal:
            category = "normal"
        else:
            category = "test-only" if path in tests else "not-seen"
        yield [category, path]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", choices=["families", "inputs", "modules", "deps"])
    parser.add_argument("--cargo-log", type=Path)
    args = parser.parse_args()
    view = args.view
    if view == "deps":
        if not args.cargo_log:
            parser.error("deps requires --cargo-log")
        rows = dependencies(args.cargo_log)
    elif view == "inputs":
        rows = [("family_or_schema", "kind", "source"), *sorted(evidence())]
    else:
        rows = summary() if view == "families" else modules()
    for row in rows:
        print(*row, sep="\t")


if __name__ == "__main__":
    main()
