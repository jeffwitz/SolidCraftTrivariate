"""Replay the pinned development corpus in a fresh directory, without installing its probes."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = "47df4061b1ca691b3238a79771279e758fcfa8cdcb67a1834fac63db2b8ad0d8"
ROUTES = ("s7", "recipe", "given", "blind_first")


def replay(archive, freecad, output):
    # This package contains executable measurement code. Accept only the reviewed bytes.
    with archive.open("rb") as stream:
        if hashlib.sha256(stream.read()).hexdigest() != ARCHIVE:
            raise ValueError("Expected the original 24 December corpus archive")
        output.mkdir(parents=True)
        with zipfile.ZipFile(stream) as z:
            for name in z.namelist():
                if name.startswith(("corpus25/scripts/", "corpus25/kernel_examples/",
                                    "corpus25/histories/", "corpus25/wrong_solid_cases/", "corpus25/run_all.sh")):
                    z.extract(name, output)
            baseline = list(csv.DictReader(z.read("corpus25/raw/coverage.csv").decode().splitlines()))
    corpus = output / "corpus25"
    with tempfile.TemporaryDirectory() as work:
        repo = Path(work)
        for name in ("Cargo.toml", "Cargo.lock", "src", "tests", "scripts", "tools", "docs"):
            (repo / name).symlink_to(ROOT / name)
        shutil.copytree(corpus / "kernel_examples", repo / "examples")
        shutil.copy(ROOT / "examples/step_section.rs", repo / "examples")
        target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target")).resolve()
        subprocess.run(["sh", "run_all.sh", repo, freecad], cwd=corpus, check=True,
                       env={**os.environ, "CARGO_TARGET_DIR": str(target)})
    check(corpus, baseline)


def check(corpus, baseline):
    raw = corpus / "raw"

    def read(name):
        return json.loads((raw / (name + ".json")).read_text())

    def index(name):
        return {r["part"]: r for r in read(name)}

    refs, s7 = index("brep_classification"), index("s7_results")
    recipes, ops = index("routes_recipe"), index("routes_ops")
    comparisons = {(r["case"], r["route"]): r for r in read("native_comparison")}
    if len(refs) != 25 or set(refs) != set(s7) or set(refs) != {r["part"] for r in baseline}:
        raise ValueError("Incomplete or changed part list")

    def material(row):
        return row["missing_mm3"] == row["extra_mm3"] == 0

    def native(name, ref, incremental):
        rows = ops if incremental else recipes
        if name not in rows:
            return "unavailable"
        answer = rows[name]["answer"]
        # The probe also exports the last successful prefix after a refusal.
        result = answer[-1]["result"] if incremental else answer["rings"]
        if "refusal" in result:
            return "refused"
        route = "ops:ops" if incremental else "recipe:rings"
        body = comparisons[name, route]
        if (body["solids"] == 1 and body["valid"] and material(body)
                and abs(result["volume_mm3"] - ref) < 1e-6 * ref):
            return "pass"
        return "wrong"

    rows = []
    for name in sorted(refs):
        v = refs[name]["volume_mm3"]
        step = s7[name]
        rows.append(dict(part=name,
                         s7="refused" if "refusal" in step else "pass" if material(step) else "wrong",
                         recipe=native(name, v, False), given=native(name, v, True),
                         blind_first=native(name + "~blind_first", v, True)))
    with (raw / "complete_parts.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["part", *ROUTES])
        writer.writeheader()
        writer.writerows(rows)

    failures = []
    passed = []
    columns = ("s7_from_step", "one_call_ring_planner", "incremental_given_order",
               "incremental_blind_first")
    for route, column in zip(ROUTES, columns):
        ok = {r["part"] for r in rows if r[route] == "pass"}
        lost = {r["part"] for r in baseline if r[column].startswith("exact")} - ok
        wrong = [r["part"] for r in rows if r[route] == "wrong"]
        refused = sum(r[route] == "refused" for r in rows)
        print(route, "complete", len(ok), "refused", refused, "unavailable",
              len(rows) - len(ok) - refused - len(wrong), "wrong", wrong)
        if lost or wrong:
            failures.append((route, sorted(lost), wrong))
        passed.append(ok)
    step, one, given, retry = passed
    print("S7 | one call | + given order | + reordered",
          len(step), len(one), len(one | given), len(one | given | retry))
    negatives = read("wrong_solids")
    if len(negatives) != 5 or any(not isinstance(r["ring_planner"], str) for r in negatives):
        failures.append("unsafe partial removal")
    if failures:
        raise SystemExit(f"Corpus regressions {failures}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("freecad_python", type=Path)
    parser.add_argument("new_output_directory", type=Path)
    args = parser.parse_args()
    replay(args.archive, args.freecad_python.resolve(), args.new_output_directory.resolve())
