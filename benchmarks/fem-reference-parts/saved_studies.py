"""Exercise the same Solve dispatcher as the window on the transported studies."""

import argparse
import csv
from io import BytesIO
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import cli_study
from ledger import HERE, case_files, guard, read, sha
from records import dump, study
from summarise import index, write_csv


def comparison(case, result, baseline, volume, edited):
    target = min(
        grid["spacing"] for grid in case["iga"] if grid["resolve"] == "native_uniform"
    )
    for step, reply in zip(case["steps"], result["steps"], strict=True):
        name = step["name"]
        data = reply["summary"]
        if (
            reply["step"] != name
            or data["step"] != name
            or data["method"] != "iga"
            or data["resolve"] != "native_uniform"
            or data["automatic_spacing"]
            or not math.isclose(data["spacing"], target, rel_tol=1e-10)
            or data["volume_solver"] != "parents"
        ):
            raise ValueError(f"{name}: stored step or solver changed")
        datum = baseline[case["name"], name, "IGA", "uniform", target]
        work = data["strain_energy"]
        travel = data["max_displacement"]["value"]
        force = data["applied_total"]
        reaction = [-x for x in data["reaction_total"]]
        if (
            len(force) != 3
            or len(reaction) != 3
            or not all(math.isfinite(x) for x in (*force, *reaction))
            or not 0 < volume < math.inf
            or not math.isclose(data["volume"], volume, rel_tol=1e-6)
            or not (
                0 < work < math.inf and 0 < travel < math.inf and data["unknowns"] > 0
            )
            or math.dist(force, reaction) > 1e-6 * max(1.0, math.hypot(*force))
        ):
            raise ValueError(
                f"{name}: inconsistent volume, work, displacement or force balance"
            )
        match = (
            None
            if edited
            else (
                data["unknowns"] == int(datum["unknowns"])
                and math.isclose(work, float(datum["strain_energy_mJ"]), rel_tol=1e-5)
                and math.isclose(
                    travel, float(datum["max_displacement_mm"]), rel_tol=1e-5
                )
            )
        )
        yield dict(
            case=case["name"],
            step=name,
            edited=edited,
            volume_mm3=data["volume"],
            size_mm=target,
            unknowns=data["unknowns"],
            strain_energy_mJ=work,
            max_displacement_mm=travel,
            matches=match,
        )


def dispatch(tool, case, files, dest, edited, *, cli=False):
    stem = case["history"]
    prefix = ("edits/" if edited else "") + stem + "/"
    suffix = "-edited" if edited else ""
    fc = case["name"] + suffix + ".fc"
    content = files.read(prefix + fc)
    volume = json.loads(files.read(prefix + "native/verification.json"))["comparison"][
        "native"
    ]
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        drawing = Path(tmp) / (stem + suffix + ".sc")
        drawing.write_bytes(files.read(prefix + drawing.name))
        study(BytesIO(content), drawing, case)
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        path = Path(tmp) / fc
        path.write_bytes(content)
        if cli:
            return dict(
                volume=volume,
                study=sha(path),
                tool=sha(tool),
                reply=cli_study.solve(tool, path),
            )
        # Only the .fc is present. Neither JSON settings nor the drawing are passed to Solve.
        result = subprocess.run(
            [tool, "--study", fc],
            cwd=tmp,
            text=True,
            capture_output=True,
            timeout=3600,
            env=dict(
                os.environ,
                RAYON_NUM_THREADS="2",
                OMP_NUM_THREADS="1",
                OPENBLAS_NUM_THREADS="1",
            ),
        )
        if result.returncode:
            raise RuntimeError(result.stderr[-1200:])
        return dict(
            volume=volume,
            study=sha(path),
            tool=sha(tool),
            reply=json.loads(result.stdout),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("cases", nargs="*")
    parser.add_argument(
        "--cli",
        action="store_true",
        help="use a paired fieldcraft-cli instead of fieldcraft_case",
    )
    parser.add_argument("--reserve-gib", type=float, default=100)
    args = parser.parse_intermixed_args()
    args.out.mkdir(parents=True, exist_ok=False)
    with (HERE / "results.csv").open(newline="") as src:
        baseline = index(csv.DictReader(src))
    summary, failed = [], []
    with ZipFile(args.archive) as z:
        for path in case_files(args.cases):
            guard(args.out, args.reserve_gib)
            case = read(path)
            try:
                volumes = []
                for edited in (False, True):
                    guard(args.out, args.reserve_gib)
                    raw = dispatch(
                        args.tool.resolve(), case, z, args.out, edited, cli=args.cli
                    )
                    dump(
                        args.out
                        / (path.stem + ("-edited" if edited else "") + ".json"),
                        raw,
                    )
                    values = list(
                        comparison(case, raw["reply"], baseline, raw["volume"], edited)
                    )
                    volumes.append(raw["volume"])
                    summary.extend(values)
                    print(
                        path.stem,
                        "edited" if edited else "original",
                        [r["matches"] for r in values],
                        flush=True,
                    )
                    if any(r["matches"] is False for r in values):
                        failed.append(path.stem)
                if math.isclose(*volumes, rel_tol=1e-9):
                    raise ValueError("the revised geometry was not exercised")
            except Exception as e:
                dump(args.out / (path.stem + ".failure.json"), dict(reason=repr(e)))
                print(path.stem, repr(e), flush=True)
                failed.append(path.stem)
    if summary:
        write_csv(args.out / "saved.csv", summary)
    if failed:
        raise SystemExit("inspect these studies: " + ", ".join(failed))


if __name__ == "__main__":
    main()
