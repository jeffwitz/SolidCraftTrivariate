"""Reopen the designs, solve and persist every grid, sequentially.

Use the Code_Aster Python. See README.md for the two release executables,
source drawings and a one-command recipe. A failed stage is never promoted.
"""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from ledger import HERE, TET, case_files, guard, levels, read, rows, sha, validate
from records import check, dump, stage, study
from step_check import verify

LUG = "abaqus_lug"


def run(dest, command, timeout):
    with (dest / "records.jsonl").open("x") as out, (dest / "log.txt").open("x") as err:
        env = dict(
            os.environ,
            RAYON_NUM_THREADS="2",
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        proc = subprocess.run(
            command, cwd=dest, env=env, stdout=out, stderr=err, timeout=timeout
        )
    if proc.returncode:
        tail = (dest / "log.txt").read_bytes()[-2000:].decode(errors="replace")
        raise RuntimeError(f"{dest}: exit {proc.returncode} {tail}")
    return rows(dest / "records.jsonl")


def design(opts, path, case, dest):
    name = case["name"]
    base = case["history"]
    drawing = opts.drawings / base / f"{base}.sc"
    checks = read(drawing.parent / "checks.json")
    if checks["sha256"] != sha(drawing):
        raise ValueError(f"{name}: drawing differs from the checked source")
    inputs = dict(
        case=sha(path),
        drawing=sha(drawing),
        reader=sha(opts.material),
        tool=sha(opts.tool),
    )
    with stage(dest, inputs, opts.resume) as d:
        if d is None:
            return
        shutil.copyfile(drawing, d / drawing.name)
        step, fc = f"{name}.step", f"{name}.fc"
        [info] = run(d, [opts.tool, path, drawing.name, step, fc, "--design-only"], 900)
        study(d / fc, drawing, case)
        if (
            info["case"] != name
            or abs(info["volume"] / checks["volume_mm3"] - 1) > 1.0e-6
        ):
            raise ValueError("different source volume in FieldCraft and SolidCraft")
        dump(d / "surfaces.json", verify(opts.material, d / step, case, info["volume"]))


def iga(opts, path, case, root, inputs, volume):
    name = case["name"]
    with stage(root / "iga", dict(inputs, tool=sha(opts.tool)), opts.resume) as d:
        if d is None:
            return
        fc = name + ".fc"
        shutil.copyfile(root / "design" / fc, d / fc)
        # Re-open with no .sc in this directory. The study has to be self-contained.
        info, *data = run(d, [opts.tool, path, fc, name + ".step"], 14400)
        if info["case"] != name or abs(info["volume"] / volume - 1) > 1.0e-6:
            raise ValueError("study lost its design")
        if sha(d / (name + ".step")) != inputs["step"]:
            raise ValueError("study STEP and FEM STEP are different")
        validate(case, "IGA", data, volume)


def tet(opts, path, case, root, inputs, volume, embedded):
    bucket = "tet" if embedded else "plain"
    base = root / bucket
    ref = root / "design" / "surfaces.json"
    if not embedded:
        case = dict(case, points=[])
    step = root / "design" / (case["name"] + ".step")
    runner = HERE / "code_aster_case.py"
    for index, _ in enumerate(levels(case)):
        print(case["name"], bucket, index, flush=True)
        guard(opts.out, opts.reserve_gib)
        key = dict(
            inputs,
            index=index,
            embedded=embedded,
            runner=sha(runner),
            python=sha(sys.executable),
        )
        with stage(base / str(index), key, opts.resume) as d:
            if d is None:
                continue
            current = path
            if not embedded:
                current = d / "case.json"
                dump(current, case)
            with tempfile.TemporaryDirectory(dir=d) as scratch:
                data = run(
                    d,
                    [
                        sys.executable,
                        runner,
                        current,
                        step,
                        scratch,
                        "--receipt",
                        ref,
                        "--level",
                        str(index),
                        "--reserve-gib",
                        str(opts.reserve_gib),
                    ],
                    3600,
                )
                validate(case, TET, data, volume, index)
                for row in data:
                    area = read(ref)["area"]
                    if area.keys() != row["area"].keys() or any(
                        abs(row["area"][k] / v - 1) > 1.0e-6 for k, v in area.items()
                    ):
                        raise ValueError("named surface area changed")
    validate(case, TET, tetra_records(base, case), volume)


def tetra_records(base, case):
    return [
        r
        for i in range(len(levels(case)))
        for r in rows(base / str(i) / "records.jsonl")
    ]


def compare(opts, path):
    case = read(path)
    name = case["name"]
    if name != path.stem:
        raise ValueError("case key mismatch")
    root = opts.out / name
    src = root / "design"
    guard(opts.out, opts.reserve_gib)
    if opts.stage in ("all", "design"):
        print(name, "create", flush=True)
        design(opts, path, case, src)
    if check(src)["case"] != sha(path):
        raise ValueError("case changed after study creation")
    step = src / (name + ".step")
    inputs = dict(
        case=sha(path),
        step=sha(step),
        study=sha(src / (name + ".fc")),
        faces=sha(src / "surfaces.json"),
    )
    volume = read(src / "records.jsonl")["volume"]
    if opts.stage in ("all", "iga"):
        print(name, "solve", flush=True)
        iga(opts, path, case, root, inputs, volume)
    if opts.stage in ("all", "aster"):
        tet(opts, path, case, root, inputs, volume, True)
        if name == LUG:
            tet(opts, path, case, root, inputs, volume, False)
    print(name, opts.stage, "completed", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--material", type=Path, required=True)
    parser.add_argument("--drawings", type=Path, required=True)
    parser.add_argument("--reserve-gib", type=float, default=100)
    parser.add_argument(
        "--stage", choices=["all", "design", "iga", "aster"], default="all"
    )
    parser.add_argument("--resume", action="store_true")
    opts = parser.parse_intermixed_args()
    for attr in ("tool", "out", "drawings", "material"):
        setattr(opts, attr, getattr(opts, attr).resolve())
    opts.out.mkdir(exist_ok=True, parents=True)
    failed = []
    for path in case_files(opts.cases):
        try:
            compare(opts, path)
        except Exception as e:
            print(path.stem, repr(e), file=sys.stderr, flush=True)
            failed.append(path.stem)
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
