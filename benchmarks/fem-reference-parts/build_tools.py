"""Build the pinned engines and this review's examples without touching either checkout."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

from ledger import HERE, guard, sha
from records import dump

KERNEL = "81508f678877d60d043239bc1bebea3643dc9fa3"
HOST = "a45157dae47becf7adad8a14c63b164ad66f0469"
REPO = HERE.parents[1]
ENGINE = "fieldcraft_case"
EXAMPLES = {
    "wide_columns": REPO / "examples/wide_columns.rs",
    "replay_native_history": REPO / "examples/replay_native_history.rs",
    "probe_field": REPO / "tools/column-elasticity/examples/probe_field.rs",
}


def snapshot(repo, revision, dest):
    dest.mkdir()
    with tempfile.TemporaryFile(dir=dest.parent) as f:
        subprocess.run(["git", "-C", repo, "archive", revision], stdout=f, check=True)
        f.seek(0)
        with tarfile.open(fileobj=f) as t:
            t.extractall(dest, filter="data")


def occt(compiler, headers, output):
    libraries = "TKSTEP TKXSBase TKBO TKTopAlgo TKBRep TKG3d TKMath TKernel TKSTEPBase TKSTEPAttr".split()
    subprocess.run(
        [
            compiler,
            "-O2",
            "-std=c++17",
            "-isystem",
            headers,
            HERE / "material.cpp",
            "-o",
            output,
            *["-l" + lib for lib in libraries],
        ],
        check=True,
    )


def overlay(host, kernel):
    examples = host / "crates/iga-step/examples"
    examples.mkdir(parents=True, exist_ok=True)
    (host / "crates/engine/examples").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(HERE / f"{ENGINE}.rs", host / f"crates/engine/examples/{ENGINE}.rs")
    shutil.copytree(kernel / "examples/column_record", examples / "column_record")
    for name, file in EXAMPLES.items():
        # Keep the original CLI of the pinned tree next to the new probes.
        if name == "wide_columns":
            file = kernel / "examples/wide_columns.rs"
        shutil.copyfile(file, examples / (name + ".rs"))


def build(work, opts):
    kernel = work / "SolidCraftTrivariate"
    host = work / "fieldcraft"
    snapshot(REPO, opts.kernel_revision, kernel)
    snapshot(opts.fieldcraft, opts.host_revision, host)
    overlay(host, kernel)
    target = work / "cargo"
    env = dict(
        os.environ,
        CARGO_TARGET_DIR=str(target),
        CARGO_INCREMENTAL="0",
        CARGO_PROFILE_RELEASE_LTO="off",
        CARGO_PROFILE_RELEASE_DEBUG="0",
        CARGO_PROFILE_RELEASE_CODEGEN_UNITS="32",
        CARGO_BUILD_JOBS=str(opts.jobs),
    )
    guard(work, opts.reserve_gib)
    args = [
        "cargo",
        "build",
        "--locked",
        "--release",
        "-p",
        "fieldcraft-engine",
        "-p",
        "fieldcraft-iga-step",
    ]
    if opts.offline:
        args.append("--offline")
    trace_args = args.copy()
    for name in [ENGINE, *EXAMPLES]:
        args.extend(["--example", name])
    subprocess.run(args, cwd=host, env=env, check=True)
    for name in [ENGINE, *EXAMPLES]:
        shutil.copy2(target / "release/examples" / name, opts.out / name)
    occt(opts.cxx, opts.headers, opts.out / "material")

    # Keep the original program unchanged. Only the pinned research pair
    # requires the separate observation driver, never a current candidate.
    if (opts.kernel_revision, opts.host_revision) == (KERNEL, HOST):
        from host_trace import build_trace

        build_trace(host, trace_args, env, opts.out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fieldcraft", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--reserve-gib", type=float, default=100)
    parser.add_argument(
        "--headers", type=Path, default=Path("/usr/include/opencascade")
    )
    parser.add_argument("--cxx", default="c++")
    parser.add_argument("--kernel-revision", default=KERNEL)
    parser.add_argument("--host-revision", default=HOST)
    opts = parser.parse_args()
    opts.out = opts.out.resolve()
    opts.out.mkdir(exist_ok=False, parents=True)
    guard(opts.out, opts.reserve_gib + 10)
    with tempfile.TemporaryDirectory(dir=opts.out) as temp:
        build(Path(temp), opts)
    names = [ENGINE, *EXAMPLES, "material"]
    dump(
        opts.out / "tools.json",
        dict(
            kernel=opts.kernel_revision,
            host=opts.host_revision,
            binaries={name: sha(opts.out / name) for name in names},
        ),
    )


if __name__ == "__main__":
    main()
