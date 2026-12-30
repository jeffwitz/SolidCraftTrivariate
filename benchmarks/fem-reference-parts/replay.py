"""Reproduce the published experiment in an empty working directory."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import platform

from build_tools import HOST, KERNEL, ENGINE, EXAMPLES
from ledger import HERE, guard, read, sha
from records import dump


def command(path, *args):
    print(">", path, *args, flush=True)
    subprocess.run(
        [sys.executable, "-u", HERE / path, *map(str, args)], cwd=HERE, check=True
    )


def numerical(raw, drawing, tools, reserve, run_dir):
    binary = tools / "probe_field"

    def run(script, *args):
        guard(raw, reserve)
        command(script, *args)

    body = drawing / "calculix_stepped_shaft/source/placed.body.json"
    baseline = raw / "native-diagnostic"
    run("meridian.py", raw / "axis", "--grids", 16, 32, 64, 128)
    run("shoulder.py", binary, body, baseline)
    run("rings.py", binary, raw / "ring", 40.8248, 13.6083, 8)
    for depth, arguments in [
        (2, ["interior", "tangent", "both"]),
        (2, ["interior", "--contacts"]),
        (3, ["interior", "boundary", "--contacts"]),
    ]:
        run(
            "field_knots.py",
            binary,
            body,
            baseline / "original-5.json",
            raw / "knots",
            depth,
            *arguments,
        )
    run(
        "stored_points.py",
        binary,
        body,
        raw,
        run_dir / "calculix_stepped_shaft/iga/records.jsonl",
        "--record-failures",
    )
    run("host_probes.py", tools, body, raw, run_dir / "calculix_stepped_shaft/iga")
    run("paired.py", binary, raw / "knots", raw / "paired")
    run("stress.py", raw, body, raw / "stress")


def tools_ready(tools):
    stamp = read(tools / "tools.json")
    if stamp["kernel"] != KERNEL or stamp["host"] != HOST:
        raise ValueError("tool revisions differ from the frozen pair")
    trace = read(tools / "trace.json")
    if (
        trace["executable"] != sha(tools / "fieldcraft_trace")
        or trace["reference"] != stamp["binaries"][ENGINE]
    ):
        raise ValueError("trace driver does not match the paired tool")
    for name in [ENGINE, *EXAMPLES, "material"]:
        if sha(tools / name) != stamp["binaries"][name]:
            raise ValueError(f"{name} changed")


def environment(root):
    import gmsh
    import scipy
    import numpy
    import matplotlib

    info = dict(
        python=sys.version,
        os=platform.system(),
        machine=platform.machine(),
        gmsh=gmsh.__version__,
        numpy=numpy.__version__,
        scipy=scipy.__version__,
        matplotlib=matplotlib.__version__,
    )
    sc = subprocess.check_output(["solidcraft-cli", "--version"], text=True).strip()
    info["solidcraft"] = sc
    package = list((Path(sys.prefix) / "conda-meta").glob("code-aster-*.json"))
    if len(package) != 1 or not (Path(sys.prefix) / "share/aster/profile.sh").is_file():
        raise ValueError("use the Python from the conda-forge Code_Aster installation")
    info["code_aster"] = read(package[0])["version"]
    if info["code_aster"] != "18.2.1" or info["gmsh"] != "4.15.2":
        raise ValueError(f"wrong FEM versions: {info}")
    dump(root / "environment.json", info)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fieldcraft", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument(
        "--tools", type=Path, help="reuse pinned output from build_tools.py"
    )
    parser.add_argument("--reserve-gib", type=float, default=100)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(exist_ok=False, parents=True)
    guard(root, args.reserve_gib)
    os.environ.update(
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        RAYON_NUM_THREADS="2",
        MPLBACKEND="Agg",
        MPLCONFIGDIR=str(root / "plot-cache"),
    )
    environment(root)
    command("test_mechanics.py")
    if args.tools:
        tools = args.tools.resolve()
    else:
        tools = root / "tools"
        command(
            "build_tools.py",
            args.fieldcraft.resolve(),
            tools,
            "--reserve-gib",
            args.reserve_gib,
            *(["--offline"] if args.offline else []),
        )
    tools_ready(tools)
    drawing = root / "drawings"
    run = root / "solves"
    output = root / "tables"
    guard(root, args.reserve_gib)
    command(
        "designs.py",
        drawing,
        tools / "replay_native_history",
        "--material",
        tools / "material",
        "--wide",
        tools / "wide_columns",
    )
    command(
        "run_all.py",
        tools / ENGINE,
        run,
        "--material",
        tools / "material",
        "--drawings",
        drawing,
        "--reserve-gib",
        args.reserve_gib,
    )
    command(
        "diagnostics.py", tools, root / "diagnostics", "--reserve-gib", args.reserve_gib
    )
    command("pack.py", drawing, run, root / "drawings.zip", "--engine", tools / ENGINE)
    command(
        "saved_studies.py",
        tools / ENGINE,
        root / "drawings.zip",
        root / "saved",
        "--reserve-gib",
        args.reserve_gib,
    )
    command("summarise.py", run, output)
    command("observations.py", run, output)
    numerical(root, drawing, tools, args.reserve_gib, run)
    command("plots.py", root, output, root / "stress", root / "figures")
    command("evidence.py", root, "--tools", tools)
    gates = read(root / "host/checks.json")
    print("Probe comparison (failures are retained)", gates)
    print("Replay complete", root)


if __name__ == "__main__":
    main()
