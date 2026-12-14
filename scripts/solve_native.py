#!/usr/bin/env python3
"""Run native mechanics, or prepare a complete-side native body for external analysis."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from native_analysis.resolve_job import resolve


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--job", type=Path, required=True)
    parser.add_argument("--engine", choices=("rust","gismo","mfem"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cli", default="solidcraft-trivariate")
    parser.add_argument("--prepare-q2", default="prepare_q2_body")
    parser.add_argument("--field", choices=("rational-q2", "native-isoparametric", "polynomial-q2-c0", "certified-polynomial-q2-c0"), default="rational-q2")
    parser.add_argument("--prepare-regular", default="prepare_regular_parents")
    parser.add_argument("--rust-polynomial", default="solve_polynomial_native",
                        help="Rust polynomial Q2 solver executable")
    parser.add_argument("--gismo", default="gismo_elasticity")
    parser.add_argument("--mfem", type=Path, help="path to the serial MFEM solve_nurbs executable")
    parser.add_argument("--mfem-adapter", type=Path, default=Path(__file__).resolve().parents[1]/"tools/mfem/common_job.py")
    parser.add_argument("--quadrature", choices=("auto", "tensor"),
                        help="certified-cell integration; default auto")
    parser.add_argument("--auto-continuity", action=argparse.BooleanOptionalAction, help="match certified Q2 gradients on compatible Rust faces (default for --desktop)")
    parser.add_argument("--subdivisions", type=int, help="uniform pieces per certified cell axis, instead of --h-level")
    parser.add_argument("--h-level", type=int,
                        help="uniform exact h refinement for certified Rust Q2 C0")
    parser.add_argument("--stiffness", action="store_true", help="include diagnostic block CSR and nodal loads")
    parser.add_argument("--desktop", action="store_true", help="interactive certified Rust equilibrium target")
    args = parser.parse_args()
    if args.auto_continuity is None:
        args.auto_continuity = args.desktop
    certified = args.field == "certified-polynomial-q2-c0"
    if args.subdivisions is not None and (not certified or args.h_level is not None or args.subdivisions < 1):
        parser.error("positive --subdivisions requires certified polynomial Rust and excludes --h-level")
    if args.desktop and (not certified or args.subdivisions is not None):
        parser.error("--desktop requires certified uniform Rust")
    if args.auto_continuity and not certified:
        parser.error("automatic continuity requires the certified Rust polynomial profile")
    if certified and args.engine != "rust":
        parser.error("the certified singular-map profile requires Rust")
    h_level = 0 if args.h_level is None else args.h_level
    if h_level < 0:
        parser.error("h level must be nonnegative")
    if (args.quadrature or args.stiffness or args.h_level is not None) and not certified:
        parser.error("quadrature, h refinement and stiffness require the certified polynomial profile")
    if args.engine == "mfem" and (not args.mfem or not args.mfem_adapter.is_file()):
        parser.error("MFEM requires its optional adapter and --mfem executable")
    if args.field == "native-isoparametric" and args.engine != "gismo":
        parser.error("this field selection requires G+Smo")
    model, job = [json.loads(p.read_bytes()) for p in (args.model, args.job)]
    if job["schema"] != "solidcraft_mechanical_job_v1":
        parser.error("this driver takes a v1 mechanical job")
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    commands = []
    def run(argv, optional=False):
        command = list(map(str, argv))
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        proc = subprocess.run(command, capture_output=True, text=True, env=env)
        commands.append({"argv":command,"exit_code":proc.returncode,"stdout":proc.stdout,"stderr":proc.stderr})
        (out/"commands.json").write_text(json.dumps(commands, indent=2))
        if optional and proc.returncode == 2:
            return False
        if proc.returncode:
            raise SystemExit(proc.stderr or proc.stdout)
        return True
    if args.engine == "rust":
        worker = Path(__file__).resolve().parents[1] / "target/release/rail-worker"
        if (args.desktop and args.auto_continuity and not h_level and not args.stiffness
                and args.quadrature != "tensor" and worker.is_file()
                and os.environ.get("SCT_DESKTOP_RAILS", "auto") != "off"
                and "body" in model and args.model.name == "feature.json"
                and args.job.resolve() == args.model.resolve().with_name("job.json")):
            driver = Path(__file__).resolve().parent / "experiments/desktop_rails.py"
            if run([sys.executable, driver, args.model.resolve().parent, out.resolve(), worker], optional=True):
                return
        executable = [args.rust_polynomial] if certified or args.field == "polynomial-q2-c0" else [args.cli, "solve-job"]
        options = ["--certified", args.quadrature or "auto"] if certified else []
        if args.subdivisions is not None:
            options.extend(["--subdivisions", str(args.subdivisions)])
        elif certified:
            options.extend(["--h-level", str(h_level)])
        if args.auto_continuity:
            options.append("--auto-continuity")
        if args.desktop:
            options.append("--desktop")
        if args.stiffness:
            options.append("--stiffness")
        run([*executable, args.model, args.job, out/"result.json", *options])
        return
    if job["formulation"] != "displacement" or job["plan"]["steps"]:
        parser.error("this external path requires displacement elasticity on the unrefined input")
    prepared = out/"analysis-body.json"
    run([args.prepare_q2 if args.field == "rational-q2" else args.prepare_regular,args.model,prepared])
    model = json.loads(prepared.read_bytes())
    outputs = [out/name for name in ("geometry.xml","geometry-map.json","boundary-map.json","export-audit.json")]
    run([args.cli,"export-gismo",prepared,"native-parents",*outputs])
    geometry, boundary = [json.loads(p.read_bytes()) for p in outputs[1:3]]
    resolved = resolve(model,geometry,boundary,job)
    resolved["job_sha256"] = hashlib.sha256(args.job.read_bytes()).hexdigest()
    (out/"resolved-job.json").write_text(json.dumps(resolved, indent=2))
    if args.engine == "mfem":
        source = "--polynomial-q2-body" if args.field == "polynomial-q2-c0" else "--native-body"
        run([sys.executable,args.mfem_adapter,source,prepared,
             "--geometry-map",outputs[1],"--resolved-job",out/"resolved-job.json",
             "--job",args.job,"--solver",args.mfem,"--output-dir",out])
        return
    run([args.gismo,"--bundle",out,"--job",args.job,"--output",out/"result.json",
         *(["--field",args.field] if args.field != "rational-q2" else [])])


if __name__ == "__main__":
    main()
