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
    parser.add_argument("--field", choices=("rational-q2", "native-isoparametric", "polynomial-q2-c0", "certified-polynomial-q2-c0"), default=None)
    parser.add_argument("--prepare-regular", default="prepare_regular_parents")
    parser.add_argument("--rust-polynomial", default=None,
                        help="Rust polynomial Q2 solver executable")
    parser.add_argument("--gismo", default="gismo_elasticity")
    parser.add_argument("--mfem", type=Path, help="path to the serial MFEM solve_nurbs executable")
    parser.add_argument("--mfem-adapter", type=Path, default=Path(__file__).resolve().parents[1]/"tools/mfem/common_job.py")
    parser.add_argument("--quadrature", choices=("auto", "tensor"),
                        help="certified-cell integration; default auto")
    parser.add_argument("--preparation", choices=("auto", "recipe", "immersed"), default="auto",
                        help="prefer a certified sweep, or require one specific unrefined Rust route")
    parser.add_argument("--auto-continuity", action=argparse.BooleanOptionalAction, help="select compatible sweep or physical splines for eligible automatic Rust jobs")
    parser.add_argument("--subdivisions", type=int, help="uniform pieces per certified cell axis, instead of --h-level")
    parser.add_argument("--h-level", type=int,
                        help="uniform exact h refinement for certified Rust Q2 C0")
    parser.add_argument("--stiffness", action="store_true", help="include diagnostic block CSR and nodal loads")
    parser.add_argument("--desktop", action="store_true", help="interactive certified Rust equilibrium target")
    parser.add_argument("--thb-levels", type=int, choices=range(1, 7),
                        help="geometry-driven local THB on transverse swept walls (physical C1 Rust profile)")
    parser.add_argument("--adaptive-thb", action="store_true",
                        help="place physical THB refinements from geometry and mechanical residuals")
    parser.add_argument("--thb-schedule", choices=("adaptive", "check-order", "predict"),
                        help="adaptive THB schedule: solve terminal grids once (default), repeat to check order, or predict from sweep curvature")
    parser.add_argument("--max-dofs", type=int, help="cap free displacement components in adaptive THB (default 90000)")
    args = parser.parse_args()
    if args.adaptive_thb:
        args.thb_levels = args.thb_levels or 5
        if args.max_dofs is None:
            args.max_dofs = 90000
        if args.max_dofs <= 0:
            parser.error("--max-dofs must be positive")
    elif args.thb_schedule is not None:
        parser.error("--thb-schedule requires --adaptive-thb")
    elif args.max_dofs is not None:
        parser.error("--max-dofs requires --adaptive-thb")
    model, job = [json.loads(p.read_bytes()) for p in (args.model, args.job)]
    if args.rust_polynomial is None:
        fitted = Path(__file__).resolve().parents[1] / "target/release/examples/solve_polynomial_native"
        args.rust_polynomial = fitted if fitted.is_file() else fitted.name
    sketch = model.get("family") == "sketch_layers_v2"
    if sketch and (args.engine != "rust" or args.field is not None or args.preparation == "immersed"):
        parser.error("a raw sketch requires the implicit Rust certified-sweep profile")
    native_default = args.field is None and args.engine == "rust" and model.get("schema") == "native_feature_v1"
    if args.field is None:
        args.field = "certified-polynomial-q2-c0" if native_default or sketch or args.desktop else "rational-q2"
    if args.auto_continuity is None:
        args.auto_continuity = args.desktop or native_default or sketch
    certified = args.field == "certified-polynomial-q2-c0"
    if args.thb_levels is not None and (
            not native_default or not args.auto_continuity or args.stiffness or args.quadrature == "tensor"
            or args.h_level is not None or args.subdivisions is not None
            or os.environ.get("SCT_PHYSICAL_GRID") == "off"):
        parser.error("THB refinement requires an implicit native Rust physical field with auto continuity, without uniform refinement or matrix export")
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
    if job["schema"] != "solidcraft_mechanical_job_v1":
        parser.error("this driver takes a v1 mechanical job")
    automatic = ((args.desktop or native_default or sketch) and args.auto_continuity and not h_level
                 and not args.stiffness and args.quadrature != "tensor" and args.subdivisions is None
                 and os.environ.get("SCT_PHYSICAL_GRID", "auto") != "off")
    if sketch:
        args.preparation = "recipe"
    if args.preparation != "auto" and (not automatic or args.thb_levels is not None):
        parser.error("explicit preparation needs the unrefined automatic Rust route")
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    commands = []
    def run(argv, optional=False, unavailable=None, *, physical=False):
        command = list(map(str, argv))
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        if physical:
            from physical_desktop import physical_environment
            try:
                env, choice = physical_environment(env)
                env["SCT_PREPARATION"] = args.preparation
            except ValueError as error:
                raise SystemExit(str(error)) from error
        proc = subprocess.run(command, capture_output=True, text=True, env=env)
        commands.append({"argv":command,"exit_code":proc.returncode,"stdout":proc.stdout,"stderr":proc.stderr})
        if physical:
            commands[-1]["linear_backend"] = choice
            commands[-1]["preparation"] = args.preparation
        (out/"commands.json").write_text(json.dumps(commands, indent=2))
        if unavailable is not None and proc.returncode == unavailable:
            return False
        if optional and proc.returncode == 2:
            return False
        if proc.returncode:
            raise SystemExit(proc.stderr or proc.stdout)
        return True
    if args.engine == "rust":
        reason = None
        def finish():
            if reason:
                path = out / "result.json"
                result = json.loads(path.read_bytes())
                result["physical_grid_unavailable"] = reason
                path.write_text(json.dumps(result, allow_nan=False))
        if automatic:
            driver = Path(__file__).resolve().with_name("physical_desktop.py")
            certifier = driver.parents[1] / "target/release/examples/physical-grid-cells"
            command = [sys.executable, driver, args.model, args.job, out, certifier]
            if args.thb_levels is not None:
                command.append(args.thb_levels)
            if args.adaptive_thb:
                command.append(args.max_dofs)
                if args.thb_schedule:
                    command.append(args.thb_schedule)
            if run(command, unavailable=3, physical=True):
                return
            reason = commands[-1]["stdout"].strip()
            if args.thb_levels is not None or args.preparation != "auto":
                raise SystemExit(reason)
            print(f"Fitted Q2 selected: {reason}", file=sys.stderr)
        worker = Path(__file__).resolve().parents[1] / "target/release/rail-worker"
        if (args.desktop and args.auto_continuity and not h_level and not args.stiffness
                and args.quadrature != "tensor" and worker.is_file()
                and os.environ.get("SCT_DESKTOP_RAILS", "auto") != "off"
                and "body" in model and args.model.name == "feature.json"
                and args.job.resolve() == args.model.resolve().with_name("job.json")):
            driver = Path(__file__).resolve().parent / "experiments/desktop_rails.py"
            if run([sys.executable, driver, args.model.resolve().parent, out.resolve(), worker], optional=True):
                return finish()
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
        return finish()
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
