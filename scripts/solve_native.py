#!/usr/bin/env python3
"""Run native mechanics, or prepare a complete-side native body for external analysis."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from native_analysis.resolve_job import resolve


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--job", type=Path, required=True)
    parser.add_argument("--engine", choices=("rust","gismo"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cli", default="solidcraft-trivariate")
    parser.add_argument("--gismo", default="gismo_elasticity")
    args = parser.parse_args()
    model, job = [json.loads(p.read_bytes()) for p in (args.model, args.job)]
    if job["schema"] != "solidcraft_mechanical_job_v1":
        parser.error("this driver takes a v1 mechanical job")
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    commands = []
    def run(argv):
        command = list(map(str, argv))
        proc = subprocess.run(command, capture_output=True, text=True)
        commands.append({"argv":command,"exit_code":proc.returncode,"stdout":proc.stdout,"stderr":proc.stderr})
        (out/"commands.json").write_text(json.dumps(commands, indent=2))
        if proc.returncode:
            raise SystemExit(proc.stderr or proc.stdout)
    if args.engine == "rust":
        run([args.cli, "solve-job", args.model, args.job, out/"result.json"])
        return
    if job["formulation"] != "displacement" or job["plan"]["steps"]:
        parser.error("this external path requires displacement elasticity on the unrefined input")
    if model["schema"] != "native_nurbs_body_v1":
        parser.error("direct external export takes a persistent NURBS body")
    outputs = [out/name for name in ("geometry.xml","geometry-map.json","boundary-map.json","export-audit.json")]
    run([args.cli,"export-gismo",args.model,"native-parents",*outputs])
    geometry, boundary = [json.loads(p.read_bytes()) for p in outputs[1:3]]
    resolved = resolve(model,geometry,boundary,job)
    resolved["job_sha256"] = hashlib.sha256(args.job.read_bytes()).hexdigest()
    (out/"resolved-job.json").write_text(json.dumps(resolved, indent=2))
    run([args.gismo,"--bundle",out,"--job",args.job,"--output",out/"result.json"])


if __name__ == "__main__":
    main()
