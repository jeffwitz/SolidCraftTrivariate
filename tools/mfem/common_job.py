"""Run MFEM on a certified SolidCraft Q2 analysis view and resolved job."""
import argparse
import json
import math
import subprocess
from pathlib import Path

from export_mesh import export


def prepare(job, resolved, boundary):
    if job["schema"] != "solidcraft_mechanical_job_v1" or job["formulation"] != "displacement":
        raise ValueError("expected a displacement mechanical job v1")
    if set(job) - {"schema", "material", "formulation", "order", "plan", "loads", "supports"}:
        raise ValueError("unsupported mechanical job field")
    E, nu = [job["material"][key] for key in ("young_mpa", "poisson")]
    q = job["order"]
    if not (math.isfinite(E) and E > 0 and -1 < nu < .5 and type(q) is int and 2 <= q <= 32):
        raise ValueError("invalid material or Gauss points per direction")
    attributes = {(f["patch"], f["side"]): f["attribute"] for f in boundary}
    def attribute(f):
        return attributes[(f["patch"], f["side"])]
    supports = [(attribute(f), d) for f in resolved["supports"] for d in f["components"]]
    loads = [(attribute(f), f["vector_mpa"]) for f in resolved["loads"]]
    if not supports or any(type(d) is not int or d not in range(3) for _, d in supports):
        raise ValueError("missing or invalid component support")
    if not loads or any(len(v)!=3 or not all(map(math.isfinite, v)) for _, v in loads):
        raise ValueError("missing or invalid traction")
    lines = [f"{E} {nu} {q} {len(supports)} {len(loads)}",
             *(f"{a} {d}" for a, d in supports),
             *(" ".join(map(str, (a, *v))) for a, v in loads)]
    return "\n".join(lines)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("manifest", "job", "resolved-job", "solver", "output-dir"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    mesh, boundary = export(json.loads(args.manifest.read_text()))
    params = prepare(json.loads(args.job.read_text()), json.loads(args.resolved_job.read_text()), boundary)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    def write(name, value):
        path = args.output_dir / name
        path.write_text(value)
        return path
    geometry = write("geometry.mesh", mesh)
    write("boundary-attributes.json", json.dumps(boundary, indent=2)+"\n")
    parameters = write("parameters.txt", params)
    output = args.output_dir / "result.json"
    import tempfile
    with tempfile.TemporaryDirectory(dir=args.output_dir) as scratch:
        candidate = Path(scratch) / output.name
        subprocess.run([args.solver.resolve(), geometry, parameters, candidate], check=True)
        candidate.replace(output)


if __name__ == "__main__":
    main()
