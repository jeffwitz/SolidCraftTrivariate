"""Run MFEM on a certified SolidCraft Q2 analysis view and resolved job."""

import argparse
import json
import math
import subprocess
import tempfile
from pathlib import Path

from export_mesh import export
from native_cells import as_manifest
from native_geometry import build_mesh
from supports import verify_supports


def prepare(job, resolved, boundary):
    if (
        job["schema"] != "solidcraft_mechanical_job_v1"
        or job["formulation"] != "displacement"
    ):
        raise ValueError("expected a displacement mechanical job v1")
    if set(job) - {
        "schema",
        "material",
        "formulation",
        "order",
        "plan",
        "loads",
        "supports",
    }:
        raise ValueError("unsupported mechanical job field")
    E, nu = [job["material"][key] for key in ("young_mpa", "poisson")]
    q = job["order"]
    if not (
        math.isfinite(E) and E > 0 and -1 < nu < 0.5 and type(q) is int and 2 <= q <= 32
    ):
        raise ValueError("invalid material or Gauss points per direction")
    attributes = {(f["patch"], f["side"]): f["attribute"] for f in boundary}

    def attribute(f):
        return attributes[(f["patch"], f["side"])]

    supports = [
        (attribute(f), d) for f in resolved["supports"] for d in f["components"]
    ]
    loads = [(attribute(f), f["vector_mpa"]) for f in resolved["loads"]]
    if not supports or any(
        type(d) is not int or d not in range(3) for _, d in supports
    ):
        raise ValueError("missing or invalid component support")
    if not loads or any(
        len(v) != 3 or not all(map(math.isfinite, v)) for _, v in loads
    ):
        raise ValueError("missing or invalid traction")
    lines = [
        f"{E} {nu} {q} {len(supports)} {len(loads)}",
        *(f"{a} {d}" for a, d in supports),
        *(" ".join(map(str, (a, *v))) for a, v in loads),
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--manifest", type=Path)
    source.add_argument("--native-body", type=Path)
    source.add_argument(
        "--polynomial-q2-body",
        type=Path,
        help="Audited full-side native geometry with a separate polynomial Q2 displacement per span",
    )
    parser.add_argument("--geometry-map", type=Path)
    for key in ("job", "resolved-job", "solver", "output-dir"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    native = args.native_body or args.polynomial_q2_body
    if native and not args.geometry_map:
        parser.error("native body requires its --geometry-map")
    resolved = json.loads(args.resolved_job.read_text())
    if native:
        body = json.loads(native.read_text())
        geometry_map = json.loads(args.geometry_map.read_text())
    if args.polynomial_q2_body:
        mesh, boundary = build_mesh(body, geometry_map, resolved)
    else:
        manifest = (
            as_manifest(body, geometry_map)
            if native
            else json.loads(args.manifest.read_text())
        )
        mesh, boundary = export(manifest)
        verify_supports(manifest, resolved)
    params = prepare(json.loads(args.job.read_text()), resolved, boundary)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    def write(name, value):
        path = args.output_dir / name
        path.write_text(value)
        return path

    geometry = write("geometry.mesh", mesh)
    write("boundary-attributes.json", json.dumps(boundary, indent=2) + "\n")
    parameters = write("parameters.txt", params)
    output = args.output_dir / "result.json"
    with tempfile.TemporaryDirectory(dir=args.output_dir) as scratch:
        candidate = Path(scratch) / output.name
        subprocess.run(
            [
                args.solver.resolve(),
                geometry,
                parameters,
                candidate,
                *(["--polynomial-q2"] if args.polynomial_q2_body else []),
            ],
            check=True,
        )
        candidate.replace(output)


if __name__ == "__main__":
    main()
