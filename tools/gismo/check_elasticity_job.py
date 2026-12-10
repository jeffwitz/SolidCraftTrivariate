#!/usr/bin/env python3
"""Exercise the optional G+Smo job solver against exact uniaxial extension."""

import argparse
import itertools
import json
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile
import xml.etree.ElementTree as ET


def write_json(path, value):
    path.write_text(json.dumps(value))


def side(patch, axis, upper):
    return {
        "gismo_id": patch,
        "axis": axis,
        "upper": bool(upper),
        "domain": [[[0, 1], [1, 1]]] * 2,
    }


def witness(path, case, field="rational-q2"):
    rng = random.Random(13829 + case)
    lengths = [rng.randrange(4, 20) * 2.0 ** (case % 4) for _ in range(3)]
    origin = [rng.randint(-90, 90) for _ in range(3)]
    axes = [(d + case) % 3 for d in range(3)]
    E, nu = rng.uniform(4e4, 25e4), rng.uniform(0.13, 0.39)
    load = rng.uniform(-8, -2) if case % 2 else rng.uniform(2, 8)
    q = 6
    traction = [0.0] * 3
    traction[axes[0]] = load
    root = ET.Element("xml")
    controls = []
    external, supports, loads = [], [], []
    for patch in range(2):
        geom = ET.SubElement(root, "Geometry", type="TensorNurbs3", id=str(patch))
        nurbs = ET.SubElement(geom, "Basis", type="TensorNurbsBasis3")
        basis = ET.SubElement(nurbs, "Basis", type="TensorBSplineBasis3")
        native = field != "rational-q2"
        field_nodes, geom_nodes = [], []
        for a in range(3):
            degree = 4 if native and a == 0 else 2
            knots = (
                [0.0] * (degree + 1)
                + ([0.375] * degree if native and a == 0 else [])
                + [1.0] * (degree + 1)
            )
            geom_nodes.append(
                [
                    sum(knots[i + 1 : i + degree + 1]) / degree
                    for i in range(len(knots) - degree - 1)
                ]
            )
            field_nodes.append(
                [0.0, 0.1875, 0.375, 0.6875, 1.0]
                if field == "polynomial-q2-c0" and a == 0
                else geom_nodes[-1]
            )
            b = ET.SubElement(basis, "Basis", type="BSplineBasis", index=str(a))
            ET.SubElement(b, "KnotVector", degree=str(degree)).text = " ".join(
                map(str, knots)
            )
        weights, coords = [], []

        def physical(i, j, k):
            t = [i, j, k] if patch == 0 else [i, k, 1 - j]
            t[0] = (patch + t[0]) / 2
            pt = origin.copy()
            for a in range(3):
                pt[axes[a]] += lengths[a] * t[a]
            return pt, t

        for k, j, i in itertools.product(*reversed(geom_nodes)):
            pt, t = physical(i, j, k)
            # A nonconstant rational reparametrization. The second parent
            # uses a different homogeneous gauge on its common trace.
            weights.append(
                str(
                    (1 + patch)
                    * (
                        1
                        + (0.0 if field == "polynomial-q2-c0" else 0.04)
                        * t[1]
                        * (1 - t[1])
                    )
                )
            )
            coords.append(" ".join(map(str, pt)))
        controls.append([physical(*p)[0] for p in itertools.product(*field_nodes)])
        ET.SubElement(nurbs, "weights").text = " ".join(weights)
        ET.SubElement(geom, "coefs", geoDim="3").text = "\n".join(coords)
        for a, end in itertools.product(range(3), range(2)):
            if (a, end) == (0, 1 - patch):
                continue
            external.append(side(patch, a, end))
            if a == 0 and end == 1:
                loads.append({"patch": patch, "side": "u1", "vector_mpa": traction})
            for direction, (ia, ie) in enumerate(
                [(0, 0), (1, 0), (2, 0)] if patch == 0 else [(0, 0), (2, 0), (1, 1)]
            ):
                if (a, end) == (ia, ie):
                    supports.append(
                        {
                            "patch": patch,
                            "side": "uvw"[a] + str(end),
                            "components": [axes[direction]],
                        }
                    )
    ET.ElementTree(root).write(path / "geometry.xml")
    interface = {
        "first": side(0, 0, 1),
        "second": side(1, 0, 0),
        "orientation": {"swap": True, "flip_first": False, "flip_second": True},
    }
    write_json(
        path / "boundary-map.json",
        {"external_sides": external, "interfaces": [interface]},
    )
    for r in supports + loads:
        r["feature"] = "external/" + str(r["patch"]) + "/" + r["side"]
    write_json(path / "resolved-job.json", {"supports": supports, "loads": loads})
    job = {
        "schema": "solidcraft_mechanical_job_v1",
        "material": {"young_mpa": E, "poisson": nu},
        "formulation": "displacement",
        "order": q,
        "supports": [
            {"select": {"feature": r["feature"]}, "components": r["components"]}
            for r in supports
        ],
        "loads": [
            {"select": {"feature": r["feature"]}, "vector_mpa": traction} for r in loads
        ],
    }
    write_json(path / "job.json", job)
    energy = math.prod(lengths) * load**2 / (2 * E)
    coeff = [
        [
            [
                ((1 if a == axes[0] else -nu) * load / E) * (p[a] - origin[a])
                for a in range(3)
            ]
            for p in patch
        ]
        for patch in controls
    ]
    return energy, coeff


def invoke(exe, path, *extra):
    return subprocess.run(
        [
            exe,
            "--bundle",
            str(path),
            "--job",
            str(path / "job.json"),
            "--output",
            str(path / "result.json"),
            *extra,
        ],
        capture_output=True,
        text=True,
        env={**os.environ, "OMP_NUM_THREADS": "1"},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--cases", type=int, default=50)
    parser.add_argument(
        "--field",
        choices=("rational-q2", "native-isoparametric", "polynomial-q2-c0"),
        default="rational-q2",
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        for case in range(args.cases):
            (path / "result.json").unlink(missing_ok=True)
            energy, coefficients = witness(path, case, args.field)
            run = invoke(args.executable.resolve(), path, "--field", args.field)
            if run.returncode:
                raise RuntimeError(f"case {case}: {run.stderr}")
            r = json.loads((path / "result.json").read_text())
            error = abs(r["strain_energy_n_mm"] / energy - 1)
            assert error < 1e-8, (case, "energy", error)
            max_error = max(
                abs(a - b)
                for patch, ref in zip(r["patch_displacements_mm"], coefficients)
                for point, p in zip(patch, ref)
                for a, b in zip(point, p)
            )
            scale = max(abs(x) for patch in coefficients for p in patch for x in p)
            assert max_error / scale < 1e-8, (case, "coefficients", max_error / scale)
            expected = sum(len(patch) for patch in coefficients) - 9
            assert r["scalar_dofs"] == expected
        bm = json.loads((path / "boundary-map.json").read_text())
        bm["interfaces"][0]["first"]["domain"][0][1] = [1, 2]
        write_json(path / "boundary-map.json", bm)
        failure = invoke(
            args.executable.resolve(), path, "--validate", "--field", args.field
        )
        assert failure.returncode and "partial interface" in failure.stderr, (
            failure.stderr
        )
        # Refusals must leave a previously published output untouched.
        original = (path / "result.json").read_bytes()
        witness(path, 0)
        topo = json.loads((path / "boundary-map.json").read_text())
        topo["external_sides"].pop()
        write_json(path / "boundary-map.json", topo)
        failure = invoke(
            args.executable.resolve(), path, "--validate", "--field", args.field
        )
        assert failure.returncode and "incomplete multipatch" in failure.stderr, (
            failure.stderr
        )
        witness(path, 0)
        geo = ET.parse(path / "geometry.xml")
        weights = geo.findall("Geometry")[1].find("Basis/weights")
        values = weights.text.split()
        values[0] = str(1.1 * float(values[0]))
        weights.text = " ".join(values)
        geo.write(path / "geometry.xml")
        failure = invoke(
            args.executable.resolve(), path, "--validate", "--field", args.field
        )
        assert failure.returncode and "trace spaces differ" in failure.stderr, (
            failure.stderr
        )
        assert (path / "result.json").read_bytes() == original
    print(
        f"{args.cases} rational two-parent problems passed; partial, incomplete, and incompatible interfaces refused"
    )


if __name__ == "__main__":
    main()
