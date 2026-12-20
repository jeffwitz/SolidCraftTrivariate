"""Read the frozen fitted C5-P field on its own J3-R geometry. No solve."""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import zipfile
from tempfile import TemporaryDirectory

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

from compare import HEX_SHA, data
from jumps import recover
from maps import constitutive, LAM, MU
from native_fieldcraft_archive import export_archive
from fieldcraft_iga_bridge import run as invoke
from native_result_view import write_grid
from readout import sample, vm
from space import DATA, ROOT, load

RESULTS = ROOT / "docs/results/recipe-turn-thb"
FIELD = "820e6e81479b606f65c1c3889b32220446a62e2edd738b941a2fbe3be5a51e01"
SUMMARY = "33d24c67c4d1c041ace6cf2fc4e3ed448743d684de856eff207b27bf26545bcb"
STRESS = "8f4135755290b0b6416f9ced7f0baff11a02d85b81cfbc617193de92831bcf47"


def checked_field():
    from turn_audit import probes

    if not __debug__:
        raise ValueError("enable assertions for the J3-R mesh audit")
    if data(DATA / "report.json")["after"]["sha256"] != HEX_SHA:
        raise ValueError("unexpected geometry")
    for key, digest in [
        ("Tq6.npz", FIELD),
        ("Tq6.json", SUMMARY),
        ("stresses.npz", STRESS),
    ]:
        if sha256((RESULTS / key).read_bytes()).hexdigest() != digest:
            raise ValueError("wrong frozen field: " + key)
    mesh = load()
    field = recover(mesh, RESULTS / "Tq6.npz")
    report = data(RESULTS / "Tq6.json")
    assert field.space.nfree == report["free"] and not np.any(
        field.u[~field.space.free]
    )
    points, _ = probes(mesh, RESULTS)
    actual = sample(field, *points)
    with np.load(RESULTS / "stresses.npz") as frozen:
        np.testing.assert_allclose(actual, frozen["Tq6"], atol=1e-7, rtol=0)
    print("Verified fitted C5-P, all eight profiles.", flush=True)
    return field, report


@lru_cache(None)
def lattice(n, face=None):
    """One display hex per field span, or a separate physical skin."""
    dim = 3 if face is None else 2

    def array(t):
        x = np.stack(np.meshgrid(*([t] * dim), indexing="ij"), axis=-1).reshape(-1, dim)
        if face is not None:
            x = np.insert(x, face[0], float(face[1]), axis=1)
        return x

    x = array(np.arange(n + 1) / n)
    centers = array((np.arange(n) + 0.5) / n)
    ids = np.arange(len(x)).reshape((n + 1,) * dim)
    quad = [(0, 0), (1, 0), (1, 1), (0, 1)]
    if face is None:
        offsets = [(i, j, k) for k in (0, 1) for i, j in quad]
    else:
        offsets = quad if face[1] != face[0] % 2 else quad[::-1]
    cells = np.stack(
        [ids[tuple(slice(k, k + n) for k in o)].ravel() for o in offsets], axis=1
    )
    return x, centers, cells


def fields(grad, lame):
    stress = constitutive(grad, lame)
    return dict(
        strain=(grad + grad.swapaxes(-1, -2)) / 2,
        stress_mpa=stress,
        von_mises_mpa=vm(stress),
    )


def values(y, u, g, npnt, index, level, lame=(LAM, MU)):
    if not all(np.isfinite(a).all() for a in (y, u, g)):
        raise ValueError("nonfinite display sample")
    points = {"point_" + k: v for k, v in fields(g[:npnt], lame).items()}
    points.update(
        displacement_mm=u[:npnt], displacement_norm_mm=np.linalg.norm(u[:npnt], axis=-1)
    )
    cells = fields(g[npnt:], lame)
    cells.update(
        macro_id=np.full(len(y) - npnt, index), thb_level=np.full(len(y) - npnt, level)
    )
    return points, cells


def grid(field, skin=False):
    mesh = field.space.mesh
    xyz, conn, pd, cd = [], [], [], []
    start = 0
    for e, level in enumerate(field.space.levels):
        for face in mesh.tags[e] if skin else [None]:
            x, mid, local = lattice(4 if skin else 2 ** int(level), face)
            y, j, u, g = field.evaluate(e, np.vstack([x, mid]))
            if not np.all(np.linalg.det(j) > 0):
                raise ValueError("invalid display sample on curved map")
            points, cells = values(y, u, g, len(x), e, level, field.lame)
            pd.append(points)
            cd.append(cells)
            xyz.append(y[: len(x)])
            conn.append(local + start)
            start += len(x)
    block = vtk.vtkUnstructuredGrid()
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(np.vstack(xyz), deep=True))
    block.SetPoints(pts)
    ids = np.vstack(conn)
    rows = vtk.vtkCellArray()
    rows.SetData(
        numpy_to_vtkIdTypeArray(
            np.arange(len(ids) + 1, dtype=np.int64) * ids.shape[1], deep=True
        ),
        numpy_to_vtkIdTypeArray(ids.ravel().astype(np.int64), deep=True),
    )
    block.SetCells(vtk.VTK_QUAD if skin else vtk.VTK_HEXAHEDRON, rows)
    for output, chunks in [(block.GetPointData(), pd), (block.GetCellData(), cd)]:
        for name in chunks[0]:
            raw = np.concatenate([d[name] for d in chunks])
            arr = numpy_to_vtk(raw.reshape(len(raw), -1).astype(float), deep=True)
            arr.SetName(name)
            output.AddArray(arr)
    block.GetPointData().SetActiveVectors("displacement_mm")
    block.GetPointData().SetActiveScalars("point_von_mises_mpa")
    block.GetCellData().SetActiveScalars("von_mises_mpa")
    return block


def stress_copy(cli, archive, provenance):
    """Explicit request only. Never change the native editor's conservative default."""
    view = dict(
        field="point_von_mises_mpa",
        association="point",
        displacement="displacement_mm",
        scale=1.0,
        show=True,
    )
    with TemporaryDirectory(dir=archive.parent) as tmp:
        out = Path(tmp) / "view.fieldcraft"

        def execute(commands):
            plan = Path(tmp) / "commands.json"
            plan.write_text(json.dumps(commands))
            return json.loads(invoke([str(cli), "run", str(plan), "--results"]))

        def opened(path):
            return dict(command="file.open", params=dict(path=str(path)))

        execute(
            [
                opened(archive),
                dict(command="results.external.view", params=view),
                dict(command="file.save", params=dict(path=str(out))),
            ]
        )
        receipt = dict(
            provenance, display="Raw one-sided von Mises, not a validated maximum"
        )
        with zipfile.ZipFile(out, "a") as z:
            z.comment = json.dumps(receipt, sort_keys=True, allow_nan=False).encode()
        _, info = execute(
            [opened(out), dict(command="results.external.view", params={})]
        )
        if not all(info["view"].get(k) == v for k, v in view.items()):
            raise ValueError("FieldCraft did not preserve the requested stress view")
        out.replace(archive.with_name(archive.stem + "-VM.fieldcraft"))


def run(folder, cli, skin, stress):
    field, report = checked_field()
    folder.mkdir(parents=True, exist_ok=True)
    name = "C5-P-IGA-L3-" + ("skin" if skin else "volume")
    path = folder / (name + ".vtu")
    block = grid(field, skin)
    assert block.GetNumberOfCells() == (2736 * 16 if skin else report["spans"])
    print(name, block.GetNumberOfPoints(), block.GetNumberOfCells(), flush=True)
    write_grid(block, path)
    # This is a digest of the archived research problem definition. No
    # desktop feature ID, mechanical job or analysis grid is substituted.
    problem = dict(
        case="C5-P",
        geometry_sha256=HEX_SHA,
        material=dict(young_mpa=70000, poisson=0.33),
        clamp="base",
        traction_mpa=dict(top=[0, 0, -1]),
        space="fitted affine-corrected THB",
        level=3,
        order=6,
        summary_sha256=SUMMARY,
    )
    job = folder / (name + ".problem.json")
    job.write_text(json.dumps(problem, indent=2, sort_keys=True) + "\n")
    # The receipt refers to the research mesh and solve, never to a desktop
    # feature revision. Keep a direct link to the original coefficient file.
    provenance = dict(
        engine="Fitted J3-R THB, archived C5-P q6",
        field="quadratic THB with affine lift",
        uuid="J3-R",
        revision="sha256:" + FIELD,
        study_id=name,
        body_digest="sha256:" + HEX_SHA,
        job_sha256=sha256(job.read_bytes()).hexdigest(),
        energy_n_mm=report["energy"],
        reactions_n=report["reaction"],
        free_dofs=report["free"],
        relative_residual=report["residual"],
        continuity="C0 macro traces",
    )
    if cli:
        archive = folder / (name + ".fieldcraft")
        export_archive(path, provenance, cli, archive)
        with zipfile.ZipFile(archive) as project:
            meta = json.loads(project.comment)
            assert all(meta[k] == v for k, v in provenance.items())
        if stress:
            stress_copy(cli, archive, meta)
    return path


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--cli", type=Path)
    p.add_argument("--skin", action="store_true")
    p.add_argument(
        "--stress",
        action="store_true",
        help="additional raw VM view; peak stresses are not qualified",
    )
    args = p.parse_args()
    if args.stress and not args.cli:
        p.error("--stress requires --cli")
    run(args.folder.resolve(), args.cli, args.skin, args.stress)
