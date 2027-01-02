"""Independent quadratic tetrahedral reference: Gmsh mesh of the exported STEP file, solved by Code_Aster.

usage: python code_aster_case.py CASE.json PART.step WORKDIR --receipt surfaces.json (Python of an environment with code-aster and gmsh)
"""

import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import gmsh
from ledger import guard, levels, TET, LIMIT, read, sha
from step_check import agrees, parse_aster_version, signatures, surface_groups

PROFILE = Path(sys.prefix) / "share/aster/profile.sh"
COMM = """import json
from code_aster.Commands import *
from code_aster import CA
CA.init()
case = json.load(open({case!r})); area = json.load(open({area!r}))
MA = LIRE_MAILLAGE(FORMAT='ASTER', UNITE=20)
MA = MODI_MAILLAGE(reuse=MA, MAILLAGE=MA, ORIE_PEAU=_F(GROUP_MA_PEAU=tuple(case['sets'])))
MO = AFFE_MODELE(MAILLAGE=MA, AFFE=_F(GROUP_MA=('PART',) + tuple(case['sets']), PHENOMENE='MECANIQUE', MODELISATION='3D'))
ST = DEFI_MATERIAU(ELAS=_F(E=case['young'], NU=case['poisson']))
CM = AFFE_MATERIAU(MAILLAGE=MA, AFFE=_F(TOUT='OUI', MATER=ST))
out = []
for step in case['steps']:
    fix = [_F(GROUP_MA=s['set'], **{{k: float(v) for k, v in zip(('DX', 'DY', 'DZ'), s['values']) if v is not None}}) for s in step['supports']]
    args = dict(MODELE=MO, DDL_IMPO=fix)
    p = [_F(GROUP_MA=l['set'], PRES=l['pressure']) for l in step['loads'] if 'pressure' in l]
    f = [_F(GROUP_MA=l['set'], FX=l['force'][0]/area[l['set']], FY=l['force'][1]/area[l['set']], FZ=l['force'][2]/area[l['set']]) for l in step['loads'] if 'force' in l]
    if p: args['PRES_REP'] = p
    if f: args['FORCE_FACE'] = f
    CH = AFFE_CHAR_MECA(**args)
    RE = MECA_STATIQUE(MODELE=MO, CHAM_MATER=CM, EXCIT=_F(CHARGE=CH), SOLVEUR=_F(METHODE='MUMPS', GESTION_MEMOIRE='AUTO'))
    RE = CALC_CHAMP(reuse=RE, RESULTAT=RE, CONTRAINTE=('SIEF_ELGA', 'SIGM_NOEU'), CRITERES='SIEQ_NOEU')
    EN = POST_ELEM(RESULTAT=RE, ENER_POT=_F(TOUT='OUI'))
    pts = []
    for i in range(len(case['points'])):
        row = {{'at':case['points'][i]}}
        for name, cham, cmp in (('displacement', 'DEPL', ('DX', 'DY', 'DZ')), ('stress', 'SIGM_NOEU', ('SIXX', 'SIYY', 'SIZZ', 'SIXY', 'SIXZ', 'SIYZ'))):
            T = POST_RELEVE_T(ACTION=_F(OPERATION='EXTRACTION', INTITULE='P', RESULTAT=RE, NOM_CHAM=cham, GROUP_NO='P%d' % i, NOM_CMP=cmp)).EXTR_TABLE().values()
            row[name] = [T[c][0] for c in cmp]
        pts.append(row)
    U = RE.getField('DEPL', 1).toSimpleFieldOnNodes().getValues()[0]
    out.append(dict(step=step['name'], energy=EN.EXTR_TABLE().values()['TOTALE'][0], umax=float((U[:, :3]**2).sum(axis=1).max()**.5), points=pts))
json.dump(out, open({out!r}, 'w'))
CA.close()
"""


def names(step):
    """Face names in the order of the closed shell."""
    t = Path(step).read_text()
    face = dict(re.findall(r"#(\d+)\s*=\s*ADVANCED_FACE\s*\(\s*'((?:[^']|'')*)'", t))
    shell = re.search(
        r"(?:CLOSED|OPEN)_SHELL\s*\(\s*'[^']*'\s*,\s*\(([^)]*)\)", t
    ).group(1)
    return [face[i] for i in re.findall(r"#(\d+)", shell)]


def sharp(g, supports, owner):
    """Curves around the supports and concave edges: the places that the spline grids refine as well."""
    keep = []
    vol = g.getEntities(3)[0][1]
    box = g.getBoundingBox(-1, -1)
    eps = 1e-4 * max(box[i + 3] - box[i] for i in range(3))
    for _, c in g.getEntities(1):
        near = [int(t) for t in g.getAdjacencies(1, c)[0]]
        if any(owner[t] in supports for t in near):
            keep.append(c)
            continue
        if len(near) != 2:
            continue
        a, b = g.getParametrizationBounds(1, c)
        x = g.getValue(1, c, [(a[0] + b[0]) / 2])
        n = []
        for t in near:
            v = g.getNormal(t, g.getParametrization(2, t, x))
            n.append(list(v))
        if abs(sum(n[0][i] * n[1][i] for i in range(3))) > 0.98:
            continue
        # material fills three of the four sectors of a concave edge
        inside = [
            [
                g.isInside(
                    3, vol, [x[i] + eps * (p * n[0][i] + r * n[1][i]) for i in range(3)]
                )
                for p in (1, -1)
            ]
            for r in (1, -1)
        ]
        if sum(map(sum, inside)) == 3:
            keep.append(c)
    return keep


def mesh(case, step, size, mail, graded, receipt):
    gmsh.initialize([], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    g = gmsh.model
    g.occ.importShapes(step)
    g.occ.synchronize()
    label = names(step)
    faces = g.getEntities(2)
    group_specs, face_owner = surface_groups(case, label)
    if (
        len(g.getEntities(3)) != 1
        or len(faces) != len(label)
    ):
        raise ValueError(
            f"{len(faces)} surfaces, STEP labels {label}, groups {case['sets']}"
        )
    identity = {t: label[i] for i, (_, t) in enumerate(faces)}
    owner = {t: face_owner.get(identity[t]) for t in identity}
    original = signatures(g)
    if sha(step) != receipt["sha256"] or len(original) != len(receipt["faces"]):
        raise ValueError("STEP changed since the OCCT transfer")
    for item in receipt["faces"]:
        t = item["tag"]
        if item["name"] != identity[t] or item.get("group") != owner[t] or not agrees(
            item["signature"], original[t], receipt["span"]
        ):
            raise ValueError(f"unverified named surface {t}")
    pts = [g.occ.addPoint(*p) for p in case["points"]]
    if pts:
        body = g.getEntities(3)
        g.occ.fragment(body, [(0, p) for p in pts])
        g.occ.synchronize()
        current = signatures(g)
        if current.keys() != original.keys() or len(g.getEntities(3)) != 1:
            raise ValueError("point insertion changed the solid")
        for t in current:
            if not agrees(current[t], original[t], receipt["span"]):
                raise ValueError("point insertion changed the face tags")
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", size / 12)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 16)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
    if graded:
        sup = {b["set"] for st in case["steps"] for b in st["supports"]}
        f = g.mesh.field
        d = f.add("Distance")
        f.setNumbers(d, "CurvesList", sharp(g, sup, owner))
        f.setNumber(d, "Sampling", 60)
        t = f.add("Threshold")
        f.setNumber(t, "InField", d)
        f.setNumber(t, "SizeMin", size / 8)
        f.setNumber(t, "SizeMax", size)
        f.setNumber(t, "DistMin", 0)
        f.setNumber(t, "DistMax", size)
        f.setAsBackgroundMesh(t)
    g.mesh.generate(3)
    n, x, _ = g.mesh.getNodes()
    x = x.reshape(-1, 3)
    area = {s: 0.0 for s in group_specs}
    with open(mail, "w") as f:
        used = set()
        T = g.mesh.getElementsByType(11)[1].reshape(-1, 10)
        used.update(map(int, T.ravel()))
        if not len(T) or set(g.mesh.getElementTypes(3)) != {11}:
            raise ValueError("expected TETRA10 only")
        f.write("TITRE\nbench\nFINSF\nCOOR_3D\n")
        f.writelines(
            f"N{a} {p[0]:.14e} {p[1]:.14e} {p[2]:.14e}\n"
            for a, p in zip(n, x)
            if int(a) in used
        )
        f.write("FINSF\nTETRA10\n")
        for i, e in enumerate(T):
            f.write(
                f"V{i} "
                + " ".join(f"N{a}" for a in e[:7])
                + "\n "
                + " ".join(f"N{e[k]}" for k in (7, 9, 8))
                + "\n"
            )
        f.write("FINSF\nTRIA6\n")
        element_groups = {}
        k = 0
        for s in group_specs:
            for t, group_value in owner.items():
                if group_value != s:
                    continue
                area[s] += g.occ.getMass(2, t)
                for e in g.mesh.getElementsByType(9, t)[1].reshape(-1, 6):
                    f.write(f"S{k} " + " ".join(f"N{a}" for a in e) + "\n")
                    element_groups.setdefault(s, []).append(f"S{k}")
                    k += 1
        f.write("FINSF\n")
        if set(element_groups) != set(area) or not all(a > 0 for a in area.values()):
            raise ValueError("lost a named boundary")
        element_groups["PART"] = [f"V{i}" for i in range(len(T))]
        for s, labels in element_groups.items():
            f.write(f"GROUP_MA\n{s}\n")
            f.writelines(
                " ".join(labels[i : i + 7]) + "\n" for i in range(0, len(labels), 7)
            )
            f.write("FINSF\n")
        for i, p in enumerate(pts):
            a = min(zip(((x - case["points"][i]) ** 2).sum(axis=1), n))
            if a[0] > 1.0e-12 or int(a[1]) not in used:
                raise ValueError(f"probe missing from active mesh {i}: {a}")
            f.write(f"GROUP_NO\nP{i}\nN{a[1]}\nFINSF\n")
        f.write("FIN\n")
    vol = sum(g.occ.getMass(3, t) for _, t in g.getEntities(3))
    gmsh.finalize()
    return len(used) * 3, vol, area, len(used), len(T)


def solve_grid(
    source,
    case,
    step,
    tmp,
    graded,
    size,
    receipt,
    profile,
    aster_python,
    aster_version,
    version_report,
    receipt_sha256,
    archive,
):
    dof, vol, area, nodes, elements = mesh(
        case, str(step), size, tmp / "fort.20", graded, receipt
    )
    shared = dict(
        case=case["name"],
        method=TET,
        size=size,
        graded=graded,
        unknowns=dof,
        volume=vol,
        area=area,
        mesh_nodes=nodes,
        tetra10_elements=elements,
    )
    if dof > LIMIT:
        return [dict(**shared, step=s["name"], skipped="memory") for s in case["steps"]]
    (tmp / "area.json").write_text(json.dumps(area))
    output = tmp / "out.json"
    (tmp / "c.comm").write_text(
        COMM.format(case=str(source), area=str(tmp / "area.json"), out=str(output))
    )
    start = time.monotonic()
    env = dict(
        os.environ,
        TMPDIR=str(tmp),
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    env.pop("ASTER_PROFILE_LOADED", None)
    env.pop("RUNASTER_ROOT", None)
    env.pop("PYTHONPATH", None)
    env.pop("LD_LIBRARY_PATH", None)
    command = [
        "bash",
        "-ec",
        '. "$1"; exec "$2" c.comm --memory=5500 --tpmax=1500',
        "-",
        str(profile),
        str(aster_python),
    ]
    with (tmp / "solver.log").open("w") as log:
        proc = subprocess.run(
            command,
            cwd=tmp,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            timeout=2400,
        )
    duration = time.monotonic() - start
    archived = None
    if archive is not None:
        archive.mkdir(parents=True, exist_ok=False)
        log_bytes = (tmp / "solver.log").read_bytes()
        (archive / "solver.log.gz").write_bytes(
            gzip.compress(log_bytes, compresslevel=9, mtime=0)
        )
        for name in ("c.comm", "area.json", "out.json"):
            file = tmp / name
            if file.is_file():
                shutil.copyfile(file, archive / name)
        (archive / "run.json").write_text(
            json.dumps(
                dict(
                    command=command,
                    code_aster_version=aster_version,
                    version_report=version_report,
                    solver_log_file="solver.log.gz",
                    solver_log_sha256=hashlib.sha256(log_bytes).hexdigest(),
                    gmsh_version=gmsh.__version__,
                    profile=str(profile),
                    python=str(aster_python),
                    case_sha256=sha(source),
                    step_sha256=sha(step),
                    surface_receipt_sha256=receipt_sha256,
                    target_size_mm=size,
                    algorithm_3d="Delaunay",
                    element="TETRA10",
                    mesh_settings={
                        "MeshSizeMin_mm": size / 12,
                        "MeshSizeMax_mm": size,
                        "MeshSizeFromCurvature": 16,
                        "ElementOrder": 2,
                        "HighOrderOptimize": 1,
                    },
                    threads={"MPI": 1, "OpenMP": 1},
                    mesh_nodes=nodes,
                    elements=elements,
                    displacement_dofs=dof,
                    volume_mm3=vol,
                    group_area_mm2=area,
                    elapsed_seconds=duration,
                ),
                indent=2,
            )
            + "\n"
        )
        archived = archive
    if proc.returncode or not output.is_file():
        with (tmp / "solver.log").open("rb") as log:
            log.seek(max(0, (tmp / "solver.log").stat().st_size - 4000))
            raise RuntimeError(
                f"Code_Aster exited {proc.returncode} (archive {archived}): "
                f"{log.read().decode(errors='replace')}"
            )
    return [
        dict(**shared, seconds=duration, **row)
        for row in json.loads(output.read_text())
    ]


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("step", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--reserve-gib", type=float, default=100)
    parser.add_argument("--level", type=int)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--aster-profile", type=Path, default=PROFILE)
    parser.add_argument("--aster-python", type=Path, default=Path(sys.executable))
    parser.add_argument(
        "--aster-runner", type=Path, default=Path(shutil.which("run_aster") or "")
    )
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if not args.aster_profile.is_file():
        raise FileNotFoundError(f"missing Code_Aster profile {args.aster_profile}")
    if not args.aster_python.is_file():
        raise FileNotFoundError(f"missing Code_Aster Python {args.aster_python}")
    if not args.aster_runner.is_file():
        raise FileNotFoundError(f"missing Code_Aster runner {args.aster_runner}")
    version_process = subprocess.run(
        [str(args.aster_runner), "--version"],
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
    )
    version_report = "\n".join(
        value.strip()
        for value in (version_process.stdout, version_process.stderr)
        if value.strip()
    )
    version = parse_aster_version(version_report)
    if version != "18.2.1":
        raise RuntimeError(f"expected Code_Aster 18.2.1, got {version_report}")
    source = args.case.resolve()
    case = json.loads(source.read_text())
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    plan = levels(case)
    if args.level is not None:
        if not 0 <= args.level < len(plan):
            raise ValueError("bad grid index")
        plan = [plan[args.level]]
    for index, (graded, size) in enumerate(plan):
        guard(work, args.reserve_gib)
        archive = None
        if args.archive is not None:
            key = args.level if args.level is not None else index
            archive = args.archive.resolve() / f"mesh-{key}"
            if archive.exists():
                raise FileExistsError(f"refusing to overwrite archived mesh {archive}")
        with tempfile.TemporaryDirectory(dir=work, prefix="tet-") as private:
            try:
                for result in solve_grid(
                    source,
                    case,
                    args.step.resolve(),
                    Path(private),
                    graded,
                    size,
                    read(args.receipt),
                    args.aster_profile.resolve(),
                    args.aster_python.resolve(),
                    version,
                    version_report,
                    sha(args.receipt),
                    archive,
                ):
                    print(json.dumps(result, allow_nan=False), flush=True)
            finally:
                if gmsh.isInitialized():
                    gmsh.finalize()


if __name__ == "__main__":
    main()
