#!/usr/bin/env python3
"""Open a detached native study editor in the optional FieldCraft desktop."""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from fractions import Fraction
from native_simulation_bridge import read_json, write_json, solve_native
from native_fieldcraft_archive import export_archive, sha256
from native_result_view import export_result
from solidcraft_dimensions import evaluated

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(os.environ.get("SCT_NATIVE_BIN", ROOT / "target/release")).resolve()
FC = Path(
    os.environ.get(
        "SCT_FIELDCRAFT_BIN",
        Path.home() / ".local/share/solidcraft-trivariate/fieldcraft-post/bin",
    )
).resolve()
STORE = Path.home() / "solidcraft-artifacts" / "FieldCraft-IGA"


def label(fr, en):
    return en if os.environ.get("SCT_STUDY_LANGUAGE") == "en" else fr


def run(*args):
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode:
        raise ValueError((p.stderr or p.stdout)[-800:])
    return p.stdout


def pick(title):
    return Path(run("zenity", "--file-selection", "--title", title).strip()).resolve()


def resolve(path, *, companion=None):
    if path.suffix.lower() not in (".sc", ".solidcraft"):
        return path, None
    with zipfile.ZipFile(path) as z:
        timeline = json.loads(z.read("document.json"))["features"]
        active = [
            f for f in timeline if not f.get("suppressed") and f["type"] != "remove"
        ]
        if not active or active[-1]["type"] != "import":
            raise ValueError("Sélectionnez une révision native exportée par le plugin.")
        step = z.read(active[-1]["step_blob"])
    chunks = re.findall(
        rb"SOLIDCRAFT_TRIVARIATE_MODEL_V1_PART:(\d+)/(\d+):([a-fA-F0-9]+)", step
    )
    if not chunks or any(
        int(i) != k or int(n) != len(chunks) for k, (i, n, _) in enumerate(chunks, 1)
    ):
        raise ValueError(
            "La dernière importation ne contient pas une référence native complète."
        )
    ref = json.loads(bytes.fromhex(b"".join(c for _, _, c in chunks).decode()))
    rev = ref["revision"].removeprefix("sha256:")
    uid = ref["uuid"]
    if not re.fullmatch("[a-f0-9-]+", uid) or not re.fullmatch("[a-f0-9]{64}", rev):
        raise ValueError("Invalid reference")
    name = f"native-{uid}-{rev}.json"
    if companion is not None:
        native = companion / name
        if native.is_symlink() or not native.is_file() or sha256(native) != rev or read_json(native)["uuid"] != uid:
            raise ValueError("The document revision is not present in the selected profile.")
        return native, step
    dirs = [
        path.parent / "profil/companion",
        path.parent / "profile/companion",
        path.parent / "companion",
        path.parent,
    ]
    if os.getenv("SCT_COMPANION"):
        dirs.insert(0, Path(os.environ["SCT_COMPANION"]))
    native = next((d / name for d in dirs if (d / name).is_file()), None)
    if not native:
        native = pick(
            label("Révision native du plugin · ", "Native plugin revision · ") + name
        )
    if sha256(native) != rev or read_json(native)["uuid"] != uid:
        raise ValueError("Révision incorrecte.")
    return native, step


def dimensions(f):
    base = f["section"]["base"]
    if base.get("operations") or not isinstance(base.get("height_mm"), (int, float)):
        return []
    items = [
        ("height_mm", label("Hauteur extrusion", "Extrusion height"), base["height_mm"])
    ]

    def ratio(q):
        return float(Fraction(int(q["numerator"]), int(q["denominator"])))

    for i, e in enumerate(f["edits"]):
        if e["kind"] == "blind_pocket":
            r = e["request"]
            items.extend(
                [
                    (
                        f"{i}.depth",
                        label(f"Poche {i + 1} · profondeur", f"Pocket {i + 1} · depth"),
                        ratio(r["extent"]["depth"]),
                    ),
                    (
                        f"{i}.radius",
                        label(f"Poche {i + 1} · rayon", f"Pocket {i + 1} · radius"),
                        ratio(r["profile"]["radius"]),
                    ),
                ]
            )
        elif e["kind"] == "cap_treatment":
            op = e["operation"]
            if op["kind"] == "fillet":
                items.append(
                    (
                        f"{i}.fillet",
                        label(f"Congé {i + 1} · rayon", f"Fillet {i + 1} · radius"),
                        float(Fraction(*op["radius_mm"])),
                    )
                )
        else:
            return []
    return [dict(key=k, label=label, value=v) for k, label, v in items]


def faces(f):
    return sorted({b["feature"] for b in f["body"]["boundary_regions"]})


def design_rows(source, model=None):
    """Use the guarded native editor, never infer operations from STEP."""
    names = {
        "height": ("Hauteur", "Height"),
        "depth": ("Profondeur", "Depth"),
        "lateral": ("Coupe latérale", "Side depth"),
        "radius": ("Rayon", "Radius"),
        "fillet": ("Rayon du congé", "Fillet radius"),
        "first": ("Chanfrein · 1", "Chamfer · 1"),
        "second": ("Chanfrein · 2", "Chamfer · 2"),
    }
    if shared(model):
        from canonical_crossing import design
        fields = dict(height_mm="height", depth_mm="lateral", radius_mm="fillet", distance_mm="first", second_mm="second")
        return [dict(key=k, label=f"{i} · {label(*names[fields[k]])}", value=float(v))
                for i, (_, _, values) in enumerate(design(model), 1) for k, v in values.items()]
    rows = json.loads(run(BIN / "examples/fieldcraft_variant", "--tree", source))
    return [
        dict(key=d["key"], label=f"{d['row']} · {label(*names[d['name']])}", value=d["value"])
        for d in rows
    ]


def shared(model):
    if not model or "wide-clamped" not in model.get("context", ""):
        return False
    from canonical_crossing import CONTEXT
    if model["context"] != CONTEXT:
        raise ValueError("Unsupported shared crossing context")
    return True


def new_study(path, *, tree=False, fitted=False, companion=None):
    native, step = resolve(path, companion=companion)
    STORE.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(dir=STORE, prefix="study-"))
    source = folder / "source.json"
    shutil.copyfile(native, source)
    f = read_json(source)
    preview = folder / "source.step"
    if shared(f):
        if not (tree and fitted):
            raise ValueError("The shared crossing requires fitted THB")
        from canonical_crossing import audit
        audit(source, preview)
    else:
        run(BIN / "solidcraft-trivariate", "audit-native-feature", source, preview)
    if step:

        def payload(s):
            return s.split(b"\nDATA;", 1)[1]

        if payload(step) != payload(preview.read_bytes()):
            raise ValueError("STEP et historique natif incompatibles.")
    names = faces(f)
    initial = dict(
        source=path.name + " · " + sha256(source)[:10],
        digest=sha256(source),
        dimensions=dimensions(f),
        faces=names,
        young=70000.0,
        nu=0.33,
        traction=[0.0, 0.0, -1.0],
        order=12,
        analysis_h_level=0,
        analysis_subdivisions=1,
        auto_continuity=True,
        fixed="start" if "start" in names else "",
        loaded="end" if "end" in names else "",
    )
    if step:
        document = folder / "design.sc"
        shutil.copyfile(path, document)
        inputs = evaluated(
            document, source, f["uuid"], BIN / "examples/fieldcraft_variant"
        )
        if inputs is not None:
            initial.update(dimensions=inputs, design_digest=sha256(document))
    if tree:
        if "design_digest" in initial:
            raise ValueError("Use linked dimensions instead of direct tree edits.")
        initial.update(tree=True, dimensions=design_rows(source, f))
    if fitted:
        initial.update(fitted_level=3, auto_continuity=False, order=6)
    write_json(folder / "settings.json", initial)
    return folder


def job_for(data, names):
    fixed, loaded = data["fixed"], data["loaded"]
    if fixed == loaded or not {fixed, loaded} <= set(names):
        raise ValueError("Sélectionnez deux groupes distincts.")
    v = data["traction"]
    if len(v) != 3 or not any(v) or not all(map(math.isfinite, v)):
        raise ValueError("Traction invalide.")
    if not (
        math.isfinite(data["young"])
        and data["young"] > 0
        and -1 < data["nu"] < 0.5
        and type(data["order"]) is int
        and 1 <= data["order"] <= 32
    ):
        raise ValueError("Matériau ou quadrature invalide.")
    return dict(
        schema="solidcraft_mechanical_job_v1",
        formulation="displacement",
        order=data["order"],
        material=dict(young_mpa=data["young"], poisson=data["nu"]),
        plan=dict(
            schema="adaptive_refinement_plan_v1", max_cells=4096, max_depth=0, steps=[]
        ),
        supports=[dict(components=[0, 1, 2], select=dict(feature=fixed))],
        loads=[dict(select=dict(feature=loaded), vector_mpa=v)],
    )


def fitted_job(data, names):
    result = job_for(data, names)
    if (data["fixed"], data["loaded"]) != ("start", "end") or data["order"] not in (4, 6):
        raise ValueError("THB: clamp start, load end and select Gauss 4/6")
    result["plan"]["max_cells"] = 30000
    return result


def execute(folder, data, mode):
    auto = data.get("auto_continuity", False)
    if type(auto) is not bool:
        raise ValueError("Invalid continuity selection")
    level = data.get("analysis_h_level", 0)
    if type(level) is not int or level not in range(3):
        raise ValueError("Expected h0, h1 or h2")
    steps = data.get("analysis_subdivisions", 1 << level)
    if type(steps) is not int or steps not in range(1, 9):
        raise ValueError("Expected 1 to 8 subdivisions per axis")
    source = folder / "source.json"
    if sha256(source) != data["digest"]:
        raise ValueError("La révision source a changé.")
    original = read_json(source)
    tree = data.get("tree", False)
    if type(tree) is not bool or (tree and "design_digest" in data):
        raise ValueError("Invalid study mode")
    saved = read_json(folder / "settings.json")
    if (
        saved["digest"] != data["digest"]
        or saved.get("tree", False) != tree
        or saved.get("design_digest") != data.get("design_digest")
    ):
        raise ValueError("Study source mode changed")
    fitted = "fitted_level" in saved
    if fitted != ("fitted_level" in data):
        raise ValueError("Study solver changed")
    if fitted and (type(data["fitted_level"]) is not int or data["fitted_level"] not in range(4)
                   or data["order"] not in (4, 6) or level or steps != 1 or auto):
        raise ValueError("IGA THB: L0–L3, Gauss 4/6, no uniform refinement or auto C¹")
    before = design_rows(source, original) if tree else dimensions(original)
    changes = {}
    requested = data["dimensions"]
    if "design_digest" in data:
        document = folder / "design.sc"
        if sha256(document) != data["design_digest"]:
            raise ValueError("Le document a changé.")
        values = evaluated(
            document,
            source,
            original["uuid"],
            BIN / "examples/fieldcraft_variant",
            requested,
        )
        if values is None:
            raise ValueError("Liaisons manquantes.")
        requested = [dict(key=d["key"], value=values[d["key"]]) for d in before]
    for old, new in zip(before, requested, strict=True):
        k = old["key"]
        if k != new["key"]:
            raise ValueError("Unknown dimension")
        v = new["value"]
        if type(v) not in (int, float) or not math.isfinite(v):
            raise ValueError("Invalid dimension")
        if v == old["value"]:
            continue
        n = Fraction(str(v)) * 1000000
        if n <= 0 or n.denominator != 1:
            raise ValueError("Cote positive requise, six décimales maximum.")
        changes[k] = v if k == "height_mm" and not shared(original) else int(n)
    out = Path(tempfile.mkdtemp(dir=folder, prefix=mode + "-"))
    feature = out / "feature.json"
    if shared(original):
        from canonical_crossing import compile_native, encode, replay, revise, step as native_step
        if not (tree and fitted):
            raise ValueError("The shared crossing requires fitted THB")
        old, boundary = replay(source.read_bytes())
        if changes:
            updated, _, _ = compile_native(revise(old, changes))
            boundary = native_step(updated["body"]).encode()
            feature.write_bytes(encode(updated))
        else:
            shutil.copyfile(source, feature)
        (out / "variant.step").write_bytes(boundary)
    elif changes:
        flags = ["--tree"] if tree else []
        run(BIN / "examples/fieldcraft_variant", *flags, source, feature, json.dumps(changes))
    else:
        shutil.copyfile(source, feature)
    f = read_json(feature)
    step = out / "variant.step"
    if not shared(original):
        run(BIN / "solidcraft-trivariate", "audit-native-feature", feature, step)
    if faces(f) != faces(original):
        raise ValueError("Les groupes de faces ont changé.")
    write_json(out / "settings.json", data)
    if mode == "preview":
        return dict(
            path=str(step),
            summary=f"{len(f['body']['parents'])} parents · "
            + label("aperçu STEP", "STEP preview"),
        )
    job = out / "job.json"
    if fitted:
        from fitted_study import study_result

        write_json(job, fitted_job(data, faces(f)))
        return study_result(out, data["fitted_level"], FC / "fieldcraft-cli")
    inputs = job_for(data, faces(f))
    if steps > 4:
        inputs["plan"]["max_cells"] = 8192
    write_json(job, inputs)
    field = "certified-polynomial-q2-c0"
    solution = solve_native(
        out,
        feature,
        job,
        "rust",
        field,
        {"rust-polynomial": BIN / "examples/solve_polynomial_native"},
        subdivisions=None if steps == 1 << level else steps,
        h_level=level if steps == 1 << level else 0,
        desktop=steps == 1 << level,
        auto_continuity=auto,
    )
    result = read_json(solution / "result.json")
    if (result.get("continuity") == "auto") != auto:
        raise ValueError("Unexpected continuity mode")
    if result["analysis_subdivisions"] != steps:
        raise ValueError("Unexpected refinement level")
    from native_analysis.traction_jump import measure

    try:
        kwargs = {}
        if result.get("field_basis") == "physical_q2_c1":
            from physical_desktop import evaluator
            kwargs["evaluator"] = evaluator(result, feature, job)
        if result.get("field_basis") in ("recipe_rational_axial_c1", "recipe_rational_volume_c0"):
            raise ValueError("recipe trace diagnostic requires an extracted field evaluator")
        diagnostic = measure(f["body"], result, read_json(job)["material"], **kwargs)
    except (ValueError, ArithmeticError) as error:
        diagnostic = {"unavailable": str(error)}
    write_json(out / "traction-jumps.json", diagnostic)
    rms = diagnostic.get("parent_mpa")
    jump = label("Saut interparents", "Parent traction jump")
    status = label("indisponible", "unavailable") if rms is None else f"{rms:.4g} MPa"
    vtu = export_result(solution, feature, job, "rust", fieldcraft=True)
    receipt = dict(
        engine=result.get("engine", "rust"),
        field=result.get("field_basis", field),
        uuid=f["uuid"],
        revision="sha256:" + sha256(feature),
        body_digest=f["body_digest"],
        job_sha256=sha256(job),
        study_id=out.name,
        simulation_seconds=read_json(out / "timing.json")["simulation_seconds"],
        energy_n_mm=result["strain_energy_n_mm"],
        reactions_n=result["reaction_force_n"],
        free_dofs=result["free_dofs"],
        analysis_subdivisions=steps,
        parent_jump_rms_mpa=rms,
        jump_sample_order=diagnostic.get("order"),
    )
    for key in ("target_relative_residual", "relative_residual"):
        if key in result:
            receipt[key] = result[key]
    refinement = f"n={steps}"
    if "analysis_h_level" in result:
        receipt["analysis_h_level"] = result["analysis_h_level"]
        refinement = f"h{receipt['analysis_h_level']}"
    detail = ""
    if result.get("field_basis") in ("recipe_rational_axial_c1", "recipe_rational_volume_c0"):
        for key in ("continuity", "field_basis", "degree", "c1_faces", "c0_only_faces", "independent_scalar_dofs"):
            receipt[key] = result[key]
        detail = f"\n{result['field_basis']} · C¹ {result['c1_faces']} · C⁰ {result['c0_only_faces']}"
    elif auto:
        for key in ("continuity", "field_basis", "c1_faces", "c1_interparent_faces", "c0_only_faces", "independent_scalar_dofs"):
            receipt[key] = result[key]
        detail = f"\nC¹ {result['c1_faces']} · " + label("interparents", "between parents") + f" {result['c1_interparent_faces']} · C⁰ {result['c0_only_faces']}"
    if result.get("field_basis") == "physical_q2_c1":
        receipt["grid"] = result["frame"]["n"]
        detail += "\nC¹ · Rust + SciPy · " + " × ".join(map(str, result["frame"]["n"]))
    if result.get("recipe_unavailable"):
        receipt["recipe_unavailable"] = result["recipe_unavailable"]
    if result.get("physical_grid_unavailable"):
        receipt["physical_grid_unavailable"] = result["physical_grid_unavailable"]
        detail += "\nQ2 fitted · " + result["physical_grid_unavailable"]
    diagnostic = result.get("equilibrium_indicator")
    if diagnostic:
        receipt["equilibrium_indicator"] = diagnostic
        detail += "\n" + label("Indicateur d’équilibre", "Equilibrium indicator") + f" η = {diagnostic['indicator']:.3g}"
    else:
        detail += "\n" + label("Équilibre local non évalué", "Equilibrium not evaluated")
    detail += " · " + label("Pics non vérifiés", "Stress peaks unverified")
    write_json(out / "receipt.json", receipt)
    archive = out / (out.name + ".fieldcraft")
    export_archive(vtu, receipt, FC / "fieldcraft-cli", archive)
    return dict(
        path=str(archive),
        summary=f"{out.name} · {refinement} · {receipt['free_dofs']} "
        + label("DDL libres\nÉnergie", "free DOFs\nEnergy")
        + f" {receipt['energy_n_mm']:.8g} N·mm · {receipt['simulation_seconds']:.2f} s\n{jump} (RMS q4) · {status}" + detail,
    )


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["--open-current"]:
            from fitted_study import open_current

            if len(sys.argv) != 4:
                raise ValueError("--open-current PROFILE SAVED_DOCUMENT")
            proc = open_current(Path(sys.argv[2]), Path(sys.argv[3]), FC / "fieldcraft", BIN / "solidcraft-trivariate")
            print(proc.pid)
        elif sys.argv[1:2] == ["--open-fitted"]:
            from fitted_study import reopen

            if len(sys.argv) not in (3, 4):
                raise ValueError("--open-fitted RUN_FOLDER [CURRENT_DOCUMENT]")
            native = None
            if len(sys.argv) == 4:
                current = new_study(Path(sys.argv[3]).resolve(), tree=True, fitted=True)
                native = current / "source.json"
            proc = reopen(sys.argv[2], FC / "fieldcraft", BIN / "solidcraft-trivariate", native)
            print(proc.pid)
        elif len(sys.argv) == 3 and sys.argv[1] in ("solve", "preview"):
            print(
                json.dumps(
                    execute(
                        Path(os.environ["SCT_STUDY_INPUT"]).parent,
                        json.loads(sys.argv[2]),
                        sys.argv[1],
                    )
                )
            )
        else:
            if len(sys.argv) > 1 and sys.argv[1].startswith("--") and sys.argv[1] not in ("--fitted-thb", "--tree"):
                raise ValueError("Unknown study option")
            fitted = sys.argv[1:2] == ["--fitted-thb"]
            tree = fitted or sys.argv[1:2] == ["--tree"]
            args = sys.argv[2:] if tree else sys.argv[1:]
            folder = new_study(
                Path(args[0]).resolve()
                if args
                else pick(
                    label(
                        "Pièce SolidCraft ou historique natif",
                        "SolidCraft part or native history",
                    )
                ),
                tree=tree, fitted=fitted,
            )
            os.environ.update(
                SCT_STUDY_INPUT=str(folder / "settings.json"),
                SCT_STUDY_PYTHON=sys.executable,
                SCT_STUDY_WORKER=str(Path(__file__).resolve()),
            )
            os.execv(
                FC / "fieldcraft", [str(FC / "fieldcraft"), str(folder / "source.step")]
            )
    except Exception as exc:
        if len(sys.argv) < 3 and shutil.which("zenity") and str(exc):
            subprocess.run(["zenity", "--error", "--no-markup", "--text", str(exc)])
        sys.exit(str(exc) or "Ouverture annulée.")
