"""Run the optional crossed-sketch THB compiler in a fresh interpreter."""

import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

from native_fieldcraft_archive import sha256
from native_simulation_bridge import read_json

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "scripts/experiments"
WORKER = EXP / "recipe_field/live_thb.py"


def verify(receipt, feature, job, level, study_id):
    root = feature.parent
    model = read_json(feature)
    audit = read_json(root / "geometry.json")
    with gzip.open(root / "hex.jsonl.gz", "rb") as stream:
        nets = hashlib.file_digest(stream, "sha256").hexdigest()
    if audit["sha256"] != nets or audit["body_digest"] != model["body_digest"]:
        raise ValueError("Geometry does not match the fitted study")
    expected = dict(
        engine="fitted-thb",
        field_basis="recipe_fitted_thb",
        uuid=model["uuid"],
        body_digest=model["body_digest"],
        revision="sha256:" + sha256(feature),
        job_sha256=sha256(job),
        fitted_level=level,
        study_id=study_id,
        geometry_sha256=nets,
        coefficients_sha256=sha256(root / "solution.npz"),
        source_vtu_sha256=sha256(Path(receipt["vtu"])),
    )
    archive = Path(receipt["fieldcraft_archive"])
    if (
        archive.resolve().parent != root.resolve()
        or Path(receipt["vtu"]).resolve().parent != root.resolve()
    ):
        raise ValueError("Expected a result in the study directory")
    if sha256(archive) != receipt["archive_sha256"]:
        raise ValueError("Modified FieldCraft archive")
    with zipfile.ZipFile(archive) as project:
        actual = json.loads(project.comment)
    for key in ("energy_n_mm", "reactions_n", "free_dofs", "thb_spans", "hexes"):
        expected[key] = receipt[key]
    if any(receipt.get(k) != v or actual.get(k) != v for k, v in expected.items()):
        raise ValueError("The fitted result no longer matches the study")
    return archive


def calculate(folder, level, study_id, cli):
    if type(level) is not int or level not in range(4):
        raise ValueError("THB L0–L3 required")
    if not cli or not WORKER.is_file():
        raise ValueError("The fitted compiler and FieldCraft CLI must be installed")
    feature, job = folder / "feature.json", folder / "job.json"
    bindings = sha256(feature), sha256(job)
    if (folder / "fitted.json").exists() or (folder / "hex.jsonl.gz").exists():
        raise ValueError("New run directory required")
    paths = [EXP / "recipe_hex", EXP, ROOT / "scripts", ROOT]
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(map(str, paths)))
    lock = Path.home() / ".cache/solidcraft-trivariate/fitted.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    log = folder / "fitted.log"
    with lock.open("a") as stream, log.open("xb") as output:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("Another THB solve is already running") from None
        result = subprocess.run(
            [
                sys.executable,
                "-u",
                WORKER,
                folder.resolve(),
                str(level),
                study_id,
                Path(cli).resolve(),
            ],
            cwd=ROOT,
            env=env,
            stdout=output,
            stderr=subprocess.STDOUT,
            pass_fds=(stream.fileno(),),
        )
    if result.returncode:
        raise ValueError(
            f"Fitted THB refused ({log})\n" + log.read_text(errors="replace")[-600:]
        )
    if bindings != (sha256(feature), sha256(job)):
        raise ValueError("Study changed during solve")
    receipt = read_json(folder / "fitted.json")
    verify(receipt, feature, job, level, study_id)
    return receipt


def study_result(folder, level, cli):
    result = calculate(folder, level, folder.name, cli)
    return dict(
        path=result["fieldcraft_archive"],
        summary=(
            f"IGA THB · L{level} · {result['hexes']} hex · {result['free_dofs']} DOF\n"
            f"U = {result['energy_n_mm']:.9g} N·mm · Rz = {result['reactions_n'][2]:.9g} N\n"
            f"RMS Δt = {result['jump_rms_mpa']:.5g} MPa · "
            + (
                "peaks unverified"
                if os.getenv("SCT_STUDY_LANGUAGE") == "en"
                else "pics non vérifiés"
            )
        ),
    )


def open_editor(run, archive, app, cli):
    """Give FieldCraft a fresh detached study for the *actual* solved input."""
    import fieldcraft_study as editor
    from native_simulation_bridge import write_json

    editor.BIN = Path(cli).resolve().parent
    folder = editor.new_study(run / "feature.json", tree=True, fitted=True)
    job = read_json(run / "job.json")
    saved = read_json(run / "fitted.json")
    settings = folder / "settings.json"
    data = read_json(settings)
    data.update(
        fitted_level=saved["fitted_level"],
        order=job["order"],
        young=job["material"]["young_mpa"],
        nu=job["material"]["poisson"],
        traction=job["loads"][0]["vector_mpa"],
    )
    if (
        data["digest"] != saved["revision"][7:]
        or editor.fitted_job(data, data["faces"]) != job
    ):
        raise ValueError("The variant editor does not match the solved inputs")
    # Saving a new view in FieldCraft must not modify the verified result.
    view = folder / archive.name
    shutil.copyfile(archive, view)
    if sha256(view) != saved["archive_sha256"]:
        view.unlink()
        raise ValueError("The result changed while opening it")
    write_json(settings, data)
    env = dict(
        os.environ,
        SCT_STUDY_INPUT=str(settings),
        SCT_STUDY_WORKER=str(Path(editor.__file__).resolve()),
        SCT_NATIVE_BIN=str(editor.BIN),
        SCT_FIELDCRAFT_BIN=str(Path(app).resolve().parent),
        SCT_STUDY_PYTHON=sys.executable,
    )
    env.pop("FIELDCRAFT_CONTROL_PORT", None)
    return subprocess.Popen(
        [str(app), str(view)],
        env=env,
        cwd=folder,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def reopen(run, app, cli, native=None):
    """Reopen the original inputs, never infer a variant from a filename."""
    run = Path(run).resolve(strict=True)
    saved = read_json(run / "fitted.json")
    model = run / "feature.json"
    if native is not None and sha256(native) != sha256(model):
        raise ValueError(
            "The current design has changed. A new fitted solve is required."
        )
    archive = verify(
        saved, model, run / "job.json", saved["fitted_level"], saved["study_id"]
    )
    return open_editor(run, archive, app, cli)
