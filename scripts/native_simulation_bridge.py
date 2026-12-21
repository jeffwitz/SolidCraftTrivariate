"""Desktop companion for audited native SolidCraft revisions and v1 elasticity jobs."""

import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
REQUEST = "simulation-request.json"
OPEN = "simulation-open.json"
STATUS = "simulation-status.json"
FIELDS = {
    "fitted-thb": {"recipe_fitted_thb"},
    "rust": {"certified-polynomial-q2-c0", "polynomial-q2-c0"},
    "gismo": {"polynomial-q2-c0"},
    "mfem": {"polynomial-q2-c0"},
}


def write_json(path, value):
    with tempfile.NamedTemporaryFile(
        "w", dir=path.parent, delete=False, encoding="utf-8"
    ) as temp:
        json.dump(value, temp, ensure_ascii=False, allow_nan=False)
    Path(temp.name).replace(path)


def read_json(path):
    return json.loads(path.read_bytes())


def installed(cli, executable):
    """Use only the desktop operator's executable configuration and installed tools."""
    targets = [ROOT / "target/release"]
    if cli:
        targets.insert(0, Path(cli).parent)

    def locate(name, override, *, kernel_tool=False):
        if override in os.environ:
            return executable(os.environ[override])
        # History replay must use the same installation as the selected kernel.
        if kernel_tool and cli:
            return executable(Path(cli).parent / "examples" / name)
        for path in [*[base / "examples" / name for base in targets], name]:
            found = executable(path)
            if found:
                return found
        return None

    return {
        "cli": cli,
        "rust-polynomial": locate(
            "solve_polynomial_native", "SOLIDCRAFT_RUST_POLYNOMIAL", kernel_tool=True
        ),
        "prepare-regular": locate(
            "prepare_regular_parents", "SOLIDCRAFT_PREPARE_REGULAR", kernel_tool=True
        ),
        "gismo": locate("gismo_elasticity", "SOLIDCRAFT_GISMO"),
        "mfem": locate("solve_nurbs", "SOLIDCRAFT_MFEM"),
    }


def engines(tools):
    if tools.get("fitted-only"):
        return ["fitted-thb"] if tools.get("cli") and tools.get("fieldcraft-cli") else []
    available = ["rust"] if tools["rust-polynomial"] else []
    if tools["cli"] and tools["prepare-regular"]:
        available.extend(engine for engine in ("gismo", "mfem") if tools[engine])
    return available


def identity(request):
    if not isinstance(request, dict):
        raise ValueError("Demande de simulation illisible.")
    uuid, revision, study = (
        request.get(key) for key in ("uuid", "revision", "study_id")
    )
    if not isinstance(uuid, str) or not re.fullmatch(r"[a-zA-Z0-9:-]+", uuid):
        raise ValueError("Identité du corps invalide.")
    if not isinstance(revision, str) or not re.fullmatch(
        r"sha256:[0-9a-f]{64}", revision
    ):
        raise ValueError("Empreinte de révision invalide.")
    if not isinstance(study, str) or not study or len(study) > 160:
        raise ValueError("Identité d’étude invalide.")
    return {"uuid": uuid, "revision": revision, "study_id": study}


def solve_native(run, feature_path, job_path, engine, field, tools, h_level=0, auto_continuity=False, subdivisions=None, *, desktop=False):
    output = run / "solution"
    args = [
        sys.executable,
        ROOT / "scripts/solve_native.py",
        "--model",
        feature_path,
        "--job",
        job_path,
        "--engine",
        engine,
        "--field",
        field,
        "--output",
        output,
    ]
    if desktop and field == "certified-polynomial-q2-c0" and engine == "rust":
        args.append("--desktop")
    if subdivisions is not None:
        args.extend(["--subdivisions", str(subdivisions)])
    if auto_continuity:
        args.append("--auto-continuity")
    elif "--desktop" in args:
        args.append("--no-auto-continuity")
    if engine == "rust" and h_level:
        args.extend(["--h-level", str(h_level)])
    keys = (
        ("rust-polynomial",) if engine == "rust" else ("cli", "prepare-regular", engine)
    )
    for key in keys:
        args.extend(["--" + key, tools[key]])
    with (run / "solve.log").open("w") as log:
        started = time.monotonic()
        try:
            result = subprocess.run(args, stdout=log, stderr=subprocess.STDOUT)
        finally:
            write_json(run / "timing.json", {"simulation_seconds": time.monotonic() - started})
    if result.returncode:
        diagnostic = (run / "solve.log").read_text()[-1600:].strip()
        if "strict positive Jacobian certificate" in diagnostic:
            raise ValueError(
                "Le profil sélectionné exige une carte régulière sur chaque cellule. "
                "Le certificat requis manque pour cette géométrie."
            )
        raise ValueError(f"Calcul refusé par {engine}. {diagnostic}")
    return output


class Companion:
    def __init__(self, folder, tools):
        self.folder = folder
        self.tools = tools
        self.results = folder.parent / "simulation-results"
        self.results.mkdir(exist_ok=True)
        self.receipt = self.results / "latest.json"

    def status(self, state, message, **data):
        value = {
            **data,
            "available": bool(engines(self.tools)) and state != "stopped",
            "engines": engines(self.tools),
            "state": state,
            "message": message,
        }
        write_json(self.folder / STATUS, value)
        return value

    def locked(self, action):
        # A desktop and a separately managed consumer can target the same profile.
        with (self.results / ".worker.lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return False
            return action()

    def start(self):
        return self.locked(self._resume)

    def _resume(self):
        if self.receipt.is_file():
            last = read_json(self.receipt)
            if last.get("engine") == "fitted-thb" or self.tools.get("fitted-only"):
                if last.get("engine") not in engines(self.tools):
                    return self.status("ready", "Profil modifié. Nouveau calcul requis.")
            if last["state"] in ("complete", "failed"):
                return self.status(
                    **{
                        k: v
                        for k, v in last.items()
                        if k not in ("available", "engines")
                    }
                )
            info = {
                k: v
                for k, v in last.items()
                if k not in ("available", "engines", "state", "message")
            }
            return self.record("failed", "Calcul interrompu avant sa fin.", info)
        return self.status("ready", "Compagnon de simulation prêt.")

    def solve(self, request):
        meta = identity(request)
        engine, field, job = (request.get(k) for k in ("engine", "field", "job"))
        h_level = request.get("analysis_h_level", 0)
        if type(h_level) is not int or h_level < 0:
            raise ValueError("Niveau de raffinement h invalide.")
        if h_level and engine != "rust":
            raise ValueError("Le raffinement h est actuellement disponible avec Rust uniquement.")
        # Legacy requests have no choice in their study digest and remain C0.
        auto = request.get("auto_continuity", False)
        if type(auto) is not bool or (auto and (engine != "rust" or field != "certified-polynomial-q2-c0")):
            raise ValueError("La continuité automatique exige le moteur Rust certifié.")
        meta.update(engine=engine, field=field, analysis_h_level=h_level, auto_continuity=auto)
        self.record("running", "Calcul en cours.", meta)
        if engine not in engines(self.tools):
            raise ValueError("Ce moteur de calcul est indisponible sur ce poste.")
        if field not in FIELDS[engine]:
            raise ValueError("Ce moteur ne prend pas en charge le champ demandé.")
        if (
            not isinstance(job, dict)
            or job.get("schema") != "solidcraft_mechanical_job_v1"
        ):
            raise ValueError("Définition mécanique v1 requise.")
        revision = meta["revision"].removeprefix("sha256:")
        sidecar = self.folder / f"native-{meta['uuid']}-{revision}.json"
        if sidecar.is_symlink() or not sidecar.is_file():
            raise ValueError("La révision native sélectionnée est introuvable.")
        data = sidecar.read_bytes()
        if hashlib.sha256(data).hexdigest() != revision:
            raise ValueError("L’empreinte de la révision native a changé.")
        feature = json.loads(data)
        if (
            feature.get("schema") != "native_feature_v1"
            or feature.get("uuid") != meta["uuid"]
        ):
            raise ValueError("Le corps et la révision de l’étude ne correspondent pas.")
        if engine == "fitted-thb":
            expected = {*meta.keys() - {"analysis_h_level", "auto_continuity"}, "job", "fitted_level"}
            if set(request) != expected or type(request["fitted_level"]) is not int or request["fitted_level"] not in range(4):
                raise ValueError("Étude THB L0 à L3 requise, sans options de grille.")
            meta["fitted_level"] = request["fitted_level"]
        run = Path(tempfile.mkdtemp(prefix="study-", dir=self.results))
        feature_path, job_path = run / "feature.json", run / "job.json"
        feature_path.write_bytes(data)
        write_json(job_path, job)
        meta.update(
            body_digest=feature["body_digest"],
            job_sha256=hashlib.sha256(job_path.read_bytes()).hexdigest(),
            folder=str(run),
        )
        self.record("running", "Assemblage et résolution en cours.", meta)
        if engine == "fitted-thb":
            from fitted_study import calculate

            # Shared revisions replay inside the isolated worker. Bind the
            # guest's signed projection before and after the solve as well.
            shared = self.tools.get("cross-key")
            if shared:
                from canonical_crossing import CONTEXT, published
                if feature["context"] != CONTEXT:
                    raise ValueError("A shared crossing revision is required")
                preview = published(self.folder, shared, meta["uuid"], meta["revision"])
                (run / "source.step").write_bytes(preview)
            else:
                subprocess.run([self.tools["cli"], "audit-native-feature", feature_path, run / "source.step"],
                               check=True, stdout=subprocess.DEVNULL)
            result = calculate(run, meta["fitted_level"], meta["study_id"], self.tools["fieldcraft-cli"])
            if shared and (sidecar.read_bytes() != data or not result.get("native_parents")
                           or result["step_sha256"] != hashlib.sha256(preview).hexdigest()):
                raise ValueError("The shared revision or its presentation has changed")
            if any(result.get(key) != meta[key] for key in (*identity(meta), "job_sha256", "body_digest")):
                raise ValueError("Le calcul THB ne correspond pas à la demande.")
            meta.pop("analysis_h_level")
            meta.pop("auto_continuity")
            self.record("complete", f"IGA THB L{meta['fitted_level']} · {result['free_dofs']} DDL libres.", {**meta, **result})
            return
        output = solve_native(
            run, feature_path, job_path, engine, field, self.tools, h_level, auto_continuity=auto, desktop=True
        )
        meta.update(read_json(run / "timing.json"))
        summary = read_json(output / "result.json")
        if (summary.get("continuity") == "auto") != auto:
            raise ValueError("La continuité du résultat ne correspond pas à la demande.")
        for key in ("equilibrium_indicator", "continuity", "field_basis", "c1_faces", "recipe_unavailable",
                    "c1_interparent_faces", "c0_only_faces", "independent_scalar_dofs"):
            if key in summary:
                meta[key] = summary[key]
        if summary.get("field_basis") in ("recipe_rational_axial_c1", "recipe_rational_volume_c0"):
            meta.update(engine=summary["engine"], field=summary["field_basis"], degree=summary["degree"])
        if summary.get("field_basis") == "physical_q2_c1":
            meta.update(engine=summary["engine"], field=summary["field_basis"], grid=summary["frame"]["n"])
        if summary.get("physical_grid_unavailable"):
            meta["physical_grid_unavailable"] = summary["physical_grid_unavailable"]
        if "target_relative_residual" in summary:
            meta.update(target_relative_residual=summary["target_relative_residual"],
                        relative_residual=summary["relative_residual"])
        meta.update(
            energy_n_mm=summary["strain_energy_n_mm"],
            reactions_n=summary["reaction_force_n"],
            free_dofs=summary["free_dofs"],
        )
        self.record("running", "Calcul terminé. Préparation des champs.", meta)
        try:
            from native_result_view import export_result

            vtu = export_result(output, feature_path, job_path, engine)
        except Exception as error:
            raise RuntimeError(
                f"Calcul terminé. L’export des champs a échoué. {error}"
            ) from error
        meta["display_version"] = 2
        meta["vtu"] = str(vtu.resolve(strict=True))
        self.record("complete", "Calcul terminé. Les champs sont disponibles.", meta)

    def record(self, state, message, data):
        if state == "complete" and "simulation_seconds" in data:
            message += f" Calcul : {data['simulation_seconds']:.2f} s."
        if state == "complete" and data.get("auto_continuity"):
            message += f" C¹ : {data['c1_faces']} · C⁰ : {data['c0_only_faces']} · {data['free_dofs']} DDL libres."
        if state == "complete" and "grid" in data:
            message += " Grille physique C¹ · " + " × ".join(map(str, data["grid"]))
        if state == "complete" and "physical_grid_unavailable" in data:
            message += " Q2 sur les cartes · " + data["physical_grid_unavailable"]
        if state == "complete":
            diagnostic = data.get("equilibrium_indicator")
            if diagnostic:
                message += f" · Équilibre η = {diagnostic['indicator']:.3g} (sans dimension)."
            else:
                message += " Équilibre local non évalué."
            message += " Pics de contrainte non vérifiés."
        receipt = self.status(state, message, **data)
        write_json(self.receipt, receipt)
        if "folder" in data:
            write_json(Path(data["folder"]) / "receipt.json", receipt)
        return receipt

    def open(self, request):
        wanted = identity(request)
        last = read_json(self.receipt)
        if last["state"] != "complete" or identity(last) != wanted:
            raise ValueError(
                "Ce résultat ne correspond plus à la révision et à l’étude sélectionnées."
            )
        fitted = last["engine"] == "fitted-thb"
        if bool(self.tools.get("fitted-only")) != fitted:
            raise ValueError("Le profil de calcul a changé.")
        if fitted:
            from fitted_study import check_selection, verify

            run = Path(last["folder"]).resolve(strict=True)
            if run.parent != self.results.resolve():
                raise ValueError("Expected the fitted study in this profile")
            check_selection(self.folder, wanted)
            archive = verify(last, run / "feature.json", run / "job.json", last["fitted_level"], wanted["study_id"])
            source = self.folder / f"native-{wanted['uuid']}-{wanted['revision'][7:]}.json"
            if source.is_symlink() or source.read_bytes() != (run / "feature.json").read_bytes():
                raise ValueError("La révision native a changé.")
        viewer = request.get("viewer", "fieldcraft")
        vtu = Path(last["vtu"]).resolve(strict=True)
        if viewer == "fieldcraft":
            app, cli = (self.tools.get(k) for k in ("fieldcraft", "fieldcraft-cli"))
            if not (app and cli):
                raise ValueError("FieldCraft et son CLI avec import VTU sont nécessaires. "
                                 "Le VTU reste disponible dans ParaView.")
            if fitted:
                from fitted_study import open_editor

                open_editor(run, archive, app, self.tools["cli"])
                self.status("complete", "Étude IGA THB ouverte dans FieldCraft.", **self.study_data(last))
                return
            from native_fieldcraft_archive import export_archive

            if last.get("display_version") != 2:
                from native_result_view import export_result

                run = Path(last["folder"])
                with tempfile.TemporaryDirectory(dir=vtu.parent) as temp:
                    staged = Path(temp) / "fields.vtu"
                    export_result(vtu.parent, run / "feature.json", run / "job.json",
                                  last["engine"], output_path=staged)
                    vtu = vtu.with_name("fields-v2.vtu")
                    staged.replace(vtu)
                last = {**last, "display_version": 2, "vtu": str(vtu)}
            archive = vtu.parent / f"{last['engine']}-{Path(last['folder']).name}-v2.fieldcraft"
            if not archive.exists():
                with tempfile.TemporaryDirectory(dir=vtu.parent) as temp:
                    staged = Path(temp) / archive.name
                    export_archive(vtu, last, cli, staged)
                    staged.replace(archive)
            subprocess.Popen([str(app), str(archive)], cwd=archive.parent)
            self.record("complete", "Étude ouverte dans FieldCraft.", {
                **self.study_data(last), "fieldcraft_archive": str(archive),
            })
        elif viewer == "paraview":
            app = self.tools.get("paraview")
            if not app:
                raise ValueError("ParaView est indisponible sur ce poste.")
            subprocess.Popen([str(app), "--data=" + str(vtu)], cwd=vtu.parent)
            self.status("complete", "Ouverture du VTU dans ParaView.", **self.study_data(last))
        else:
            raise ValueError("Post-processeur inconnu.")

    @staticmethod
    def study_data(receipt):
        return {k: v for k, v in receipt.items()
                if k not in ("available", "engines", "state", "message")}

    def consume(self):
        if self.tools.get("cross-key") and (self.folder / "cross-request.json").exists():
            from canonical_crossing import consume
            return self.locked(lambda: consume(self.folder, self.tools["cross-key"]))
        if not any((self.folder / name).exists() for name in (REQUEST, OPEN)):
            return False
        return self.locked(self._consume_one)

    def _consume_one(self):
        for name, handler in ((REQUEST, self.solve), (OPEN, self.open)):
            path = self.folder / name
            processing = path.with_suffix(".processing")
            try:
                path.replace(processing)
            except FileNotFoundError:
                continue
            request = {}
            try:
                if processing.is_symlink() or not processing.is_file():
                    raise ValueError("Fichier de demande invalide.")
                payload = processing.read_bytes()
                request = json.loads(payload)
                if name == REQUEST and self.tools.get("fitted-only"):
                    from fitted_study import check_request

                    check_request(payload, identity(request)["study_id"])
                handler(request)
            except Exception as error:
                try:
                    meta = identity(request)
                except ValueError:
                    meta = {}
                if name == REQUEST:
                    if meta and self.receipt.is_file():
                        old = read_json(self.receipt)
                        if (
                            old.get("state") == "running"
                            and old.get("study_id") == meta["study_id"]
                        ):
                            meta = {
                                k: v
                                for k, v in old.items()
                                if k not in ("state", "available", "engines", "message")
                            }
                    if "folder" in meta:
                        timing = Path(meta["folder"]) / "timing.json"
                        if timing.is_file():
                            meta.update(read_json(timing))
                    self.record("failed", str(error), meta)
                elif self.receipt.exists():
                    last = read_json(self.receipt)
                    self.status(last["state"], f"Ouverture refusée. {error}", **self.study_data(last))
                else:
                    self.status("failed", str(error), **meta)
            finally:
                processing.unlink(missing_ok=True)
            return True
        return False
