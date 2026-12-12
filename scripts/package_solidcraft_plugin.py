"""Build the installable ZIP from the same manifest and component checked by the host."""
from check_native_plugin_policy import check_manifest

import argparse
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


def design_ribbon(manifest):
    labels = {"extrude": "Extrusion", "fillet": "Congé", "chamfer": "Chanfrein", "publish-dimensions": "Publier les cotes", "refresh-dimensions": "Actualiser"}
    fields = {"source_feature_id": "Esquisse (0 = dernière)", "target_body": "Corps cible",
              "height_mm": "Profondeur (mm)", "operation": "Opération sur la matière",
              "radius_mm": "Rayon (mm)", "distance_mm": "Distance (mm)", "selection": "Arêtes"}
    choices = {"auto": "Automatique", "add": "Ajouter de la matière",
               "cut": "Enlever de la matière", "new": "Nouveau corps"}
    by_name = {e["name"]: e for e in manifest["runtime"]["entries"]}
    entries = []
    for name, label in labels.items():
        entry = by_name[name]
        entry["slots"] = [{"kind": "ribbon", "name": "Sketch", "label": label}]
        schema = entry["input_schema"]
        schema["title"] = label
        for key, prop in schema["properties"].items():
            if key in fields:
                prop["title"] = fields[key]
            if key == "operation":
                prop.pop("enum", None)
                prop["oneOf"] = [{"const": v, "title": t} for v, t in choices.items()]
        entries.append(entry)
    entries.extend(entry for entry in by_name.values() if entry["name"].startswith("simulation-"))
    manifest["runtime"]["entries"] = entries


def package(staged, destination, guest_ms=None, fuel=None, design=False):
    manifest_bytes = (staged / "plugin.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    check_manifest(manifest)
    if guest_ms is not None:
        if guest_ms <= 0:
            raise ValueError("the guest time ceiling must be positive")
        manifest["runtime"]["limits"]["deadline_ms"] = guest_ms
    if fuel is not None:
        if fuel <= 0:
            raise ValueError("the fuel ceiling must be positive")
        manifest["runtime"]["limits"]["fuel"] = fuel
    if design:
        design_ribbon(manifest)
    if guest_ms is not None or fuel is not None or design:
        manifest_bytes = (json.dumps(manifest, indent=2) + "\n").encode()
    module = manifest["runtime"]["module"]
    if Path(module).name != module:
        raise ValueError("the release component must be at the package root")
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / f"{manifest['id']}-{manifest['version']}.zip"
    files = [staged / "plugin.json", staged / module, *sorted((staged / "icons").glob("*.svg"))]
    with ZipFile(target, "w") as archive:
        for file in files:
            entry = ZipInfo(file.relative_to(staged).as_posix(), (1980, 1, 1, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            contents = manifest_bytes if file.name == "plugin.json" else file.read_bytes()
            archive.writestr(entry, contents, compress_type=ZIP_DEFLATED, compresslevel=9)
        notice = Path(__file__).resolve().parents[1] / "plugins/solidcraft-trivariate/wit/SOLIDCRAFT-NOTICE.txt"
        entry = ZipInfo("SOLIDCRAFT-NOTICE.txt", (1980, 1, 1, 0, 0, 0))
        entry.create_system = 3
        entry.external_attr = 0o100644 << 16
        archive.writestr(entry, notice.read_bytes(), compress_type=ZIP_DEFLATED)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--guest-ms", type=int, help="override this package's requested guest budget")
    parser.add_argument("--fuel", type=int, help="override this package’s requested instruction budget")
    parser.add_argument("--design-ribbon", action="store_true", help="French native design ribbon and Simulation workspace")
    args = parser.parse_args()
    print(package(args.staged, args.destination, args.guest_ms, args.fuel, args.design_ribbon))
