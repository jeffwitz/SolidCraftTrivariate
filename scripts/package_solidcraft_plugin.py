"""Build the installable ZIP from the same manifest and component checked by the host."""
from check_native_plugin_policy import check_manifest

import argparse
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


def package(staged, destination, guest_ms=None, fuel=None):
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
    if guest_ms is not None or fuel is not None:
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
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--guest-ms", type=int, help="override this package's requested guest budget")
    parser.add_argument("--fuel", type=int, help="override this package’s requested instruction budget")
    args = parser.parse_args()
    print(package(args.staged, args.destination, args.guest_ms, args.fuel))
