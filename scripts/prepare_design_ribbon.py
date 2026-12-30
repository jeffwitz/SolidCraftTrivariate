"""Install the French native design ribbon in a separate, persistent desktop profile."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from solidcraft_compact_profile import seed


def prepare(package, profile, companion, *, handoff=False, standard=False):
    profile, companion = profile.resolve(), companion.resolve()
    data, settings = profile / "donnees", profile / "reglages"
    for folder in (data, settings, companion):
        folder.mkdir(parents=True, exist_ok=True)
    if not handoff and not standard:
        seed(settings, update_ribbon=True, show_model=True)
    env = dict(os.environ, XDG_DATA_HOME=str(data), SOLIDCRAFT_SETTINGS_DIR=str(settings))

    def command(name, params):
        result = subprocess.run(
            ["solidcraft-cli", "--keep-plugin-approvals", "exec", name, json.dumps(params)],
            env=env, text=True, capture_output=True, check=True,
        )
        return json.loads(result.stdout)

    review = command("plugin.install", {"path": str(package.resolve()), "dry_run": True, "replace": True})
    permission = review["permissions"]
    expected = {"name": "companion", "read": not handoff, "write": True}
    identity = "solidcraft-fieldcraft" if handoff else "solidcraft-trivariate"
    if (review["id"] != identity or permission["command_groups"] != ["file"]
            or permission["files"] != [expected] or permission.get("net")):
        raise ValueError("Unexpected permissions in the design ribbon package")
    current = command("plugin.grants", {})["grants"]
    granted = dict(name="companion", folder=str(companion), read=not handoff, write=True)
    if not any(g["id"] == review["id"] and g["status"] == "current"
               and g["package_hash"] == review["approval"] and g["folders"] == [granted]
               and g["command_groups"] == ["file"] for g in current):
        command("plugin.install", {
            "path": str(package.resolve()), "replace": True, "approval": review["approval"],
            "archive": review["archive"], "approve": {
                "command_groups": ["file"], "folders": [dict(expected, path=str(companion))]},
        })
    return review["archive"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("profile", type=Path)
    parser.add_argument("companion", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--fieldcraft-handoff", action="store_true")
    modes.add_argument("--with-fieldcraft", type=Path, metavar="HANDOFF_ZIP",
                       help="Install both commands on the normal Model ribbon in a fresh paired profile.")
    args = parser.parse_args()
    if args.with_fieldcraft:
        transfer = args.profile.resolve() / "companion"
        volumes = args.companion.resolve()
        if (transfer.resolve() != transfer or volumes.is_relative_to(transfer)
                or transfer.is_relative_to(volumes)):
            parser.error("Use separate private directories for geometry and the paired companion.")
        print(prepare(args.package, args.profile, volumes, standard=True))
        print(prepare(args.with_fieldcraft, args.profile, transfer, handoff=True))
    else:
        print(prepare(args.package, args.profile, args.companion, handoff=args.fieldcraft_handoff))
