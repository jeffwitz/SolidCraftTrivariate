"""Install the French native design ribbon in a separate, persistent desktop profile."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from solidcraft_compact_profile import seed


def prepare(package, profile, companion, *, handoff=False):
    profile, companion = profile.resolve(), companion.resolve()
    data, settings = profile / "donnees", profile / "reglages"
    for folder in (data, settings, companion):
        folder.mkdir(parents=True, exist_ok=True)
    if not handoff:
        seed(settings, update_ribbon=True)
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
    parser.add_argument("--fieldcraft-handoff", action="store_true")
    args = parser.parse_args()
    print(prepare(args.package, args.profile, args.companion, handoff=args.fieldcraft_handoff))
