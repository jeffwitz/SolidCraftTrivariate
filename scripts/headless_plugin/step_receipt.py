#!/usr/bin/env python3
"""Write a reproducibility manifest for one isolated S4 host run."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path


root = Path(__file__).resolve().parents[2]
workspace = Path(sys.argv[1]).resolve()
exit_code = int(sys.argv[2])


def command(*args):
    result = subprocess.run(args, capture_output=True, text=True, check=False)
    return (result.stdout or result.stderr).strip()


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


files = {}
for path in sorted(workspace.rglob("*")):
    if path.is_file() and path.name != "receipt.json":
        files[str(path.relative_to(workspace))] = digest(path)

manifest = {
    "source_revision": command("git", "-C", str(root), "rev-parse", "HEAD"),
    "source_dirty": bool(command("git", "-C", str(root), "status", "--porcelain")),
    "solidcraft_cli": command("solidcraft-cli", "--version"),
    "rustc": command("rustc", "--version"),
    "wasm_tools": command(sys.argv[3], "--version") if len(sys.argv) > 3 and sys.argv[3] else None,
    "exit_code": exit_code,
    "artifacts_sha256": files,
}
(workspace / "receipt.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(json.dumps(manifest, indent=2))
