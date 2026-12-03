#!/usr/bin/env python3
"""Replay every final solid in a saved SolidCraft deliverable using the native kernel."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from check_solidcraft_embedded_edges import verify_displayed_operand


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("document", type=Path)
    parser.add_argument("--kernel", required=True, type=Path, help="kernel CLI built from the delivery revision")
    args = parser.parse_args()
    queries = ["model.body_features", "timeline.export_script"]
    request = {"commands": [{"command": name, "params": {}} for name in queries]}
    path = args.document.resolve(strict=True)
    # Inspect the on-disk document in a separate process, leaving the editor untouched.
    reply = subprocess.run(["solidcraft-cli", "run", "-", "--in", path, "--results"],
                           input=json.dumps(request), text=True, capture_output=True)
    if reply.returncode:
        raise SystemExit(reply.stderr)
    inventory, timeline = json.loads(reply.stdout)
    bodies = inventory["bodies"]
    if not bodies or timeline.get("omitted"):
        raise SystemExit("Empty result or incomplete feature history")
    try:
        for body in bodies:
            verify_displayed_operand(body, timeline["script"]["commands"], args.kernel.resolve(strict=True))
    except (AssertionError, KeyError, ValueError, RuntimeError) as error:
        raise SystemExit(f"Native delivery refused: {error}") from error
    print(f"{path.name}: {len(bodies)} native bodies verified, sha256={hashlib.sha256(path.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
