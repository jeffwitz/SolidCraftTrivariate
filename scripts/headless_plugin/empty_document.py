#!/usr/bin/env python3
"""Create an empty SolidCraft document from a checked-in container fixture."""

import json
import sys
import zipfile
from pathlib import Path


root = Path(__file__).resolve().parents[2]
fixture = root / "plugins/solidcraft-trivariate/tests/sketch-only.sc"
target = Path(sys.argv[1]).resolve()

with zipfile.ZipFile(fixture) as source:
    container = source.read("container.json")
    document = json.loads(source.read("document.json"))

document["features"] = []
document["next_id"] = 1
document["name"] = "s4-step-acceptance"

target.parent.mkdir(parents=True, exist_ok=True)
with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as output:
    output.writestr("container.json", container)
    output.writestr("document.json", json.dumps(document, separators=(",", ":")))
