"""Exact affine image of the contracting example, never a new topology."""

from parts import cad, part
import json
from pathlib import Path

cad("M3", part("M3"))
for suffix in ["tiles", "0.body"]:
    data = json.load(open("M." + suffix + ".json"))
    arrays = (
        [p["controls"] for p in data["parents"]]
        if suffix == "0.body"
        else [p["net"] for p in data[0]]
    )
    for array in arrays:
        for ctrl in array:
            for i in range(len(ctrl)):
                if i != 1:
                    ctrl[i] *= 2
    Path("M3." + suffix + ".json").write_text(json.dumps(data))
