"""Build from history only. Gate both solvers on independent STEP checks."""

import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from cross_body import assemble
from spline_cases import commands
from spline_geometry import parse, sections


def build(k):
    history = commands(k)
    d = parse(history)
    Path(k + ".native.json").write_text(json.dumps(assemble(d, sections)))
    Path(k + ".commands.json").write_text(json.dumps(history))
    subprocess.run(
        [
            "solidcraft-cli",
            "run",
            k + ".commands.json",
            "--save",
            k + ".sc",
            "--out",
            k + ".step",
            "--json-out",
            k + ".metrics.json",
        ],
        check=True,
    )


def verify(k):
    from netgen.occ import OCCGeometry

    def read(s):
        return json.loads(Path(k + s).read_text())

    history = commands(k)
    d = parse(history)
    assert history == read(".commands.json") and read(".native.json") == assemble(
        d, sections
    )
    m = read(".material.json")
    host = read(".metrics.json")["bodies"]
    assert len(host) == 1 and host[0]["closed"]
    assert m["missing"] == m["extra"] == 0 and np.allclose(
        *m["bbox"], rtol=0, atol=1e-8
    )
    # FreeCAD's default volume integration can underintegrate periodic faces.
    # Keep both raw values. Independently integrate the two exchanged solids.
    volumes = [
        OCCGeometry(k + suffix).shape.mass for suffix in [".step", ".native.step"]
    ]
    for v in volumes + [host[0]["volume_mm3"]]:
        if abs(v / d["V"] - 1) >= 1e-6:
            raise ValueError(("volume mismatch", v, d["V"]))
    d["volumes"] = volumes
    return d


if __name__ == "__main__":
    for key in sys.argv[1:]:
        build(key)
