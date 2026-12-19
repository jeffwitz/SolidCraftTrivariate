import json
from pathlib import Path
import numpy as np
from rings import Ring


def main():
    out = {}
    fields = {}
    for key, c, ratio, imposed in [
        ("P", 15.0, 1.0, False),
        ("D", 15.0, 10.0, True),
        ("H", 16.0, 5.0, True),
    ]:
        ring = Ring(c, ratio, imposed)
        for q in (6, 9):
            forms = ring.forms(q)
            for hybrid in (False, True):
                tag = f"{key}{q}" + ("band" if hybrid else "bulk")
                fields[tag], out[tag] = ring.solve(forms, hybrid)
                print(tag, out[tag], flush=True)
    np.savez("rings.npz", **fields)
    Path("raw.json").write_text(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
