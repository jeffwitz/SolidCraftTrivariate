"""Known-history integration case; positions below are post-construction probes only."""

import json
from pathlib import Path
import numpy as np
from history import parse, fixture, require
from space import Space
from elastic_turn import loaded
from audit_sector import boundaries, witness, contacts


PROBE = np.array([-9.49499, -23.5124644567, 21.6213565875])
MAT = dict(young_mpa=70000.0, poisson=0.33)


def run():
    s = Space(parse(*fixture()), 1.0)
    record = dict(probe=witness(s, PROBE), errors_mm=boundaries(s), orders=[])
    require(max(record["errors_mm"].values()) < 0.001, "sampled tool discrepancy")
    print(record, flush=True)
    for q in (5, 7):
        U, m = loaded(s, q, MAT)
        m["stress_jump_mpa"] = contacts(s, U, MAT)
        print(m, flush=True)
        record["orders"].append(m)
        np.save(f"field{q}.npy", U)
    Path("sector.json").write_text(json.dumps(record, allow_nan=False, indent=2))


if __name__ == "__main__":
    run()
