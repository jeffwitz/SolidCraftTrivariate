"""Held-fixed displacements on the two graded reference meshes."""

from pathlib import Path
import json
import numpy as np
from trace_audit import audit
from transfer import solve
from transfer_check import read, relative, sample, shelf_field
from probe import iga, probes


def compare():
    name = "shelf-graded"
    cfg = read(name)
    assert cfg["source"] == read("transfer-end-12-6")["source"]
    out = dict(trace=audit("end", 12, True))
    data = probes("step", "cubic")
    ids, u, _, fresh, xyz, station, _ = iga(name, data)
    interior = fresh & (data[ids, 6] == 5)
    for h in (0.75, 0.6):
        ref = dict(np.load(f"graded-{h}.npz"))
        assert ref["inside"].all()
        U, _ = sample("end", ref, ids, station, xyz)
        base = shelf_field(name, ref["P"][-125:])
        out[h] = dict(
            shelf_pct=relative(base, ref["U"][-125:]),
            displacement_pct=relative(u[interior], U[interior]),
            energy_pct=100 * abs(cfg["energy"] / read(f"graded-{h}")["energy"] - 1),
        )
    print(out)
    Path("shelf-graded-report.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    solve("end", 12, 6, True)
    compare()
