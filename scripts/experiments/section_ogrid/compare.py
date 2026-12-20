"""Diagnostic experiment. Not a general annular mesher."""

import json
from pathlib import Path
import sys
from hashlib import sha256
from section import plane
from construct import construct
from quality import audit


def compare(name):
    root = (
        Path(__file__).resolve().parents[3]
        / "docs/results/curved-hex-inventory/feature"
    )
    if (
        sha256(Path("feature.json").read_bytes()).hexdigest()
        != json.loads((root / "summary.json").read_text())["sha256"]
    ):
        raise ValueError("wrong body")
    old = plane(name)
    a, r = audit(old)
    print(name, "native", a, flush=True)
    data = dict(native=a, records=r)
    try:
        new = construct(old)
        b, s = audit(new)
        print(name, "ring", b, flush=True)
        data.update(ring=b, ring_records=s)
        gates = dict(
            orientation=not (set(b["states"]) - {"proved", "uncapped"}),
            area=abs(a["area"] / b["area"] - 1) <= 1e-9,
            area_cap=b["proved_area"] >= 0.95 and b["proved_area"] >= a["proved_area"],
            cell_cap=b["proved"] - a["proved"] >= 0.10,
            extraordinary=b["interior_extraordinary"] <= a["interior_extraordinary"],
            budget=b["count"] <= 1.25 * a["count"],
        )
        data.update(gates=gates, passed=all(gates.values()))
    except ValueError as e:
        print("refused", e)
        data.update(refusal=str(e), passed=False)
    Path(name + "-section.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    for name in sys.argv[1:]:
        compare(name)
