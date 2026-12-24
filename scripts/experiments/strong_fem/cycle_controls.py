"""Additional M comparisons, isolated from the primary series."""

import csv
import json
from pathlib import Path
from cycle_report import compare


def read(tag):
    return json.loads(Path(f"M-{tag}.json").read_text())


def controls():
    for ref, labels in [
        ("fem-2-6", ["uniform-8-8", "transfer-6-8"]),
        ("fem-probe-2.0", ["uniform-8-8", "transfer-6-8"]),
        ("fem-probe-1.5", ["fem-probe-2.0", "transfer-6-8"]),
    ]:
        for label in labels:
            yield dict(reference=ref, **compare("M", label, read(label), read(ref)))


if __name__ == "__main__":
    rows = list(controls())
    with open("controls.csv", "w") as out:
        w = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
