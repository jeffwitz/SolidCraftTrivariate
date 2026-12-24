"""Additional B2 size diagnostic. Keep separate from original grids."""

from shoulder import COUNTS, run
from shoulder_report import metrics, change
from pathlib import Path
import json
import csv


def read(label):
    return json.loads(Path(f"B2-{label}.json").read_text())


rows = []
for route, counts in [("tiles", (6, 4, 4)), ("matched", (4, 4, 5))]:
    COUNTS[route].append(counts)
    run("B2", route, 2, "both", 8)
    tag = route + "-2-both-8"
    m = metrics(read(tag), read("fem-2-0.45"))
    previous = read(route + "-1-both-8")
    rows.append(
        dict(series=tag, **m, budget_change=change(previous["work"], m["work"]))
    )
with open("shoulder-size.csv", "w") as out:
    w = csv.DictWriter(out, fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)
