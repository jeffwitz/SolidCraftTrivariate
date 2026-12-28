"""One fixed transfer, one larger uniform control, two cubic reference meshes."""

import csv
import json
from pathlib import Path
import sys
from cycle import run
from cycle_report import compare
from independent_layout import verify_body, layout


def read(k, tag):
    return json.loads(Path(f"{k}-{tag}.json").read_text())


def series(k):
    ref = read(k, "fem-probe-1.5")
    regions = {"cycle": slice(48), "holes": slice(48, None)}
    regions.update({f"side{i + 1}": slice(i * 12, (i + 1) * 12) for i in range(4)})
    for tag in [
        "fem-probe-2.0",
        "fem-probe-1.5",
        "transfer-4-8",
        "transfer-4-12",
        "transfer-6-8",
        "uniform-8-8",
    ]:
        row = compare(k, tag, read(k, tag), ref, regions)
        if tag in ("transfer-6-8", "transfer-4-12"):
            row["variation"] = 100 * abs(
                read(k, "transfer-4-8")["work"] / row["work"] - 1
            )
        yield row


if __name__ == "__main__":
    if sys.argv[1] == "report":
        rows = [r for k in sys.argv[2:] for r in series(k)]
        with open("independent.csv", "w") as out:
            w = csv.DictWriter(
                out, fieldnames=[*rows[0], "variation"], lineterminator="\n"
            )
            w.writeheader()
            w.writerows(rows)
    else:
        k = sys.argv[1]
        verify_body(k)
        print(k, layout(k)["order"], flush=True)
        for n, mode, q in [
            (4, "transfer", 8),
            (4, "transfer", 12),
            (6, "transfer", 8),
            (8, "uniform", 8),
        ]:
            run(k, n, 3, mode, q)
