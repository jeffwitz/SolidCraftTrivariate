"""Collect frozen local proofs and report, never edit an input or a solver."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from pathlib import Path
import json
import sys
import numpy as np
import bounds
import readback
from topology import box, compare, components, faces

ARCHIVE = Path(__file__).resolve().parents[3] / "docs/results/opening-bevel-fit"


def load(line):
    kind, limits, deg, controls, name = line.rstrip("\n").split("\t", 4)
    domain, source = map(box, json.loads(limits))
    if not all(a <= left < r <= b for (left, r), (a, b) in zip(domain, source)):
        raise ValueError("bad restriction")
    return dict(
        native_parent_id=name,
        domain=domain,
        source=source,
        map_class=kind,
        degrees=json.loads(deg),
        net=json.loads(controls),
    )


def audit(item):
    c, p = item
    domain, source = c["domain"], c["source"]
    scale = [(r - left) / (b - a) for (left, r), (a, b) in zip(domain, source)]
    net = np.array(c.pop("net"), object).reshape(*(d + 1 for d in c["degrees"]), 4)
    c["proofs"] = bounds.classify(net, c["map_class"], scale, domain == source)
    c["diagnostic"] = readback.check(p, domain, source, net, c["proofs"])
    return c


def report(cells, links, cap):
    records = [c["proofs"][cap] for c in cells]
    states, counts = compare(records, links)
    groups = components([i for i, r in enumerate(records) if "n" not in r], links)
    summary = dict(
        actions=dict(Counter(r["action"] for r in records)),
        repair=dict(Counter(r["reason"] for r in records if "reason" in r)),
        local_children=sum(prod(r["n"]) for r in records if "n" in r),
        pairs=counts,
        unresolved_components=[len(g) for g in groups],
    )
    return summary, states, groups


def run(name):
    raw = Path(name + ".json").read_bytes()
    stamp = sha256(raw).hexdigest()
    if (
        f"{stamp}  {name}.json"
        not in (ARCHIVE / "inputs.sha256").read_text().splitlines()
    ):
        raise ValueError("unexpected input")
    replay = json.loads(Path(name + ".audit.json").read_text())
    if (
        not replay["definition_reproduces_body"]
        or replay["revision"] != "sha256:" + stamp
    ):
        raise ValueError("replay did not reproduce body")
    body = json.loads(raw)["body"]
    parents = {p["id"]: p for p in body["parents"]}
    cells = [load(s) for s in Path(name + ".tsv").read_text().splitlines()]
    keys = {(c["native_parent_id"], c["domain"]) for c in cells}
    if len(keys) != len(cells) or set(parents) != {n for n, _ in keys}:
        raise ValueError("parent/cell identity")
    links, boundary = faces(body, cells)
    info = dict(
        sha256=stamp,
        body=replay["body_digest"],
        parents=len(parents),
        cells=len(cells),
        classes=dict(Counter(c["map_class"] for c in cells)),
        wider_sources=sum(c["domain"] != c["source"] for c in cells),
        contacts=len(links),
        exterior=len(boundary),
        regions=len(body["boundary_regions"]),
    )
    if name == "feature":
        if (len(parents), len(cells), len(links), info["classes"]) != (
            115,
            990,
            2190,
            json.loads((ARCHIVE / "classes.json").read_text()),
        ):
            raise ValueError("corpus mismatch")
        info["witness_differences"] = readback.historical(
            parents,
            cells,
            json.loads((ARCHIVE / "distortion.json").read_text()),
            json.loads((ARCHIVE / "metrics.json").read_text()),
        )
    print(info, flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        cells = list(
            pool.map(
                audit, [(c, parents[c["native_parent_id"]]) for c in cells], chunksize=8
            )
        )
    info["max_relative_j_error"] = max(
        c["diagnostic"]["relative_j_error"] for c in cells
    )
    for cap in bounds.CAPS:
        rec, states, groups = report(cells, links, cap)
        info[str(cap)] = rec
        if cap == 50:
            ledger = dict(links=links, status=states, boundary=boundary, groups=groups)
    out = Path(name)
    out.mkdir(exist_ok=True)
    for key, rows in [("cells", cells), *ledger.items()]:
        (out / (key + ".jsonl")).write_text(
            "".join(json.dumps(r, default=encode, allow_nan=False) + "\n" for r in rows)
        )
    summary = json.dumps(info, indent=2, allow_nan=False) + "\n"
    (out / "summary.json").write_text(summary)
    print(summary)


def encode(x):
    if isinstance(x, Q):
        return str(x)
    raise TypeError(type(x))


if __name__ == "__main__":
    run(sys.argv[1])
