"""Frozen crossing campaign. Do not run with assertions disabled."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

from src.exact.box_bounds import certify
from crossing import emit
from envelope import envelope
from facecheck import Incidence, kind
from oracle import area, measure, reference
from profiles import Q, read
from rails import ROOT
from shell import option

OUT = ROOT / "build/recipe-cross-web/named"
SOURCE = ROOT / "docs/results/opening-bevel-fit/inputs.zip"


def name(stock, item, tag):
    op, walls, through, lateral = stock.lineage
    t = kind(tag)
    if t in ("base", "top"):
        return [t, op]
    if t == "floor":
        return [t, lateral]
    if t == "round":
        _, side, pos, _ = item.key
        if item.key[0] == "rim-x":
            idx = 1 if side else 3
        else:
            idx = 2 if pos > 0 else 0
        return [t, op, walls[idx]]
    if t in ("front", "back", "end"):
        idx = {"front": 0, "back": 2, "end": 1 if item.key[1] else 3}[t]
        return [t, op, walls[idx]]
    return [t, through if t == "through" else lateral, tag[1], str(tag[2]), str(tag[3])]


def record(stock, item, proof):
    return dict(
        cell=item.key,
        degree=[n - 1 for n in item.net.shape[:3]],
        controls=[[str(v) for v in p] for p in item.net.reshape(-1, 4)],
        boundary=[
            [a, i, *name(stock, item, t)] for (a, i), t in sorted(item.boundary.items())
        ],
        det_lower=str(proof[0]),
        kappa_squared_upper=str(proof[1]),
        leaves=proof[2],
    )


def alternative(candidate, item):
    if candidate is not None or not item.turn:
        return candidate
    if {kind(t) for t in item.boundary.values()} != {"lateral", "through"}:
        return None
    try:
        return option(item)
    except ValueError:
        return None


def world(item):
    # Proper cyclic frame (x,y,z)->(z,x,y) and translation. We evaluate
    # the scaled geometry in this frame, not just its AABB.
    a = item.net[..., [2, 0, 1, 3]].copy()
    a[..., :3] += a[..., 3:] * np.array([11, -17, 3])
    return a


def complete(stock, bevel, destination, move):
    inc = Incidence()
    orders = Counter()
    hashes = sha256()
    alt = None
    worst = condition = leaves = 0
    scale = 1
    minimum = None
    vol = []
    limit = None
    if move:
        base = emit(stock.moved(Q(2)), bevel)
    with (
        destination.open("wb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=3
        ) as stream,
    ):
        for item in emit(stock, bevel):
            assert len(vol) < 30000 and min(item.net.shape) >= 3
            if move:
                before = next(base)
                assert before.key == item.key and before.boundary == item.boundary
                assert np.array_equal(
                    world(item),
                    world(
                        replace(
                            before, net=before.net * np.array([Q(1, 2)] * 3 + [Q(1)])
                        )
                    ),
                )
            proof = certify(item.net)
            if move:
                assert min(item.net[..., 3].flat) > 0
            assert proof[0] > 0 and proof[1] <= 2500
            inc.add(item)
            alt = alternative(alt, item)
            line = (
                json.dumps(record(stock, item, proof), separators=(",", ":")) + "\n"
            ).encode()
            hashes.update(line)
            stream.write(line)
            orders[tuple(n - 1 for n in item.net.shape[:3])] += 1
            v, k, s = measure(world(item) if move else item.net, proof)
            vol.append(v)
            condition = max(condition, k)
            scale = min(scale, s)
            if proof[1] > worst:
                worst = proof[1]
                limit = item.key
            minimum = proof[0] if minimum is None else min(minimum, proof[0])
            leaves += proof[2]
    if move:
        assert next(base, None) is None
    assert alt and len(vol) + 6 <= 30000
    total = len(vol)
    counts, rims = inc.close()
    seams = envelope(inc, stock, rims, bevel)
    assert 2 * inc.pairs + sum(counts.values()) == 6 * total
    floor = fsum(
        area(f) for _, tag, f, _ in inc.external.values() if kind(tag) == "floor"
    )
    return dict(
        hexes=total,
        paired_faces=inc.pairs,
        boundary=counts,
        seam_loops=seams,
        degrees={"x".join(map(str, k)): n for k, n in sorted(orders.items())},
        lower_det=float(minimum),
        upper_kappa=sqrt(worst),
        limiting_cell=limit,
        sampled_kappa=condition,
        sampled_scaled_min=scale,
        proof_leaves=leaves,
        volume=fsum(vol),
        floor_area=floor,
        alternative=alt,
        sha256=hashes.hexdigest(),
    )


def run(label):
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert (
        sha256(SOURCE.read_bytes()).hexdigest()
        == "e55c9026f881becd3771a49cc1960129182cbe252902bb19794a61227895dc68"
    )
    stock = read(SOURCE)
    edits = {"depth": Q(1, 4), "longer": Q(3, 8), "shorter": Q(-1, 8)}
    if label in edits:
        stock = replace(
            stock, floor=stock.floor + edits[label] * (stock.bounds[3] - stock.floor)
        )
    if label == "motion":
        stock = stock.moved(Q(1, 2))
    out = OUT if label == "named" else ROOT / "build/recipe-cross-web" / label
    out.parent.mkdir(exist_ok=True, parents=True)
    ref = reference(stock)
    with TemporaryDirectory(dir=out.parent) as tmp:
        report = dict(reference=ref)
        for b, key in [(False, "before"), (True, "after")]:
            target = Path(tmp) / f"{key}.jsonl.gz"
            state = complete(stock, b, target, label == "motion")
            print(label, key, state, flush=True)
            assert abs(state["volume"] / ref[key] - 1) < 0.0001
            assert abs(state["floor_area"] / ref["floor"] - 1) < 0.0001
            report[key] = state
        delta = report["before"]["volume"] - report["after"]["volume"]
        assert abs(delta / ref["wedge"] - 1) < 0.005
        report.update(removed=delta, winner="direct")
        out.mkdir(exist_ok=True)
        for path in Path(tmp).iterdir():
            path.replace(out / path.name)
        (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        print(label, "pass", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "case", choices=["named", "depth", "motion", "longer", "shorter"]
    )
    run(parser.parse_args().case)
