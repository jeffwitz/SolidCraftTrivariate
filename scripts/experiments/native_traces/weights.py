"""Audit weights on the exposed two-height replays. No mechanical solve."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from native import build
from ties import match, Nodes


def counts(path):
    body = json.loads(path.read_text())
    if any(max(p["degrees"]) > 2 for p in body["parents"]):
        raise ValueError(f"{path}: outside quadratic audit")
    plan, h, _ = build(body, 1, False)
    result = Counter()
    records = match(body, plan, h, Nodes())
    for pair, (_, weights, nested) in zip(body["interfaces"], records, strict=True):
        a, b = [pair[k]["parent"].split("/")[0] for k in ("first", "second")]
        group = "inside" if a == b else "between"
        result[group] += 1
        result[group + "_incompatible"] += int(not weights)
        result[group + "_nonnested"] += int(not nested)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("replay", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    names = sorted(
        p.name.removesuffix(".body.json")
        for p in args.replay.glob("*.body.json")
        if not p.name.endswith("_placed.body.json")
    )
    if not names:
        raise ValueError("empty replay")

    def audit(name):
        run = subprocess.run(
            [
                args.binary,
                args.replay / (name + ".json"),
                args.output / name,
                "--aligned",
            ],
            text=True,
            capture_output=True,
        )
        if run.returncode:
            if run.returncode != 1 or not run.stderr.startswith("Error: "):
                raise RuntimeError(run.stderr)
            return name, run.stderr.strip(), None
        return (
            name,
            "ok",
            [
                counts(folder / (name + ".body.json"))
                for folder in (args.replay, args.output)
            ],
        )

    totals = [Counter(), Counter()]
    accepted = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name, status, delta in pool.map(audit, names):
            print(name, status, delta, flush=True)
            if delta is not None:
                accepted += 1
                for c, d in zip(totals, delta):
                    c.update(d)
    print(
        json.dumps(
            dict(
                inputs=len(names),
                accepted=accepted,
                paired_before=totals[0],
                paired_after=totals[1],
            ),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
