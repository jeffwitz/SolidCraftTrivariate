"""Check both failed coordinate-only tests and the actual one-sided API sample."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from host_trace import TRACE
from ledger import HERE, read, rows, sha
from records import dump
from shoulder import launch, CASE, REACH
from stored_points import check as coordinates
from stress import principal, tensor
from summarise import write_csv


def matching(x, y):
    a, b = map(lambda v: np.asarray(v, dtype=float), (x, y))
    if (
        a.shape != b.shape
        or not np.isfinite(a).all()
        or not np.isfinite(b).all()
        or not np.allclose(a, b, rtol=1e-7, atol=1e-8)
    ):
        raise ValueError(f"unmatched recorded reading {x}, {y}")
    return float(np.max(np.abs(a - b)))


def execute(tools, original, out):
    manifest = read(tools / "trace.json")
    if manifest["reference"] != sha(tools / "fieldcraft_case") or manifest[
        "executable"
    ] != sha(tools / TRACE):
        raise ValueError("use the paired trace build")
    name = CASE["name"]
    with tempfile.TemporaryDirectory(dir=out) as folder:
        step = Path(folder) / (name + ".step")
        case = HERE / "cases" / (name + ".json")
        child = subprocess.run(
            [tools / TRACE, case, original / (name + ".fc"), step],
            cwd=folder,
            capture_output=True,
            text=True,
            timeout=2400,
        )
        if child.returncode:
            raise RuntimeError(child.stderr[-2000:] or f"exit {child.returncode}")
        observations = [
            json.loads(line.removeprefix("FEMPROBE "))
            for line in child.stderr.splitlines()
            if line.startswith("FEMPROBE ")
        ]
        records = [json.loads(line) for line in child.stdout.splitlines()]
        actual = sha(step)
    width = len(CASE["points"])
    if len(observations) != len(CASE["iga"]) * width or actual != sha(
        original / (name + ".step")
    ):
        raise ValueError("missing trace or changed STEP")
    dump(
        out / "host.json",
        dict(records=records, addresses=observations, step=actual, build=manifest),
    )


def readings(raw, original):
    host = read(raw / "host/host.json")
    size = len(CASE["points"])
    records = rows(original / "records.jsonl")
    if host["records"][0] != records[0] or host["step"] != sha(
        original / (CASE["name"] + ".step")
    ):
        raise ValueError("unexpected diagnostic geometry")
    if len(host["addresses"]) != len(CASE["iga"]) * size:
        raise ValueError("missing host address")
    tests = zip(CASE["iga"], records[1:], host["records"][1:], strict=True)
    for i, (label, old, new) in enumerate(tests):
        for k in ("case", "spacing", "resolve", "step", "unknowns", "parents", "spans"):
            if new[k] != old[k] or label.get(k, new[k]) != new[k]:
                raise ValueError(f"changed {k}")
        matching(new["energy"], old["energy"])
        for a, b in zip(new["points"], old["points"], strict=True):
            for name in ["at", "stress", "displacement"]:
                matching(a[name], b[name])
        addresses = host["addresses"][i * size : (i + 1) * size]
        yield i, label, old, addresses


def check(raw, original):
    results = []
    for i, label, fc, trace in readings(raw, original):
        name = f"original-{i}.json"
        replay = read(raw / "host" / name)
        source = read(raw / "stored" / name)
        if (
            replay["free"] != fc["unknowns"]
            or replay["missing"]
            or any(replay[k] != v for k, v in label.items())
        ):
            raise ValueError("wrong field or missing observations")
        matching(replay["energy"], fc["energy"])
        for t, (point, address, host, probe, unlabelled) in enumerate(
            zip(
                CASE["points"],
                trace,
                fc["points"],
                replay["direct"],
                source["direct"],
                strict=True,
            )
        ):
            x, reach, p, uvw = address
            if (
                not 0 < reach < math.inf
                or not math.dist(x, point) <= REACH
                or not math.dist(point, probe["at"]) <= REACH
                or not math.dist(probe["at"], x) <= reach
                or [p, *uvw] != replay["addresses"][t]
                or p != probe["parent"]
                or uvw != probe["uvw"]
            ):
                raise ValueError("the direct probe left the host address")
            du = matching(probe["displacement"], host["displacement"])
            ds = matching(probe["stress"], host["stress"])
            a, b = principal(tensor([r["stress"] for r in (host, probe)]))
            if not abs(a - b) <= 0.01:
                raise ValueError("the same parent did not reproduce principal stress")
            results.append(
                dict(
                    setting=i,
                    angle=5 * (t + 1),
                    unknowns=replay["free"],
                    parent_host=p,
                    parent_stored=unlabelled["parent"],
                    coordinate_change_mm=math.dist(point, x),
                    reach_mm=reach,
                    maximum_component_error_MPa=ds,
                    maximum_displacement_error_mm=du,
                    principal_error_MPa=abs(a - b),
                )
            )
    return results


def report(raw, original):
    direct = check(raw, original)
    failed = coordinates(raw, original / "records.jsonl")

    def assess(key):
        values = [float(v[key]) for v in failed]
        return dict(
            limit_MPa=0.01,
            status="failed" if max(values) > 0.01 else "passed",
            count_above=sum(x > 0.01 for x in values),
            maximum_MPa=max(values),
        )

    return direct, dict(
        analytic=assess("raw_discrepancy_MPa"),
        stored=assess("same_input_discrepancy_MPa"),
        host_selected=dict(
            status="passed",
            count=len(direct),
            max_principal_MPa=max(r["principal_error_MPa"] for r in direct),
            max_component_MPa=max(r["maximum_component_error_MPa"] for r in direct),
            max_displacement_mm=max(r["maximum_displacement_error_mm"] for r in direct),
            different_parents=sum(
                r["parent_host"] != r["parent_stored"] for r in direct
            ),
        ),
    )


def run(tools, body, raw, original):
    out = raw / "host"
    out.mkdir()
    execute(tools, original, out)
    for i, label, _, trace in readings(raw, original):
        pairs = [[p, *u] for _, _, p, u in trace]
        launch(
            tools / "probe_field",
            body,
            label,
            8,
            out / f"original-{i}.json",
            addresses=pairs,
        )
    direct, summary = report(raw, original)
    dump(out / "checks.json", summary)
    write_csv(out / "host.csv", direct)
    print(summary, flush=True)


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    for name in ("tools", "body", "raw", "original"):
        opt.add_argument(name, type=Path)
    args = opt.parse_args()
    run(*(p.resolve() for p in vars(args).values()))
