"""Engineering readback on original recipes and rigidly moved / scaled copies."""

from copy import deepcopy
from fractions import Fraction as Q
import json
import subprocess

from annulus import EXE, known, reserved
import rails


def transform(src, k):
    obj = deepcopy(src)
    for r in obj["nurbs_entities"]:
        r["controls"] = [
            [-k * y + 11 * w, k * x - 17 * w, w] for x, y, w in r["controls"]
        ]
    return obj


def run(exe, src):
    return [
        json.loads(s)
        for s in subprocess.check_output(
            [exe], input=json.dumps(src).encode()
        ).splitlines()
    ]


def check_records(before, after, k):
    assert len(before) == len(after)
    for a, b in zip(before, after):
        for field in set(a) - {"controls", "det_lower", "local_speed2", "speed2"}:
            assert a[field] == b[field]
        if "cell" in a:
            assert Q(a["det_lower"]) * k**3 == Q(b["det_lower"])
        else:
            for field in ["local_speed2", "speed2"]:
                assert [Q(v) * k * k for v in a[field]] == list(map(Q, b[field]))
        assert len(a["controls"]) == len(b["controls"])
        for p, q in zip(a["controls"], b["controls"]):
            x, y, *z, w = map(Q, p)
            assert list(map(Q, q)) == [
                11 * w - k * y,
                k * x - 17 * w,
                *[v * k for v in z],
                w,
            ]


def reject(src):
    p = subprocess.run(
        [EXE], input=json.dumps(src).encode(), capture_output=True, check=False
    )
    assert p.returncode != 0 and not p.stdout and b"panicked" not in p.stderr


def main():
    exe = EXE.with_name("recipe_rails")
    for label, src in [*rails.known(), *rails.reserved()]:
        check_records(run(exe, src), run(exe, transform(src, 3)), 3)
    for label, src, _ in [*known(), *reserved()]:
        a = run(EXE, src)
        changed = deepcopy(src)
        changed["height_mm"] *= 2
        changed["outer"] = transform(src["outer"], 2)
        cut = transform(src["operations"][0], 2)
        cut["z_interval_mm"][1] *= 2
        changed["operations"] = [cut]
        check_records(a, run(EXE, changed), 2)
        # Never construct an incomplete body by ingesting the first cut only.
        changed["operations"].append(cut)
        reject(changed)
        changed["operations"].pop()
        cut["z_interval_mm"][1] -= 1
        reject(changed)
        assert run(EXE, src) == a
        print(label, "OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
