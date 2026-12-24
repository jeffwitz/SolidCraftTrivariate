"""Check a frozen loop of full-to-partial side maps and extract physical probes."""

import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from parts import part


def layout(k):
    return json.loads(Path(__file__).with_name("independent.json").read_text())[k]


def segments(k):
    spec = layout(k)
    native = json.loads(Path(k + ".native.json").read_text())
    current = spec["start"]
    points = []
    start, end = F(0), F(1)
    prev = None
    for idx in spec["order"]:
        join = native["interfaces"][idx]
        a, b = join["first"], join["second"]
        if a["parent"] != current:
            a, b = b, a
        assert a["parent"] == current and a["axis"] == b["axis"] == 0
        if prev is None:
            first = a["upper"]
        else:
            assert a["upper"] != prev
        prev = b["upper"]
        orient = join["orientation"]
        assert not orient["swap"] and not orient["flip_second"]
        assert [F(*t) for t in a["domain"][0]] == [0, 1]
        left, right = [F(*t) for t in b["domain"][0]]
        if orient["flip_first"]:
            left, right = right, left
        start, end = [left + (right - left) * x for x in (start, end)]
        parent = next(t for t in native["parents"] if t["id"] == current)
        assert parent["degrees"] == [1, 1, 1]
        side = np.reshape(parent["controls"], (*parent["shape"], 4))[
            -int(a["upper"]), :, 0
        ]
        xy = [(F(int(x), int(w)), F(int(y), int(w))) for x, y, z, w in side]
        x, y = xy[0]
        u, v = xy[-1]
        assert all((u - x) * (j - y) == (v - y) * (i - x) for i, j in xy)
        points.append(np.array([xy[0], xy[-1]], dtype=float))
        current = b["parent"]
    assert current == spec["start"] and first != prev
    assert start == 0 and end == F(*spec["ratio"]) and 0 < end < 1
    return points


def verify_body(k):
    d = part(k)
    mat = json.loads(Path(k + ".material.json").read_text())
    host = json.loads(Path(k + ".metrics.json").read_text())["bodies"]
    assert len(host) == 1 and host[0]["closed"]
    assert mat["missing"] == mat["extra"] == 0
    assert np.allclose(*mat["bbox"], rtol=0, atol=1e-8)
    for volume in [host[0]["volume_mm3"], mat["native_step"], mat["step"]]:
        assert abs(volume / d["V"] - 1) < 1e-6
    segments(k)
