"""J2b: recover a blind solid's incidence and measure from emitted 3D nets."""

from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import pi, sqrt
import subprocess

import numpy as np

import annulus as j1
from motions import transform, check_records

OUT = j1.ROOT / "docs/results/recipe-pocket"


def known():
    for tag, src, ellipse in j1.known():
        src["operations"][0]["z_interval_mm"][0] = src["height_mm"] // 2
        yield ("circle" if tag == "circle" else "spline"), src, ellipse


def held():
    for i in range(1, 13):
        ellipse = (3 + i % 3, 4 + i % 2, i % 3 - 1, (i // 3) % 3 - 1)
        src = j1.plate(*ellipse)
        src["operations"][0]["z_interval_mm"][0] = 2 * (1 + i % 3)
        yield f"held-{i:02}", src, ellipse


def run(src, expect=True):
    p = subprocess.run(
        [j1.EXE, "--blind"],
        input=json.dumps(src).encode(),
        capture_output=True,
        check=False,
    )
    if not expect:
        assert p.returncode != 0 and not p.stdout and b"panicked" not in p.stderr
    elif p.returncode or not p.stdout:
        raise ValueError(f"constructor exit {p.returncode}: {p.stderr.decode()}")
    return p.stdout


def moves(src, original):
    changed = deepcopy(src)
    changed["height_mm"] *= 2
    changed["outer"] = transform(src["outer"], 2)
    op = transform(src["operations"][0], 2)
    op["z_interval_mm"] = [2 * z for z in op["z_interval_mm"]]
    changed["operations"] = [op]
    before = list(map(json.loads, original.splitlines()))
    after = list(map(json.loads, run(changed).splitlines()))
    for a, b in zip(before, after):
        if "floor" in a:
            assert Q(b.pop("floor")) == 2 * Q(a.pop("floor"))
    check_records(before, after, 2)
    changed["operations"].append(op)
    run(changed, False)
    changed["operations"].pop()
    op["z_interval_mm"][0] = 0
    run(changed, False)
    op["z_interval_mm"][0] = 1
    run(changed, False)
    assert run(src) == original


def face_key(face):
    # Use the smallest corner and order its two neighbours. No geometric
    # tolerance or normalization; cyclic shifts and reflections are allowed.
    corners = {tuple(face[a, b]): (a, b) for a, b in product([0, -1], repeat=2)}
    assert len(corners) == 4
    a, b = corners[min(corners)]
    sign = 1
    if a:
        face = face[::-1]
        sign *= -1
    if b:
        face = face[:, ::-1]
        sign *= -1
    if tuple(face[-1, 0]) > tuple(face[0, -1]):
        face = face.swapaxes(0, 1)
        sign *= -1
    return (face.shape, tuple(face.flat)), sign


def edge(row):
    return tuple(map(tuple, row if tuple(row[0]) < tuple(row[-1]) else row[::-1]))


def edges(face):
    return [edge(x) for x in (face[0], face[-1], face[:, 0], face[:, -1])]


def topology(nets, levels):
    incidence = defaultdict(list)
    multiplicity = Counter()
    for key, net in nets.items():
        for axis, hi in product(range(3), range(2)):
            face = np.take(net, -hi, axis=axis)
            tag, orient = face_key(face)
            incidence[tag].append((key, axis, hi, orient * (-1) ** axis * (2 * hi - 1)))
            # In a hexahedron each edge occurs in exactly two faces.
            multiplicity.update(edges(face))
    exterior = set()
    exposed = set()
    rim = Counter()
    for occurrences in incidence.values():
        if len(occurrences) == 2:
            a, b = occurrences
            assert a[0] != b[0] and a[3] == -b[3]
            continue
        (entry,) = occurrences
        key, axis, hi, _ = entry
        face = np.take(nets[key], -hi, axis=axis)
        exposed.add(entry[:3])
        exterior.update(edges(face))
        if key[0] >= 2 and axis == 2 and hi:
            rim.update(edges(face))
    wanted = set()
    for key in nets:
        r, i, z = key
        if z == 0:
            wanted.add((key, 2, 0))
        if z == (3 if r < 2 else levels - 1):
            wanted.add((key, 2, 1))
        if r == 1:
            wanted.add((key, 0, 1))
        if r == 0 and z >= levels:
            wanted.add((key, 0, 0))
    assert exposed == wanted
    assert set(rim.values()) <= {1, 2}
    perimeter = {e for e, n in rim.items() if n == 1}
    walls = {
        edge(net[0, :, 0, :])
        for (r, i, z), net in nets.items()
        if r == 0 and z == levels
    }
    assert walls == perimeter and walls

    def position(h):
        return [str(x / h[-1]) for x in h[:3]]

    extraordinary = []
    for e, n in multiplicity.items():
        assert n % 2 == 0
        if e not in exterior and n != 8:
            extraordinary.append([n // 2, position(e[0]), position(e[-1])])
    return dict(
        interior_faces=len(incidence) - len(exposed),
        exterior_faces=len(exposed),
        floor_rim=len(perimeter),
        extraordinary=extraordinary,
    )


def verify(tag, src, ellipse, data):
    (op,) = src["operations"]
    floor, height = op["z_interval_mm"]
    levels = 4 * floor // height
    assert 0 < levels < 4 and levels * height == 4 * floor
    # J1 checks every wall, interval, axial layer and the annulus alone.
    annular = b"\n".join(s for s in data.splitlines() if json.loads(s)["cell"][0] < 2)
    a = j1.verify(tag, src, ellipse, annular)
    n = a["sectors"]
    assert n >= 6 and n % 2 == 0
    rows = list(map(json.loads, data.splitlines()))
    assert len(rows) == 8 * n + 3 * (n // 2) * levels <= 256
    expected = {
        (r, i, z)
        for r in range(4)
        for i in range(n if r < 3 else n // 2)
        for z in range(4 if r < 2 else levels)
    }
    assert {tuple(row["cell"]) for row in rows} == expected
    nets = {}
    disk_volume = bottom = 0
    x, w = np.polynomial.legendre.leggauss(12)
    params = set()
    for row in rows:
        key = tuple(row["cell"])
        deg = np.array(row["degree"])
        assert deg[2] == 2 and deg.min() >= 2
        net = np.array(
            [[Q(v) for v in p] for p in row["controls"]], dtype=object
        ).reshape(*(deg + 1), 4)
        nets[key] = net
        assert (
            row["stock"] == src["base_operation_id"]
            and row["removal"] == op["operation_id"]
        )
        if key[0] < 2:
            continue
        params.add((row["phase"], row["inset"]))
        assert Q(row["floor"]) == floor and (net[..., 3] > 0).all()
        for k in range(3):
            layer = net[:, :, k, :]
            assert (
                layer[..., 2] == layer[..., 3] * Q(height * (2 * key[2] + k), 8)
            ).all()
            assert (layer[..., [0, 1, 3]] == net[:, :, 0, :][..., [0, 1, 3]]).all()
        assert 0 < Q(row["kappa_squared_upper"]) <= 2500 and 1 <= row["leaves"] <= 256
        vol, cond, scaled = j1.numeric(net, row)
        disk_volume += vol
        a["proof_leaves"] += row["leaves"]
        a["max_bound"] = max(a["max_bound"], sqrt(Q(row["kappa_squared_upper"])))
        a["max_sample"] = max(a["max_sample"], cond)
        a["min_scaled"] = min(a["min_scaled"], scaled)
        if key[2] == levels - 1:
            # XY does not vary in z, so the first quadrature plane suffices.
            j = j1.jacobian(net.astype(float), (x + 1) / 2)[:, :, 0, :2, :2]
            bottom += np.einsum("ij,i,j", np.linalg.det(j), w, w) / 4
    ((phase, inset),) = params
    assert phase in (0, 1) and Q(inset) in (Q(1, 2), Q(1, 3), Q(2, 3))
    area = pi * ellipse[0] * ellipse[1] if ellipse else j1.area(op)
    ref = j1.area(src["outer"]) * height - area * (height - floor)
    volume = a["volume"] + disk_volume
    relative = abs(volume - float(ref)) / float(ref)
    floor_relative = abs(bottom - float(area)) / float(area)
    assert relative <= 1e-9 and floor_relative <= 1e-9
    a.update(topology(nets, levels))
    a.update(
        elements=len(rows),
        floor=floor,
        volume=float(volume),
        reference=str(ref),
        relative=float(relative),
        floor_area=float(bottom),
        floor_reference=str(area),
        floor_relative=float(floor_relative),
        phase=phase,
        inset=inset,
        sha256=sha256(data).hexdigest(),
    )
    return a


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    OUT.mkdir(exist_ok=True)
    scores = []
    for cohort in (known(), held()):
        for tag, src, ellipse in cohort:
            try:
                data = run(src)
                moves(src, data)
                score = verify(tag, src, ellipse, data)
                if tag in ("circle", "spline"):
                    (OUT / f"{tag}.jsonl").write_bytes(data)
            except (AssertionError, ValueError, KeyError) as err:
                score = dict(case=tag, failed=repr(err))
            scores.append(score)
            print({k: v for k, v in score.items() if k != "extraordinary"}, flush=True)
    (OUT / "checks.json").write_text(json.dumps(scores, indent=2) + "\n")
    if any("failed" in s for s in scores):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
