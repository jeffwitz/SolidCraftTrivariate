"""Independent checks for a rounded profile cut across a tangent segment."""

from argparse import ArgumentParser
from fractions import Fraction as F
import json
from math import acos, fsum, pi, sqrt
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory

from replay import integral, read
from drawing import features, transform
from webwalls import difference, dot, lateral, xy

HERE = Path(__file__).resolve().parent / "guided"
POSES = ((0,), (90, 8, 41, 2), (-90, -15, 23, 3))


def corners(data, body, joints, trimmed):
    # Every original straight side must have a nonempty interval of
    # completely unmodified support at both ends, even on the cut side.
    sk = features(data)[0]["sketch"]
    p = [tuple(F(str(v)) for v in x["pos"]) for x in sk["points"]]
    parents = {v["id"]: v for v in body["parents"]}
    ends = {}
    for patch in body["boundary_regions"]:
        face = patch["region"]
        if face["axis"] == 2:
            continue
        key = patch["lineage"]["sketch_entity_id"]
        for contour, z in lateral(parents[face["parent"]], face):
            chain = list(map(xy, contour))
            for end in (chain, chain[::-1]):
                ends.setdefault((key, end[0]), []).append((z, end))

    def at(key, point):
        height = F(features(data)[1]["extent"]["distance"])
        cursor = 0
        for (lo, hi), strip in sorted(ends[key, point]):
            assert lo == cursor < hi
            cursor = hi
            yield strip
        assert cursor == height

    labels = {"feature-2/sketch-1/" + c["id"]: c for c in sk["curves"]}
    assert len(joints) == len(sk["constraints"])
    visible = 0
    for row in joints:
        assert not row["closing"]
        x, y = sorted([row["first"], row["second"]], key=lambda k: labels[k]["type"])
        arc, line = labels[x], labels[y]
        start, stop = p[line["a"]], p[line["b"]]
        (common,) = {start, stop}.intersection([p[arc["a"]], p[arc["b"]]])
        # A secant entering an arc takes away one complete
        # joint. No support can be read from a removed source interval.
        if (x, common) not in ends:
            assert trimmed and (y, common) not in ends
            continue
        visible += 1
        ray = difference(stop, start)
        curves = list(at(x, common))
        for side in at(y, common):
            for pole in side:
                a = difference(pole, common)
                assert a[0] * ray[1] == a[1] * ray[0], (row, common)
            for curve in curves:
                a, b = difference(curve[1], common), difference(side[1], common)
                residual = a[0] * b[1] - a[1] * b[0]
                assert dot(a, b) < 0 and row["exact"] == (residual == 0)
                assert residual**2 * 10**12 <= dot(a, a) * dot(b, b)
    assert visible == len(joints) - int(trimmed)


def reference(length=74, width=46, rad=4, height=9, hole=4, notch=7, offset=2):
    # A rectangle minus four rounded corners, a full hole and the
    # part of a circular cutter above the original lower straight edge.
    removed = notch**2 * (pi - acos(offset / notch)) + offset * sqrt(
        notch**2 - offset**2
    )
    return height * (length * width - (4 - pi) * rad**2 - pi * hole**2 - removed)


def replay(exe, data, ref, bounded, trimmed=False, check_move=None):
    with TemporaryDirectory() as work:
        source, out = Path(work) / "sketch.json", Path(work) / "body"
        source.write_text(json.dumps(data))
        result = subprocess.run([exe, source, out], capture_output=True, text=True)
        if ref is None:
            assert result.returncode and not out.exists(), result
            assert (
                "moving an enclosed arc exceeds its local joint budget" in result.stderr
            ), result.stderr
            return
        assert result.returncode == 0, (ref, result.stderr)
        assert read(out / "placed.timeline.json") == data
        columns = result.stdout.strip().split("\t")
        assert columns[3] == "columns" and (columns[-1] != "-") == bounded, columns
        moves = (out / "placed.contacts.txt").read_text().splitlines()
        if trimmed:
            assert len(moves) == 1 and "split_plane false" in moves[0]
        else:
            assert len(moves) == 2 and all("split_plane true" in v for v in moves)
        for v in moves:
            if check_move:
                check_move(data, v)
            tokens = v.split()
            assert (
                0
                < F(tokens[tokens.index("bound_mm2") + 1]) * 10**12
                <= F(tokens[tokens.index("local_mm2") + 1])
            )
        body = read(out / "placed.body.json")
        corners(data, body, read(out / "sketch-contacts.json"), trimmed)
        measured = [fsum(integral(p, n) for p in body["parents"]) for n in (12, 20)]
        assert abs(measured[0] - measured[1]) < ref * 1e-10, measured
        assert abs(measured[1] / ref - 1) < 1e-6, (ref, measured)


def generated(rng):
    data = read(HERE / "cross_0.json")
    sketch, pad, cutter, bore = features(data)
    length = rng.randrange(72, 91)
    width = rng.randrange(45, 59)
    r = rng.randrange(3, 6)
    height = rng.randrange(6, 16)
    notch = rng.choice([6, 7, 8, 9])
    offset = rng.choice([1, 2])
    hole = rng.randrange(3, 6)
    xy = [
        (r, 0),
        (length - r, 0),
        (length, r),
        (length, width - r),
        (length - r, width),
        (r, width),
        (0, width - r),
        (0, r),
        (length - r, r),
        (length - r, width - r),
        (r, width - r),
        (r, r),
    ]
    for p, q in zip(sketch["sketch"]["points"][1:], xy, strict=True):
        p["pos"] = list(q)
    pad["extent"]["distance"] = str(height)
    cutter.update(
        base=[rng.randrange(23, 31), offset, 0], radius=str(notch), height=str(height)
    )
    bore.update(
        base=[rng.randrange(44, 49), width // 2, 0],
        radius=str(hole),
        height=str(height),
    )
    return data, reference(length, width, r, height, hole, notch, offset)


def main(exe, extra):
    for angle in (0, 17):
        data = read(HERE / f"cross_{angle}.json")
        for pose in POSES:
            scale = pose[-1] if len(pose) == 4 else 1
            replay(exe, transform(data, *pose), reference() * scale**3, angle != 0)
        print(
            "cross", angle, "whole profile, contacts, directions and volume", flush=True
        )
    # The vertical cut clips the bottom quarter circle. Above its
    # centre the lost strip is rectangular, below it half a circular cap.
    cap = (16 * acos(3 / 4) - 3 * sqrt(7)) / 2
    exact = 9 * (74 * 46 - (4 - pi) * 16 - 10 - cap)
    for pose in POSES:
        scale = pose[-1] if len(pose) == 4 else 1
        replay(
            exe,
            transform(read(HERE / "cut_exact_arc.json"), *pose),
            exact * scale**3,
            True,
            True,
        )
        replay(
            exe,
            transform(read(HERE / "cut_fitted_arc.json"), *pose),
            (exact + 9) * scale**3,
            True,
            True,
        )
    # The cut leaves only the last portion of a smooth arc.
    # An artificial midpoint in this short portion prevented a grid
    # satisfying the axial and in-plane conditions together.
    cap = (16 * acos(1 / 4) - sqrt(15)) / 2
    short = 9 * (74 * 46 - (4 - pi) * 16 - 30 - cap)
    for pose in POSES:
        scale = pose[-1] if len(pose) == 4 else 1
        replay(
            exe,
            transform(read(HERE / "cut_short_arc.json"), *pose),
            short * scale**3,
            True,
            True,
        )
    if extra:
        rng = random.Random(20261231)
        for i in range(50):
            data, volume = generated(rng)
            for pose in POSES:
                scale = pose[-1] if len(pose) == 4 else 1
                replay(exe, transform(data, *pose), volume * scale**3, False)
            print(i + 1, "in three frames", flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("--generated", action="store_true")
    args = p.parse_args()
    main(args.exe.resolve(), args.generated)
