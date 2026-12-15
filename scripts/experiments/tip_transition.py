"""Derived sweep charts with a joint transverse split that fades at the base."""

from pathlib import Path
import json
from copy import deepcopy
import numpy as np
import sympy as sp
from tip_partition import sides
import subprocess
from tempfile import TemporaryDirectory


def find(body):
    for sign in (1, -1):
        for axis in range(3):
            mirror = deepcopy(body)
            for p in mirror["parents"]:
                if p["shape"][0] != 4:
                    continue
                for v in p["controls"]:
                    v[axis] *= sign
            frame = tuple((axis + i) % 3 for i in range(3))
            for names, *_ in sides(mirror, frame):
                linked = neighbor(body, names, sign)
                if linked:
                    yield (*linked, frame, sign)


def neighbor(body, names, sign):
    parents = {p["id"]: p for p in body["parents"]}
    a, b = names
    if a == b:
        raise ValueError("self join")
    links = {}
    for link in body["interfaces"]:
        for f, g in [
            (link["first"], link["second"]),
            (link["second"], link["first"]),
        ]:
            if f["parent"] in (a, b) and f["axis"] == 0 and f["upper"] == (sign > 0):
                if (
                    g["axis"] != 0
                    or g["upper"] == (sign > 0)
                    or any(link["orientation"].values())
                ):
                    raise ValueError("need aligned sweep")
                if f["parent"] in links:
                    raise ValueError("ambiguous neighbour")
                links[f["parent"]] = g["parent"]
    if len(links) == 2 and links[a] == links[b]:
        return parents[a], parents[b], parents[links[a]]


def check_group(body, group):
    a, b, c, frame, sign = group
    tags = set()
    heights = set()
    for p in (a, b, c):
        n, m, k = p["shape"]
        if m != (5 if p is c else 3) and not (p is not c and m == 2):
            raise ValueError("unexpected tangential subdivision")
        if p["degrees"][0] != 3 or (n - 1) % 3 or (p is not c and n != 4):
            raise ValueError("unsupported sweep knots")
        for knots, d in zip(p["knots"], p["degrees"]):
            from itertools import groupby

            runs = [(sp.Rational(*x), len(list(g))) for x, g in groupby(knots)]
            if (
                runs[0] != (0, d + 1)
                or runs[-1] != (1, d + 1)
                or any(mul != d for _, mul in runs[1:-1])
            ):
                raise ValueError("need fully split clamped spans")
        if k not in (2, 7) or (k == 7 and p["knots"][2][4:7] != [[1, 2]] * 3):
            raise ValueError("unsupported axial spans")
        net = np.array(p["controls"], dtype=object).reshape(n, m, k, 4)
        strip = net[:4] if p is not c or sign > 0 else net[-4:]
        if np.any(strip[:, :, :, 3] != strip[0, 0, :, 3]):
            raise ValueError("nonuniform in-plane weights")
        for v in net[:, :, -1].reshape(-1, 4):
            heights.add(sp.Rational(v[frame[2]], v[3]))

        def top(f):
            return f["parent"] == p["id"] and f["axis"] == 2 and f["upper"]

        if any(
            top(link[key]) for link in body["interfaces"] for key in ("first", "second")
        ):
            raise ValueError("top must be exterior")
        tag = {row["feature"] for row in body["boundary_regions"] if top(row["region"])}
        if len(tag) != 1:
            raise ValueError("split boundary identity")
        tags.update(tag)
    if len(heights) != 1 or len(tags) != 1:
        raise ValueError("need a common planar end with a single boundary identity")


def adjust(p, axis, width, receiver):
    net = np.asarray(p["controls"], dtype=object).reshape(*p["shape"], 4)
    if p["degrees"] == [3, 1, 1] and p["shape"] == [4, 2, 2]:
        mid = (net[:, 0] + net[:, 1]) * sp.Rational(1, 2)
        net = np.stack([net[:, 0], mid, net[:, 1]], axis=1)
        p["degrees"][1] = 2
        p["shape"][1] = 3
        p["knots"][1] = [[0, 1]] * 3 + [[1, 1]] * 3
    if p["degrees"] not in ([3, 2, 1], [3, 2, 3]):
        raise ValueError("unsupported degrees")
    for j in range(1, net.shape[1], 2):
        row = net[0 if receiver == (width > 0) else -1, j]
        w = row[:, 3]
        if len(row) == 2 and w[0] == w[1]:
            scale = [0, 1]
        elif len(row) == 7 and list(3 * w) == [w[0] * h for h in (3, 3, 3, 3, 3, 4, 6)]:
            # Bernstein coefficients of w W on the two half intervals.
            scale = [sp.Rational(i, 6) for i in (0, 1, 2, 3, 4, 6, 12)]
        else:
            raise ValueError("unsupported axial weight profile")
        for point, factor in zip(row, scale):
            point[axis] += width * w[0] * factor / 2
    mult = sp.ilcm(*(sp.denom(x) for x in net.flat))
    p["controls"] = (net * mult).astype(object).reshape(-1, 4).tolist()
    p["controls"] = [list(map(int, row)) for row in p["controls"]]


def change(body, *, unbounded=False):
    if body.get("embedded_edges"):
        raise ValueError("embedded landmarks unsupported")
    body = deepcopy(body)
    groups = list(find(body))
    if not groups or len({p["id"] for group in groups for p in group[:3]}) != 3 * len(
        groups
    ):
        raise ValueError("expected disjoint partial sweep triples")
    for group in groups:
        check_group(body, group)
        a, b, c, frame, sign = group
        axis = frame[0]
        net = np.asarray(c["controls"], dtype=object).reshape(*c["shape"], 4)

        def x(i):
            v = net[i, 0, 0]
            return sp.Rational(v[axis], v[3])

        width = x(3) - x(0) if sign > 0 else x(-4) - x(-1)
        if sign * width <= 0 or c["shape"][1] != 5:
            raise ValueError("missing two receiving spans")
        # The maximum of v(1-v) is 1/4. Keep the excursion within
        # the source width, even if the receiving span is much wider.
        if not unbounded:
            reach = []
            for p in (a, b):
                ctrl = p["controls"]
                reach.append(
                    sp.Rational(ctrl[-1][axis], ctrl[-1][3])
                    - sp.Rational(ctrl[0][axis], ctrl[0][3])
                )
            if min(reach) <= 0:
                raise ValueError("nonpositive source width")
            width = sign * min(abs(width), 4 * min(reach))
        for p in (a, b, c):
            adjust(p, axis, width, p is c)
    return body


def trial(folder, out, audit, unbounded):
    body = json.loads((folder / "feature.json").read_bytes())["body"]
    body = change(body, unbounded=unbounded)
    out.mkdir(exist_ok=True, parents=True)
    if any((out / f).exists() for f in ("feature.json", "job.json", "auto.json")):
        raise ValueError("use a fresh trial directory")
    with TemporaryDirectory(dir=out) as tmp:
        candidate = Path(tmp) / "candidate.json"
        candidate.write_text(json.dumps(dict(body=body)))
        subprocess.run([audit, folder / "feature.json", candidate], check=True)
        candidate.rename(out / "feature.json")
    copy_study(folder, out)


def copy_study(folder, out):
    auto = json.loads((folder / "auto.json").read_bytes())
    for cell in auto["sampled_cells"]:
        for key in ("scalar_dofs", "u_mm", "rail_coefficients", "field_weights"):
            cell.pop(key, None)
    (out / "auto.json").write_text(
        json.dumps(dict(sampled_cells=auto["sampled_cells"]))
    )
    (out / "job.json").write_bytes((folder / "job.json").read_bytes())


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "output", "audit"):
        parser.add_argument(name, type=Path)
    parser.add_argument(
        "--unbounded",
        action="store_true",
        help="Reproduce the failed receiver-only rule",
    )
    args = parser.parse_args()
    trial(args.source, args.output, args.audit.resolve(), args.unbounded)
