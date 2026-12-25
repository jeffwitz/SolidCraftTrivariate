"""Independent FreeCAD replay of box/cylinder histories with declared bends."""
from fractions import Fraction as F
import json
from pathlib import Path
import shlex


def boxes(f):
    x, y, z = map(F, f["corner"])
    a, b = F(f["length"]), F(f["width"])
    return [(x, y), (x+a, y), (x+a, y+b), (x, y+b)], z


def contacts(record):
    moves = {}
    for line in record.read_text().splitlines():
        row = shlex.split(line)
        key = row[1]
        a, b, c, d = map(F, row[4:8])
        lo, hi = map(F, row[9:11])
        p = tuple(map(F, row[12:14]))
        limit = F(row[19]) / 10**12
        if F(row[17]) > limit or not 0 < lo < hi < 1:
            raise ValueError("invalid contact limit")
        for t in (lo, hi):
            if (a+t*(c-a)-p[0])**2 + (b+t*(d-b)-p[1])**2 > limit:
                raise ValueError("displacement outside local budget")
        moves.setdefault(key, []).append(((lo+hi)/2, p))
    return moves


def reference(export, record):
    import FreeCAD as App
    import Part

    moves = contacts(record)
    ops = [c["params"]["feature"] for c in export["script"]["commands"]]
    corners = [boxes(f)[0] for f in ops if f["type"] == "box"]
    result = None
    for f in ops:
        h = float(f["height"])
        if f["type"] == "cylinder":
            tool = Part.makeCylinder(float(f["radius"]), h, App.Vector(*f["base"]))
        else:
            points, z = boxes(f)
            wire = []
            for i, (a, b) in enumerate(zip(points, points[1:] + points[:1])):
                hits = moves.pop(f'feature-{f["id"]}/{i}', [])
                axis = int(a[0] == b[0])
                # Keep the original box/box crossings fixed.
                for poly in corners:
                    for p, q in zip(poly, poly[1:] + poly[:1]):
                        if p[axis] != q[axis]:
                            continue
                        j = 1-axis
                        if min(p[j], q[j]) <= a[j] <= max(p[j], q[j]):
                            t = (p[axis]-a[axis])/(b[axis]-a[axis])
                            if 0 < t < 1:
                                x = [*a]
                                x[axis] = p[axis]
                                hits.append((t, tuple(x)))
                wire.append(a)
                wire.extend(x for _, x in sorted(set(hits)))
            poly = [App.Vector(float(x), float(y), float(z)) for x, y in wire + wire[:1]]
            tool = Part.Face(Part.makePolygon(poly)).extrude(App.Vector(0, 0, h))
        if result is None:
            result = tool
        elif f["operation"] == "cut":
            result = result.cut(tool)
        else:
            result = result.fuse(tool)
    if moves:
        raise ValueError("unmatched motion")
    return result.removeSplitter()


def split_volume(solid, n):
    """Diagnose fixed-order surface integration without moving any boundary."""
    import FreeCAD
    import Part

    box = solid.BoundBox
    width = (box.XLength+2)/n
    values = []
    for i in range(n):
        low = FreeCAD.Vector(box.XMin-1+i*width, box.YMin-1, box.ZMin-1)
        slab = Part.makeBox(width, box.YLength+2, box.ZLength+2, low)
        part = solid.common(slab)
        if not part.isValid() or not part.Solids:
            raise ValueError("invalid or empty integration slab")
        values.append(part.Volume)
    return sum(values)


def compare(inputs, out, host=None, suffix="", split=False):
    import FreeCAD  # noqa: F401
    import Part

    for raw in sorted(Path(inputs).glob("*.json")):
        name = raw.name.split(".")[0]
        stem = Path(out) / (name + suffix)
        if not stem.with_suffix(".step").exists():
            print(name, "refused")
            continue
        moves = stem.with_suffix(".contacts.txt")
        if host is not None and not moves.read_text():
            a = Part.read(str(Path(host) / (name + ".host.step")))
        else:
            a = reference(json.loads(raw.read_text()), moves)
        b = Part.read(str(stem.with_suffix(".step")))
        if not all(s.isValid() and len(s.Solids) == 1 for s in (a, b)):
            raise ValueError(f"{name} invalid or multiple solids")
        a, b = a.Solids[0], b.Solids[0]
        missing, extra = abs(a.cut(b).Volume), abs(b.cut(a).Volume)
        print(name, missing, extra, a.Volume, b.Volume, flush=True)
        volumes = [b.Volume]
        if split:
            volumes = [split_volume(b, n) for n in (2, 4)]
            print(name, "two and four slabs", *volumes, flush=True)
        if missing or extra or any(abs(a.Volume - v) > 1e-6 * a.Volume for v in volumes):
            raise ValueError(f"{name} material disagreement")


def transform(export, turn, scale, translation):
    import copy
    out = copy.deepcopy(export)
    for c in out["script"]["commands"]:
        f = c["params"]["feature"]
        key = "corner" if f["type"] == "box" else "base"
        x, y, z = f[key]
        for _ in range(turn):
            x, y = -y, x
            if key == "corner":
                x -= int(f["width"])
                f["width"], f["length"] = f["length"], f["width"]
        f[key] = [s * scale + t for s, t in zip((x, y, z), translation)]
        for field in ("radius", "width", "length", "height"):
            if field in f:
                f[field] = str(int(f[field]) * scale)
    return out


def generate(directory, seed=461933):
    """Six constructions, ranging from a clipped stock to a trimmed join."""
    import random

    rng = random.Random(seed)
    directory = Path(directory)
    directory.mkdir()
    for i in range(60):
        h = rng.randrange(9, 15)
        depth = rng.randrange(3, 7)
        r = rng.randrange(3, 7)
        width = rng.randrange(75, 110)
        k = i % 6

        def box(x, y, z, a, b, d, operation="cut"):
            return dict(type="box", corner=[x, y, z], length=str(a), width=str(b),
                        height=str(d), operation=operation)

        def disk(x, y, z, rad, d, operation="cut"):
            return dict(type="cylinder", base=[x, y, z], axis=[0, 0, 1],
                        radius=str(rad), height=str(d), operation=operation)

        if k < 3:
            label = "disc"
            ops = [disk(0, 0, 0, 30, h, "new_body")]
            low = h-depth if k == 0 else -1
            ops.append(box(20, -40, low, 20, 80, h+2))
            if k == 1:
                ops.append(disk(0, 0, 0, r, h))
            if k == 2:
                ops.append(disk(0, 0, h, r+2, depth, "join"))
        else:
            label = "plate"
            ops = [box(0, 0, 0, width, 50, h, "new_body")]
            if k == 3:
                ops += [disk(55, 25, h, 9, depth, "join"),
                        box(60, -1, h-depth, width-59, 52, h+depth)]
            if k == 4:
                ops += [disk(40, 25, -1, 12, h+2), disk(40, 25, -1, 5, h+2),
                        box(36, 20, -1, 9, 7, h+2)]
            if k == 5:
                ops += [box(15, 15, h-depth, 18, 12, depth+1),
                        disk(52, 25, h, r, depth, "join")]
        cmds = []
        for j, f in enumerate(ops, 1):
            f.update(id=j, name=f"F{j}", suppressed=False, body_names=["Body1"])
            cmds.append(dict(command="timeline.add", params=dict(feature=f)))
        export = dict(script=dict(commands=cmds), steps=len(cmds), omitted=[])
        data = transform(export, rng.randrange(4), rng.randrange(1, 4),
                         [rng.randrange(-40, 40) for _ in range(3)])
        (directory / f"{label}-{i:02}.json").write_text(json.dumps(data))


def scaled(export, exponent):
    import copy
    out = copy.deepcopy(export)

    def number(x):
        value = F(str(x)) * F(10)**exponent
        if F(str(float(value))) != value:
            raise ValueError("inexact scale serialization")
        return float(value)

    for c in out["script"]["commands"]:
        f = c["params"]["feature"]
        for field in ("radius", "width", "length", "height"):
            if field in f:
                f[field] = number(f[field])
        for field in ("corner", "base"):
            if field in f:
                f[field] = list(map(number, f[field]))
        if "extent" in f:
            f["extent"]["distance"] = number(f["extent"]["distance"])
        if f["type"] == "sketch":
            if "distance" in f["plane"]:
                f["plane"]["distance"] = number(f["plane"]["distance"])
            for p in f["sketch"]["points"]:
                p["pos"] = list(map(number, p["pos"]))
            for curve in f["sketch"]["curves"]:
                if "r" in curve:
                    curve["r"] = number(curve["r"])
    return out


def replay(exe, inputs, out, transforms=False, scale_series=False):
    from concurrent.futures import ThreadPoolExecutor
    import subprocess

    out = Path(out)
    out.mkdir()
    jobs = []
    for raw in sorted(Path(inputs).glob("*.json")):
        name = raw.name.split(".")[0]
        data = json.loads(raw.read_text())
        if scale_series:
            for e in (-6, -3, 0, 3):
                jobs.append((name + f"_{e}", scaled(data, e)))
        elif transforms:
            jobs.append((name, transform(data, 1, 2, [-13, 17, -8])))
        else:
            jobs.append((name, data))

    def build(job):
        name, data = job
        src = out / (name + ".json")
        src.write_text(json.dumps(data))
        r = subprocess.run([exe, src, out / name, "--placed"], text=True,
                           capture_output=True, timeout=300)
        (out / (name + ".txt")).write_text(r.stdout + r.stderr)
        if r.returncode not in (0, 1):
            raise RuntimeError(f"{name} abnormal termination {r.stderr}")
        if r.returncode:
            return name, r.stderr.strip()
        body = json.loads((out / (name + ".body.json")).read_text())
        return name, [(p["degrees"], p["shape"], p["knots"]) for p in body["parents"]]

    with ThreadPoolExecutor(4) as pool:
        results = dict(pool.map(build, jobs))
    for name, result in results.items():
        print(name, len(result) if isinstance(result, list) else result)
    if scale_series:
        for name in sorted({k.rsplit("_", 1)[0] for k in results}):
            values = [results[name + f"_{e}"] for e in (-6, -3, 0, 3)]
            if any(v != values[2] for v in values):
                print("partition or refusal changed", name)
    return results


def magnified_limits(inputs, out, work):
    """Diagnostic only. Rescale the actual STEP coordinates for the CAD reader.

    The test exporter uses 3D Cartesian point coordinates for all positional
    data. Do not apply this transformation to arbitrary STEP files.
    """
    import re
    import math
    from decimal import Decimal
    work = Path(work)
    work.mkdir()
    raw = work / "inputs"
    raw.mkdir()
    points = re.compile(r"(CARTESIAN_POINT\('',\()([^()]+)(\)\))")
    for f in sorted(Path(inputs).glob("*.json")):
        name = f.stem
        step = Path(out) / (name + ".step")
        if not step.exists():
            print(name, "refused")
            continue
        data = json.loads(f.read_text())
        length = float(data["script"]["commands"][0]["params"]["feature"]["height"])
        exp = 1 - int(round(math.log10(length)))
        factor = F(10)**exp
        scaled_input = scaled(data, exp)
        (raw / f.name).write_text(json.dumps(scaled_input))
        text = step.read_text()
        if "VECTOR(" in text or "CIRCLE(" in text:
            raise ValueError("unexpected length entity")

        def adjusted(match):
            xyz = match[2].split(",")
            if len(xyz) != 3:
                raise ValueError("unexpected parameter point")
            return match[1] + ",".join(f"{Decimal(x).scaleb(exp):.17E}" for x in xyz) + match[3]

        body, count = points.subn(adjusted, text)
        if not count or count != text.count("CARTESIAN_POINT("):
            raise ValueError("unhandled STEP point")
        (work / step.name).write_text(body)
        record = step.with_suffix(".contacts.txt")
        rows = []
        for line in record.read_text().splitlines():
            row = line.split()
            for i in [4, 5, 6, 7, 12, 13, 17, 19]:
                row[i] = str(F(row[i]) * factor**(2 if i in (17, 19) else 1))
            rows.append(" ".join(row))
        (work / record.name).write_text("\n".join(rows))
        print(name, "comparison scale", factor)
    compare(raw, work, split=True)
