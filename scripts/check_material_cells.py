"""Regenerate the single-axis acceptance set and compare both STEP differences."""
import csv
import json
import random
import subprocess
from fractions import Fraction
from pathlib import Path

CASES = Path(__file__).resolve().parents[1] / "tests/regressions/material_cells"


def mixed(seed):
    rng = random.Random(seed)
    for i in range(50):
        s = rng.choice([1, 2, 3])
        x, y = rng.randrange(-90, 90), rng.randrange(-90, 90)
        z = rng.randrange(-4, 5)
        turn = i % 2

        def point(u, v, h):
            a, b = (-v, u) if turn else (u, v)
            return [x + a * s, y + b * s, z + h * s]

        def box(u, v, h, a, b, d, op="cut"):
            if turn:
                v += b
                a, b = b, a
            return dict(type="box", corner=point(u, v, h), length=str(a*s),
                        width=str(b*s), height=str(d*s), operation=op)

        def disk(u, v, h, r, d, op="cut"):
            return dict(type="cylinder", base=point(u, v, h), axis=[0, 0, 1],
                        radius=str(r*s), height=str(d*s), operation=op)

        height = rng.randint(10, 16)
        depth = rng.randint(3, 6)
        start = rng.randint(72, 81)
        features = [box(0, 0, 0, 100, 60, height, "new_body")]
        if i % 5 == 0:
            features.append(box(start, -1, 3, 101-start, 62, 4))
        else:
            features.append(box(start, 0, height-depth, 100-start, 60, depth+1))
        if i % 3 == 0:
            r = rng.randint(4, 6)
            features += [box(30, 30-r, -1, 20, 2*r, height+2),
                         disk(30, 30, -1, r, height+2), disk(50, 30, -1, r, height+2)]
        elif i % 3 == 1:
            features += [disk(36, 30, height-2, 14, 8, "join"),
                         disk(36, 30, height+6, 8, depth, "join")]
        else:
            features += [box(12, 10, height-4, 18, 20, 5),
                         box(30, 10, height-7, 18, 20, 8)]
        commands = []
        for number, f in enumerate(features, 1):
            f.update(id=number, name=f"F{number}", suppressed=False, body_names=["Body1"])
            commands.append(dict(command="timeline.add", params=dict(feature=f)))
        yield f"mix-{i:02}", dict(script=dict(commands=commands), omitted=[], steps=len(commands))

def replay(exe, out, name, export):
    raw = out / (name + ".json")
    raw.write_text(json.dumps(export))
    stem = out / name
    cmd = [exe, raw, stem, "--cells"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if name[:2] in ("20", "21"):
        if r.returncode != 1 or not any(msg in r.stderr for msg in ("vertical unit axis", "XY origin")):
            raise ValueError(f"{name} unexpected axis admission or refusal {r.stderr}")
        return
    commands = export["script"]["commands"]
    mode = "exact"
    if name.startswith("24_"):
        if r.returncode != 1 or "irrational" not in r.stderr:
            raise ValueError(f"{name} should require explicit relative placement")
        cmd[-1] = "--cells-relative"
        r = subprocess.run(cmd, capture_output=True, text=True)
        mode = "relative"
    if r.returncode:
        raise ValueError(f"{name} {r.stderr}")
    (out / (name + ".txt")).write_text(r.stdout)
    shifts = [s.split() for s in r.stdout.splitlines() if s.startswith("bounded translation")]
    if len(shifts) != (2 if mode == "relative" else 0):
        raise ValueError(f"{name} unexpected motion count")
    for row in shifts:
        key = int(json.loads(row[2]).removeprefix("feature-"))
        tool, = (c["params"]["feature"] for c in commands if c["params"]["feature"]["id"] == key)
        corner = tool["corner"]
        for k in range(2):
            corner[k] = float(Fraction(corner[k]) + Fraction(row[3+k]))
        if Fraction(row[-1]) > Fraction(10, 10**6)**2:
            raise ValueError("relative motion exceeds the local scale")
    script = out / (name + ".host.json")
    script.write_text(json.dumps(commands))
    reference = out / (name + ".host.step")
    subprocess.run(["solidcraft-cli", "run", script, "--out", reference, "--quiet"], check=True)
    return mode, reference, out / (name + ".step")


def run(exe, out):
    import FreeCAD  # noqa: F401
    import Part

    out.mkdir(parents=True)
    public = sorted(CASES.glob("*.export.json"))
    if len(public) != 26:
        raise ValueError("expected 24 gestures and two host snapshots")
    items = [(p.name.split(".")[0], json.loads(p.read_text())) for p in public]
    items.extend(mixed(93107))
    with (out / "comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "mode", "host_mm3", "native_mm3", "missing_mm3", "extra_mm3"])
        for name, export in items:
            result = replay(exe, out, name, export)
            if result is None:
                continue
            mode, reference, native = result
            a, b = [Part.read(str(p)) for p in (reference, native)]
            if not all(s.isValid() and len(s.Solids) == 1 for s in (a, b)):
                raise ValueError(f"{name} invalid or multiple solids")
            a, b = a.Solids[0], b.Solids[0]
            missing, extra = abs(a.cut(b).Volume), abs(b.cut(a).Volume)
            writer.writerow([name, mode, a.Volume, b.Volume, missing, extra])
            stream.flush()
            if missing or extra or abs(a.Volume - b.Volume) > 1e-6 * a.Volume:
                raise ValueError(f"{name} material disagreement {missing} {extra}")
