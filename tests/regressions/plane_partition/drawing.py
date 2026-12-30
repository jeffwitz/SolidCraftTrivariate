"""Transform the public drawing, save it and read the actual reopened operations."""

from __future__ import annotations

from copy import deepcopy
from math import cos, radians, sin
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[3]
BENCH = ROOT / "benchmarks/fem-reference-parts"
sys.path.insert(0, str(BENCH))
from designs import cli, timeline, features  # noqa: E402


def box(f, turn, scale, add):
    x, y, z = f["corner"]
    length, w = float(f["length"]), float(f["width"])
    points = [dict(fixed=True, id="origin", pos=[0.0, 0.0])]
    curves = []
    for i, p in enumerate(
        [[x, y], [x + length, y], [x + length, y + w], [x, y + w]], start=1
    ):
        points.append(dict(fixed=False, id=f"p{i}", pos=turn(p)))
        curves.append(
            dict(id=f"length{i}", type="line", a=i, b=i % 4 + 1, construction=False)
        )
    plane = dict(type="origin", name="XY")
    if z:
        plane = dict(type="offset", base=plane, distance=str(z * scale))
    k = add(
        dict(
            type="sketch",
            plane=plane,
            sketch=dict(constraints=[], counters={}, points=points, curves=curves),
        )
    )
    return dict(
        type="extrude",
        operation=f["operation"],
        body_names=f["body_names"],
        param_names=[f"d{k}x"],
        sketch=k,
        profiles=dict(type="all"),
        extent=dict(
            convention="total_distance",
            direction="positive",
            distance=str(scale * float(f["height"])),
        ),
    )


def transform(data, angle, dx=0.0, dy=0.0, scale=1.0):
    q = deepcopy(data)
    if not angle and not dx and not dy and scale == 1.0:
        return q
    a = radians(angle)
    c, s = cos(a), sin(a)

    def turn(pt):
        x, y = pt[:2]
        return [
            round(dx + scale * (c * x - s * y), 6),
            round(dy + scale * (s * x + c * y), 6),
            *(scale * w for w in pt[2:]),
        ]

    commands = []
    mapped = {}

    def add(f):
        i = len(commands) + 1
        f.update(id=i, name=f"F{i}", suppressed=False)
        commands.append({"command": "timeline.add", "params": {"feature": f}})
        return i

    for cmd in q["script"]["commands"]:
        if cmd["command"] != "timeline.add":
            raise ValueError("unexpected command")
        f = cmd["params"]["feature"]
        old = f["id"]
        match f["type"]:
            case "box":
                f = box(f, turn, scale, add)
            case "sketch":
                if f["plane"]["type"] == "offset" and scale != 1:
                    f["plane"]["distance"] = str(scale * float(f["plane"]["distance"]))
                for p in f["sketch"]["points"]:
                    if p["id"] != "origin":
                        p["pos"] = turn(p["pos"])
                for curve in f["sketch"]["curves"]:
                    if "r" in curve and scale != 1:
                        curve["r"] *= scale
            case "extrude":
                f["sketch"] = mapped[f["sketch"]]
                if scale != 1:
                    f["extent"]["distance"] = str(
                        scale * float(f["extent"]["distance"])
                    )
            case "cylinder":
                f["base"] = turn(f["base"])
                if scale != 1:
                    for key in ["radius", "height"]:
                        f[key] = str(float(f[key]) * scale)
            case _:
                raise ValueError(f["type"])
        mapped[old] = add(f)
    q["script"]["commands"] = commands
    return q


def export(name, out, data):
    out.mkdir()
    script = out / "draw.json"
    script.write_text(json.dumps(data["script"]))
    verify = out / "inspect.json"
    verify.write_text(
        json.dumps(dict(commands=[dict(command="timeline.export_script", params={})]))
    )
    doc = out / (name + ".sc")
    cli(script, "--save", doc, "--results")
    result = timeline(doc, verify)
    if len(features(result)) != len(features(data)):
        raise ValueError("incomplete drawing")
    (out / "source.json").write_text(json.dumps(result, indent=2))
    host = cli("--in", doc)
    (out / "host.json").write_text(json.dumps(host, indent=2))
    cli("--in", doc, "--out", out / "source.step")
    if host["body_count"] != 1 or not host["bodies"][0]["closed"]:
        raise RuntimeError(f"{name} does not give a closed host solid")
    volume = host["bodies"][0]["volume_mm3"]
    (out / "source.summary.json").write_text(json.dumps({"volume_mm3": volume}))
    return volume
