"""Exposed engineering checks, distinct from the reviewer's reserved set."""

import json
from pathlib import Path
import subprocess
import sys
from check_layered_columns import compare, moved
from check_transverse_contours import commands, history


def plate(cuts):
    script = []
    profiles = []
    for i, (x, y, w, h, z) in enumerate([(0, 0, 40, 40, 0), *cuts]):
        script.append(
            dict(
                command="solid.box",
                params=dict(
                    corner=[x, y, z],
                    length=w,
                    width=h,
                    height=12 - z,
                    operation="cut" if i else "new",
                ),
            )
        )
        loop = dict(
            id=f"loop{i}",
            vertices=[[x, y], [x + w, y], [x + w, y + h], [x, y + h]],
            entity_ids=[f"edge{i}-{k}" for k in range(4)],
        )
        if i:
            loop.update(
                operation_id=f"cut{i}", operation="remove", z_interval_mm=[z, 12]
            )
        profiles.append(loop)
    recipe = dict(
        family="sketch_layers_v2",
        base_operation_id="stock",
        height_mm=12,
        outer=profiles[0],
        operations=profiles[1:],
    )
    return script, recipe


def cases():
    yield "corner", plate([(31, 27, 17, 18, 4)])
    yield "edge", plate([(31, 13, 16, 16, 6)])
    yield "pockets", plate([(12, 9, 16, 16, 7), (6, 18, 14, 14, 4)])
    yield "step", plate([(-5, -4, 16, 49, 6), (6, 11, 17, 16, 4)])
    yield "three", plate([(12, 9, 16, 16, 7), (6, 18, 14, 14, 4), (22, 18, 23, 11, 3)])
    for name in ["bore", "four"]:
        d = (56, 40, 16, 40, 10, 30, 28, 20, 5)
        script = commands(d)
        j = history(script)
        if name == "four":
            script[-1] = dict(
                command="solid.box",
                params=dict(
                    corner=[7, 14, 0], length=42, width=12, height=16, operation="cut"
                ),
            )
            cut = plate([(7, 14, 42, 12, 0)])[1]["operations"][0]
            cut["z_interval_mm"] = [0, 16]
            j["operations"][-1] = cut
        yield name, (script, j)


def verify(exe, out, flags):
    out.mkdir(parents=True)
    identity = dict(
        frame=dict(origin=[0, 0, 0], x=[1, 0, 0], y=[0, 1, 0], normal=[0, 0, 1]),
        features=[dict(z=[0, 1])],
    )
    for name, (script, model) in cases():
        spec = out / f"{name}.commands.json"
        spec.write_text(json.dumps(script))
        host = out / f"{name}.host.step"
        subprocess.run(
            [
                "solidcraft-cli",
                "run",
                spec,
                "--validation",
                "each_step",
                "--param-check",
                "strict",
                "--out",
                host,
                "--quiet",
            ],
            check=True,
            capture_output=True,
        )
        for turn, recipe in [(False, model), (True, moved(model))]:
            stem = name + ("_placed" if turn else "")
            path = out / f"{stem}.json"
            path.write_text(json.dumps(recipe))
            result = subprocess.run(
                [exe, path, out / stem, *flags], capture_output=True, text=True
            )
            if result.returncode:
                raise RuntimeError(f"{stem}: {result.stderr}")
            check = compare(host, out / f"{stem}.step", identity, result, turn)
            print(stem, check, flush=True)


if __name__ == "__main__":
    sys.path.insert(0, sys.prefix + "/lib")
    from check_material_overlay import verify as run

    run(sys.argv[1], Path(sys.argv[2]), sys.argv[3:])
