"""Run one stage of the frozen screen. FieldCraft only reads the produced decks."""

import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from screen import closure, count, grid, mesh, audit, deck, require

HERE = Path(__file__).resolve().parent
DEV = {"rect_sketch_plate", "counterbored_plate", "flange_6_holes"}


def quality(cli, path, n, k, nodes):
    commands = [
        {
            "command": "deck.read",
            "params": {
                "path": str(path.resolve()),
                "format": "abaqus",
                "units": "mm-t-s-N-MPa",
            },
        },
        {"command": "mesh.quality", "params": {}},
        {"command": "mesh.quality.mark", "params": {}},
    ]
    script = path.with_suffix(".commands.json")
    script.write_text(json.dumps(commands))
    proc = subprocess.run(
        [cli, "run", str(script), "--results"],
        text=True,
        capture_output=True,
        timeout=240,
    )
    require(proc.returncode == 0, proc.stderr[-500:])
    path.with_suffix(".check.json").write_text(proc.stdout)
    read, q, marks = json.loads(proc.stdout)
    require(
        not read["unknown_count"]
        and read["elements"] == {"hex" + str(k): n}
        and read["nodes"] == nodes,
        "unexpected deck readback",
    )
    require(q["measured"] == n and not q["skipped"], "incomplete quality check")
    return dict(
        valid=q["valid"],
        invalid=q["invalid"]["count"],
        undecided=q["undetermined"]["count"],
        marked=marks["marked"],
        min_scaled=q["metrics"]["scaled_jacobian"]["min"],
        max_edge_ratio=q["metrics"]["edge_ratio"]["max"],
        volume_mm3=q["volume"],
    )


def process(cli, body, out, row):
    require(not body["embedded_edges"], "embedded edge")
    parents = {x["id"]: x for x in body["parents"]}
    row.update(parents=len(parents), interfaces=len(body["interfaces"]))
    m, raw = closure(body, parents)
    row.update(raw=raw, closed=count(parents, m))
    g = grid(body, parents, m, row["mm"])
    xyz, cells, skin, res = mesh(body, parents, g)
    regions, interior = audit(cells, skin)
    row.update(
        cells=len(cells), interior=interior, exterior=len(skin), gap_rel=float(res)
    )
    prefix = out / (row["name"] + "-" + str(row["mm"]) + "mm")
    with open(str(prefix) + "-skin.csv", "w") as f:
        writer = csv.writer(f)
        writer.writerow(["feature", "element", "local_face"])
        for feature, pairs in regions.items():
            for e, side in pairs:
                writer.writerow([feature, e, side])
    for k in (8, 20):
        r = row.copy()
        path = Path(str(prefix) + "-hex" + str(k) + ".inp")
        try:
            r.update(order=k, nodes=deck(path, xyz, cells[:, :k]))
            r.update(quality(cli, path, len(cells), k, r["nodes"]))
            r["pass"] = r["valid"] == len(cells) and r["invalid"] == r["undecided"] == 0
        except Exception as e:
            r.update(error=str(e))
        yield r


def main():
    _, stage, folder, out, cli = sys.argv
    require(stage in ("development", "reserved"), "expected development or reserved")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    with (out / (stage + ".jsonl")).open("x") as stream:
        for line in (HERE / "SHA256SUMS").read_text().splitlines():
            sha, file = line.split()
            name = file.removesuffix(".body.json")
            if (name in DEV) != (stage == "development"):
                continue
            data = (Path(folder) / file).read_bytes()
            require(hashlib.sha256(data).hexdigest() == sha, file + " content changed")
            for size in [6, 3] if name == "counterbored_plate" else [6]:
                row = dict(name=name, mm=size)
                try:
                    for result in process(cli, json.loads(data), out, row):
                        print(json.dumps(result), file=stream, flush=True)
                        print(
                            name,
                            size,
                            result.get("order"),
                            result.get("cells"),
                            result.get("marked"),
                            result.get("pass"),
                            flush=True,
                        )
                except Exception as e:
                    print(json.dumps(dict(row, error=str(e))), file=stream, flush=True)
                    print(name, size, "REFUSED", str(e), flush=True)


if __name__ == "__main__":
    main()
