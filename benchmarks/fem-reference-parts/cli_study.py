#!/usr/bin/env python3
"""Replay an embedded study through FieldCraft's regular command line."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def embedded(study):
    """Require a self-contained drawing with no external path to follow."""
    with ZipFile(study) as z:
        if len(set(z.namelist())) != len(z.infolist()):
            raise ValueError("ambiguous study archive")
        design = json.loads(z.read("fieldcraft.json"))["geometry"]["design"]
        name = design["path"]
        if (
            Path(name).name != name
            or "\\" in name
            or ":" in name
            or Path(name).suffix != ".sc"
            or design["embedded"] != f"geometry/{name}"
        ):
            raise ValueError("expected an embedded SolidCraft design")
        with z.open(design["embedded"]) as drawing:
            if hashlib.file_digest(drawing, "sha256").hexdigest() != design["sha256"]:
                raise ValueError("embedded drawing hash mismatch")
        # FieldCraft reports the internal document title. Saving a copy
        # under a new filename can leave this title unchanged.
        with z.open(design["embedded"]) as stream, ZipFile(stream) as doc:
            if doc.namelist().count("document.json") != 1:
                raise ValueError("ambiguous drawing archive")
            title = json.loads(doc.read("document.json"))["name"]
        if not isinstance(title, str) or not title:
            raise ValueError("missing title in embedded drawing")
        steps = json.loads(z.read("model.json"))["steps"]
        order = [step["name"] for step in steps]
        if (
            not order
            or len(set(order)) != len(order)
            or any(step["method"]["type"] != "iga" for step in steps)
        ):
            raise ValueError("expected distinct saved IGA steps")
    return title, order


def decode(raw, study, name, order):
    """Reject failed commands, unresolved sets and partial results."""
    replies = json.loads(raw)
    if not isinstance(replies, list) or len(replies) != 2:
        raise ValueError("expected a file.open and a solve.run reply")
    opened, solved = replies
    if (
        opened["design"] != name
        or Path(opened["path"]).resolve() != study.resolve()
        or opened["mismatched"] != []
        or not {"sets", "references", "mesh_bodies", "seeds"} <= opened["stale"].keys()
        or any(v != [] for v in opened["stale"].values())
    ):
        raise ValueError("unexpected design or stale geometry")
    if [step["step"] for step in solved["steps"]] != order:
        raise ValueError("incomplete or unexpected step list")
    for step in solved["steps"]:
        summary = step["summary"]
        if (
            step["step"] != summary["step"]
            or summary["method"] != "iga"
            or type(summary["strain_energy"]) not in (int, float)
            or not 0 < summary["strain_energy"] < math.inf
        ):
            raise ValueError("expected a solved IGA step")
    return solved


def solve(tool, source):
    """Reopen only a temporary copy. Neither the CAD file nor a grid is passed."""
    if source.suffix != ".fc":
        raise ValueError("expected a saved .fc project")
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        local = root / source.name
        local.write_bytes(source.read_bytes())
        name, order = embedded(local)
        commands = [
            {"command": "file.open", "params": {"path": str(local)}},
            {"command": "solve.run", "params": {}},
        ]
        script = root / "commands.json"
        script.write_text(json.dumps(commands), encoding="utf-8")
        proc = subprocess.run(
            [tool.resolve(strict=True), "run", "--results", script],
            cwd=root,
            capture_output=True,
            text=True,
            timeout=3600,
            env=dict(
                os.environ,
                RAYON_NUM_THREADS="2",
                OMP_NUM_THREADS="1",
                OPENBLAS_NUM_THREADS="1",
            ),
        )
        if proc.returncode:
            raise RuntimeError(proc.stderr[-1200:] or "FieldCraft command failed")
        return decode(proc.stdout, local, name, order)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--cli", type=Path, default=os.environ.get("FIELDCRAFT_CLI"))
    args = parser.parse_args()
    if args.cli is None:
        parser.error("supply --cli or set FIELDCRAFT_CLI to the executable path")
    print(json.dumps(solve(args.cli, args.study), allow_nan=False))
