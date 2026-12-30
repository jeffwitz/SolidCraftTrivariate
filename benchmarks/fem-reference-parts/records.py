"""Atomic receipts for a sequential replay. Leave failed attempts visible."""

from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile

from ledger import read, sha


def dump(path, obj):
    with path.open("x") as stream:
        json.dump(obj, stream, allow_nan=False, sort_keys=True, indent=2)
        stream.write("\n")


def hashes(folder):
    return {
        p.name: sha(p)
        for p in sorted(folder.iterdir())
        if p.is_file() and p.name != "receipt.json"
    }


def check(folder, expected=None):
    info = read(folder / "receipt.json")
    if info["files"] != hashes(folder):
        raise ValueError(f"{folder}: changed output")
    if expected is not None and info["inputs"] != expected:
        raise ValueError(f"{folder}: inputs changed, select a new output directory")
    return info["inputs"]


@contextmanager
def stage(dest, inputs, resume):
    if dest.exists():
        if not resume:
            raise FileExistsError(f"{dest}: choose --resume or a new output directory")
        check(dest, inputs)
        yield None
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    attempt = Path(tempfile.mkdtemp(dir=dest.parent, prefix=f".{dest.name}-"))
    try:
        yield attempt
        dump(attempt / "receipt.json", {"inputs": inputs, "files": hashes(attempt)})
        attempt.rename(dest)
    except BaseException as e:
        dump(attempt / "failure.json", {"inputs": inputs, "error": repr(e)})
        raise


def study(path, source, case):
    with ZipFile(path) as z:
        if z.testzip():
            raise ValueError("damaged FieldCraft study")
        meta = json.loads(z.read("fieldcraft.json"))["geometry"]["design"]
        model = json.loads(z.read("model.json"))
        if (
            meta["path"] != source.name
            or sha(source) != meta["sha256"]
            or hashlib.sha256(z.read(meta["embedded"])).hexdigest() != meta["sha256"]
        ):
            raise ValueError("source drawing not embedded")
    verify_model(model, case)
    spacing = min(r["spacing"] for r in case["iga"] if r["resolve"] == "native_uniform")
    if len(model["steps"]) != len(case["steps"]):
        raise ValueError("steps missing")
    for step, saved in zip(case["steps"], model["steps"], strict=True):
        if (
            step["name"] != saved["name"]
            or saved["method"]["type"] != "iga"
            or saved["method"]["resolve"] != "native_uniform"
            or abs(1e3 * saved["method"]["spacing"] - spacing) > 1e-10
            or len(saved["boundary_conditions"]) != len(step["supports"])
            or len(saved["loads"]) != len(step["loads"])
        ):
            raise ValueError(f"lost {step['name']} settings")


def verify_model(model, case):
    """Check the SI study against the mm, N and MPa case, independently of the solve."""
    [part] = model["sets"]["PART"]["geometry"]
    body = part["body"]
    section = model["sections"]["Solid"]
    mat = model["materials"][section["material"]]["elastic"]
    if (
        part != dict(body=body)
        or section["set"] != "PART"
        or section["kind"]["type"] != "solid"
        or mat
        != dict(type="isotropic", young=case["young"] * 1e6, poisson=case["poisson"])
    ):
        raise ValueError("section, material or units changed")
    for group, faces in case["sets"].items():
        items = model["sets"][group]["geometry"]
        if any(s["body"] != body for s in items) or sorted(
            s["face"] for s in items
        ) != sorted(faces):
            raise ValueError(f"{group}: changed geometry selection")
    for step, saved in zip(case["steps"], model["steps"], strict=True):
        if saved["procedure"]["type"] != "static":
            raise ValueError("unexpected analysis type")
        for key, expected in zip(
            saved["boundary_conditions"], step["supports"], strict=True
        ):
            actual = model["boundary_conditions"][key]
            values = [None if x is None else x / 1000 for x in expected["values"]]
            if actual != dict(
                type="displacement",
                target={"set": expected["set"]},
                values=values + [None] * 3,
            ):
                raise ValueError(f"{key}: support or component changed")
        for key, expected in zip(saved["loads"], step["loads"], strict=True):
            group = expected["set"]
            if "pressure" in expected:
                load = dict(
                    type="pressure", set=group, magnitude=expected["pressure"] * 1e6
                )
            else:
                load = dict(
                    type="force",
                    target={"set": group},
                    vector=expected["force"],
                    distribution="total",
                )
            if model["loads"][key] != load:
                raise ValueError(f"{key}: wrong load or unit")
