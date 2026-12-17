"""Reproduce the disconnected-support audit on the two typed sweeps."""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

import numpy as np
from mixed_connectivity import components, duplicate, statistics
from mixed_moments import ARCHIVE
from mixed_physical import extract, grids, integrate


def check(model, local):
    grid = grids(model, 9, local)
    leaves, groups = components(model, grid)
    _, other = components(dict(model, sections=model["sections"][::-1]), grid)
    np.testing.assert_array_equal(list(map(len, groups)), list(map(len, other)))
    m = integrate(model, grid)[0]
    active = np.flatnonzero(np.concatenate([t[:, 0] > 0 for t in m]))
    np.testing.assert_array_equal(active, np.unique(leaves))
    source, _, ops = duplicate(grid, leaves, groups)
    for op, _ in ops:
        np.testing.assert_array_equal(np.asarray(op.sum(1)).ravel(), 1.0)
    return dict(statistics(leaves, groups), copies=len(source))


def compare(kernel, folder):
    with zipfile.ZipFile(ARCHIVE) as z:
        doc = json.loads(z.read("feature.json"))
    doc.pop("body", None)
    output = dict(archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())
    for name in ("rounded", "plain"):
        src = folder / "input.json"
        src.write_text(json.dumps(doc))
        model = extract(kernel, src, "partial")
        case = {}
        for label in ("uniform", "local"):
            try:
                case[label] = check(model, label == "local")
            except ValueError as exc:
                case[label] = dict(refusal=str(exc))
        output[name] = case
        doc["edits"].pop()
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--kernel", type=Path, required=True)
    with tempfile.TemporaryDirectory() as folder:
        result = compare(p.parse_args().kernel, Path(folder))
    print(json.dumps(result, indent=2, allow_nan=False))
    if "refusal" in str(result):
        raise SystemExit(1)
