"""Regression checks for native edit replay and optional sketch rail extraction."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def archived_inputs():
    root = Path("docs/reviews")
    for path in (
        root / "native-chamfer-gismo/chamfer-reception.zip",
        Path("docs/results/crossed-localization/inputs.zip"),
    ):
        with ZipFile(path) as archive:
            yield archive.read("feature.json")
    yield (root / "compact-pocket-fillet-rails/native-feature.json").read_bytes()


def original(kernel, work, raw):
    source = work / "feature.json"
    source.write_bytes(raw)
    target = work / "boundary.step"
    out = subprocess.check_output([kernel, "audit-native-feature", source, target])
    result = json.loads(out)
    assert source.read_bytes() == raw
    assert result["revision"] == "sha256:" + hashlib.sha256(raw).hexdigest()
    assert result["definition_reproduces_body"] is True
    assert result["body_digest"] == json.loads(raw)["body_digest"]
    print(result["operations"], result["body_digest"], flush=True)
    target.unlink()


def transformed(raw, scale):
    feature = json.loads(raw)
    section, edits = feature["section"], feature["edits"]
    base, cut = section["base"], edits[0]["request"]
    through, = base["operations"]
    # Turn the base in its sketch plane. The second sketch is expressed
    # in the moving attachment frame, so it only changes scale.
    dx, dy = 31, -17
    for loop in (base["outer"], through, cut["profile"]):
        for entity in loop["nurbs_entities"]:
            for point in entity["controls"]:
                x, y, w = point
                if loop is cut["profile"]:
                    point[:2] = scale * x, scale * y
                else:
                    point[:2] = dx * w - scale * y, dy * w + scale * x
    base["height_mm"] *= scale
    through["z_interval_mm"] = [v * scale for v in through["z_interval_mm"]]
    for key, row in cut["frame"].items():
        x, y, z = (int(t["numerator"]) for t in row)
        assert all(t["denominator"] == "1" for t in row)
        xyz = (dx - scale * y, dy + scale * x, scale * z) if key == "origin" else (-y, x, z)
        for t, v in zip(row, xyz, strict=True):
            t["numerator"] = str(v)
    depth = cut["depth"]
    depth["numerator"] = str(int(depth["numerator"]) * scale)
    edits[1]["operation"]["radius_mm"][0] *= scale
    # No cached geometry. This subset is for the operation reader only.
    return {"section": section, "edits": edits}


def exercise(binary, path, cross, chamfer):
    def run(data):
        path.write_text(json.dumps(data))
        return subprocess.run([binary, path, "--coupled"], capture_output=True, text=True)

    data = transformed(cross, 1)
    data["edits"][1]["operation"] = json.loads(chamfer)["edits"][-1]["operation"]
    denied = run(data)
    assert denied.returncode and "mixed_unsupported_treatment" in denied.stderr, denied
    for factor in (1, 2):
        data = transformed(cross, factor)
        for length in (1, 2):
            case = {**data, "edits": data["edits"][:length]}
            result = run(case)
            assert result.returncode == 0, result.stderr
            print(f"scale={factor} edits={length}", result.stdout, flush=True)
            sizes = dict(re.findall(r"(\w+)=(\d+)", result.stdout))
            assert 0 < int(sizes["support_max"]) <= 64
            assert int(sizes["partial"]) > 0 and int(sizes["controls"]) > 0
            if factor == 1:
                # A rigid change of frame must retain the original layout.
                expected = ([65, 95, 254], [90, 353, 539])[length - 1]
                assert f"existing={expected}" in result.stdout


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.work) as folder:
        work = Path(folder)
        chamfer, cross, pocket = archived_inputs()
        for raw in (chamfer, cross, pocket):
            original(args.release / "solidcraft-trivariate", work, raw)
        exercise(args.release / "examples/post_uspline", work / "operations.json", cross, chamfer)
