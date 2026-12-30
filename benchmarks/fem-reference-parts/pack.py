"""Bundle the editable CAD, the separate placement and the portable FieldCraft study."""

import argparse
import csv
import gzip
import subprocess
import json
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from designs import pack_companions
from ledger import case_files, HERE, read, sha
from records import dump, study, check

GUIDE = """# Public spline examples

1. Unzip the complete folder. In SolidCraft, open the .sc file, edit a timeline
   feature and save a copy. The edits/ folder contains one checked change for
   each drawing. See dimensions.csv for the parameter and both radii in mm.
2. The native/ files describe the exact saved revision. Recreate them after
   any change. Never apply old analysis data to a new drawing. Open the CAD
   source in SolidCraft and use Volumes IGA on the admitted strict subset.
   The analytical trivariates are companions, separate from the CAD timeline.
   For an offline rebuild, see refresh.py in benchmarks/fem-reference-parts.
   Bounded placements require the explicit --allow-bounded switch. In
   particular the rod and fork keep the original CAD. Their analysis companions
   also carry bounded contact receipts for the placed model.
3. In the IGA-enabled FieldCraft fork, open the .fc, select the desired
   study step and solve. The original source is embedded. The saved studies
   contain the conditions and a uniform IGA setting, without cached results.
   The paired studies under edits/ use geometry.open in keep mode, with the
   revised drawing embedded and the same model, loads, supports and grid.
   For another revision reopen the design with the keep option and verify
   named sets and units before solving. The STEP is for the FEM comparison.
4. abaqus_lug is the full drawing. abaqus_lug_half has the study. Its two
   symmetry solutions must be combined point by point as vectors and tensors.
   The five MAMBO models are simplified, and loads on these and the bridge
   were chosen for the benchmark. See the review and the original notes.
   Local stresses on the default grids are not qualified for sizing.
"""


def manifest(archive):
    from hashlib import sha256

    with ZipFile(archive) as files:
        names = files.namelist()
        if len(set(names)) != len(names):
            raise ValueError("duplicate files in archive")
        lines = [f"{sha256(files.read(n)).hexdigest()}  {n}\n" for n in sorted(names)]
    with archive.with_suffix(".sha256").open("x", encoding="utf-8") as f:
        f.writelines(lines)


def zipfolder(folder, archive):
    with ZipFile(archive, "x") as z:
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                name = path.relative_to(folder).as_posix()
                z.writestr(
                    ZipInfo(name),
                    path.read_bytes(),
                    compress_type=ZIP_DEFLATED,
                    compresslevel=7,
                )
    with ZipFile(archive) as z:
        if z.testzip() is not None or len(z.namelist()) != len(set(z.namelist())):
            raise ValueError("damaged archive")
    manifest(archive)


def native(source, kind, folder, audit):
    folder.mkdir()
    raw = source / kind
    if sha(raw / "placed.body.json") != audit["body_sha256"]:
        raise ValueError("stale placement")
    packed = pack_companions(raw, folder)
    if packed:
        for p in raw.glob("placed.*"):
            if (
                p.suffix in (".step", ".json")
                and gzip.decompress((folder / (p.name + ".gz")).read_bytes())
                != p.read_bytes()
            ):
                raise ValueError("lossy companion pack")
    dump(
        folder / "verification.json",
        dict(comparison=read(source / f"{kind}.verify.json"), native=audit),
    )


def update(engine, original, edit, source, case):
    drawing = edit / (source + "-edited.sc")
    dest = edit / (original.stem + "-edited.fc")
    result = subprocess.run(
        [engine, "--update", original, drawing.name, dest.name],
        text=True,
        cwd=edit,
        capture_output=True,
        timeout=600,
        check=True,
    )
    status = json.loads(result.stdout)
    if (
        status["model"] != "kept"
        or not status["related"]
        or any(status.get(k) for k in ("mismatched", "renamed", "warnings", "errors"))
        or any(status["stale"].values())
    ):
        raise ValueError(f"{source}: inspect updated study: {status}")
    study(dest, drawing, case)
    with ZipFile(original) as a, ZipFile(dest) as b:
        if json.loads(a.read("model.json")) != json.loads(b.read("model.json")):
            raise ValueError("the saved study changed during geometry update")
    dump(edit / "transfer.json", status)


def bundle(drawings, run, root, engine):
    cases = {read(p)["history"]: read(p) for p in case_files([])}
    table = []
    for name in read(HERE / "designs.json"):
        source = drawings / name
        checks = read(source / "checks.json")
        data = root / name
        data.mkdir()
        drawing = source / (name + ".sc")
        if checks["sha256"] != sha(drawing):
            raise ValueError("stale drawing")
        shutil.copyfile(drawing, data / drawing.name)
        native(source, "source", data / "native", checks["source"])
        edit = root / "edits" / name
        edit.mkdir(parents=True)
        shutil.copyfile(source / "edited.sc", edit / (name + "-edited.sc"))
        native(source, "edited", edit / "native", checks["edited"])
        paired = ""
        if name in cases:
            case = cases[name]
            folder = run / case["name"] / "design"
            if check(folder)["drawing"] != sha(drawing):
                raise ValueError("paired study not made from distributed drawing")
            fc = folder / (case["name"] + ".fc")
            study(fc, drawing, case)
            paired = fc.name
            update(engine, fc, edit, name, case)
            for file in (
                fc,
                folder / (case["name"] + ".step"),
                folder / "surfaces.json",
            ):
                shutil.copyfile(file, data / file.name)
            shutil.copyfile(
                HERE / "cases" / (case["name"] + ".json"), data / "conditions.json"
            )
        table.append(
            dict(
                drawing=name,
                parameter=checks["parameter"],
                original_mm=checks["before"],
                edited_mm=checks["after"],
                parents=checks["source"]["parents"],
                role=checks["source"]["construction"],
                fc=paired,
            )
        )
    with (root / "dimensions.csv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=table[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    (root / "README.md").write_text(GUIDE)
    return table


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("drawings", type=Path)
    opt.add_argument("run", type=Path)
    opt.add_argument("archive", type=Path)
    opt.add_argument("--engine", type=Path, required=True)
    args = opt.parse_args()
    with tempfile.TemporaryDirectory(dir=args.archive.parent) as tmp:
        folder = Path(tmp)
        rows = bundle(
            args.drawings.resolve(),
            args.run.resolve(),
            folder.resolve(),
            args.engine.resolve(),
        )
        zipfolder(folder, args.archive)
        print(len(rows), "designs,", sum(bool(r["fc"]) for r in rows), "studies")
