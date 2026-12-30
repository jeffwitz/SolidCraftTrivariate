"""Archive compact receipts, including skipped and refused solves, without FEM scratch."""

from pathlib import Path
import tempfile
import shutil
import argparse

from ledger import sha, read, case_files, levels
from records import dump, check
from pack import zipfolder
from summarise import read_checked


def copy_files(source, dest, names):
    dest.mkdir(exist_ok=True, parents=True)
    for name in names:
        shutil.copyfile(source / name, dest / name)


def case_evidence(source, target, case, diag):
    base = source / case["name"]
    dest = target / "solves" / case["name"]
    for folder in ("design", "iga"):
        names = ["records.jsonl", "receipt.json", "log.txt"]
        if folder == "design":
            names.append("surfaces.json")
        copy_files(base / folder, dest / folder, names)
    for bucket in ["tet"] + (["plain"] if case["name"] == "abaqus_lug" else []):
        for i in range(len(levels(case))):
            folder = Path(bucket) / str(i)
            check(base / folder)
            copy_files(
                base / folder,
                dest / folder,
                ["records.jsonl", "receipt.json", "log.txt"]
                + (["case.json"] if bucket == "plain" else []),
            )
    if case["name"] == "calculix_stepped_shaft":
        from host_probes import report

        _, verdicts = report(diag, base / "iga")
        if read(diag / "host/checks.json") != verdicts:
            raise ValueError("lost probe verdicts")
        print("Coordinate and selected-parent verdicts", verdicts)


def collect(dest, run, drawings, diagnostics, numerical, tables, env, tools, saved):
    dump(dest / "tools.json", read(tools / "tools.json"))
    dump(dest / "environment.json", read(env))
    for path in case_files([]):
        read_checked(run, path)
        case_evidence(run, dest, read(path), numerical)
        replay = read(saved / (path.stem + ".json"))
        if replay["tool"] != sha(tools / "fieldcraft_case") or replay["study"] != sha(
            run / path.stem / "design" / (path.stem + ".fc")
        ):
            raise ValueError(f"{path.stem}: inconsistent Solve input")
    copy_files(
        saved,
        dest / "saved",
        [
            "saved.csv",
            *(p.name for p in case_files([])),
            *(p.stem + "-edited.json" for p in case_files([])),
        ],
    )
    for drawing in sorted(drawings.iterdir()):
        if not (drawing / "checks.json").is_file():
            continue
        copy_files(
            drawing,
            dest / "drawings" / drawing.name,
            ["checks.json", "edited.verify.json", "source.verify.json"],
        )
    copy_files(diagnostics, dest / "diagnostics", ["index.json", "equivalence.json"])
    for row in read(diagnostics / "index.json"):
        folder = diagnostics / row["name"]
        dest_case = dest / "diagnostics" / row["name"]
        drawing = row["name"] + ".sc"
        if row["drawing_sha256"] != sha(folder / drawing):
            raise ValueError(f"{drawing}: different counterexample")
        copy_files(folder, dest_case, [drawing, "source.json", "result.json"])
        if row["status"] == "placed":
            copy_files(
                folder / "source", dest_case, ["placed.body.json", "placed.step"]
            )
            if sha(dest_case / "placed.body.json") != row["native"]["body_sha256"]:
                raise ValueError(f"{drawing}: different placement")
    for directory in (
        "axis",
        "ring",
        "native-diagnostic",
        "knots",
        "paired",
        "stored",
        "host",
    ):
        copy_files(
            numerical / directory,
            dest / directory,
            [p.name for p in (numerical / directory).glob("*.json")],
        )
    copy_files(numerical / "stored", dest / "stored", ["stored.csv"])
    copy_files(numerical / "host", dest / "host", ["host.csv"])
    for name, folder in (("tables", tables), ("stress", numerical / "stress")):
        copy_files(
            folder,
            dest / name,
            sorted(p.name for p in folder.iterdir() if p.suffix in (".csv", ".json")),
        )
    for path in dest.rglob("*"):
        if path.is_file() and any(
            x in path.read_bytes() for x in (b"/home/", b"/tmp/")
        ):
            raise ValueError(f"unexpected local path: {path.name}")
    hashes = {
        p.relative_to(dest).as_posix(): sha(p)
        for p in sorted(dest.rglob("*"))
        if p.is_file()
    }
    dump(dest / "sha256.json", hashes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--tools", type=Path)
    args = parser.parse_args()
    root = args.work
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        dest = Path(tmp)
        collect(
            dest,
            root / "solves",
            root / "drawings",
            root / "diagnostics",
            root,
            root / "tables",
            root / "environment.json",
            args.tools or root / "tools",
            root / "saved",
        )
        zipfolder(dest, root / "observations.zip")
