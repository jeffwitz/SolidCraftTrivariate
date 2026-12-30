#!/usr/bin/env python3
"""Exercise the pre-existing SolidCraft test host on archived or regenerated drawings."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import shutil
import subprocess
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
PLUGIN = ROOT / "plugins/solidcraft-trivariate"
ARCHIVE = ROOT / "docs/results/public-fem-replay/drawings.zip"


def corpus(extra):
    with ZipFile(ARCHIVE) as z:
        drawings = [Path(p) for p in z.namelist() if p.endswith(".sc")]
        if len(drawings) != 20:
            raise ValueError("incomplete archive")
        for path in drawings:
            data = z.read(str(path))
            native = str(path.parent / "native") + "/"
            info = json.loads(z.read(native + "verification.json"))["native"]
            contact = (info.get("contacts") or {}).get("count", 0)
            raw = z.read(native + "placed.contacts.txt") if contact else b""
            sizes = [
                z.getinfo(native + "placed." + k).file_size
                for k in ("body.json", "step")
            ]
            yield path.name, data, sizes, contact, raw
    if extra:
        for folder in sorted(extra.iterdir()):
            if not folder.is_dir():
                continue
            prefix = folder / "source"
            if not (prefix / "placed.body.json").is_file():
                continue
            path = folder / (folder.name + ".sc")
            contacts = prefix / "placed.contacts.txt"
            raw = contacts.read_bytes() if contacts.is_file() else b""
            sizes = [
                (prefix / ("placed." + k)).stat().st_size for k in ("body.json", "step")
            ]
            yield path.name, path.read_bytes(), sizes, len(raw.splitlines()), raw


def install(target, wasm):
    stage = target / PLUGIN.name
    shutil.copytree(PLUGIN / "icons", stage / "icons")
    tests = stage / "tests"
    shutil.copytree(PLUGIN / "tests", tests)
    shutil.copyfile(PLUGIN / "plugin.json", stage / "plugin.json")
    shutil.copyfile(wasm, stage / "solidcraft-trivariate.wasm")
    return tests


def add(tests, source):
    name, data, sizes, count, raw = source
    key = Path(name).stem
    if (tests / name).exists():
        raise ValueError("repeated design")
    (tests / name).write_bytes(data)
    case = json.loads((PLUGIN / "tests/snapshot-timeline.json").read_text())
    case.update(design=name, params=dict(review_contacts=True))
    prefix = "review" if count else "placed"
    outputs = dict(body="body.json", step="step", timeline="timeline.json")
    expect = dict(
        cad_operand_updated=False, host_verified=False, analysis_admitted=False
    )
    if count:
        outputs["contacts"] = "contacts.txt"
        values = []
        for line in raw.decode().splitlines():
            _, bound = line.rsplit(" bound_mm2 ", 1)
            values.append(Fraction(bound.split()[0]))
        if len(values) != count or not all(v > 0 for v in values):
            raise ValueError("invalid contact ledger")
        expect.update(displaced_contacts=count, contact_bound_mm2=str(max(values)))
    gz = ".gz" if max(*sizes, len(raw)) > 1 << 20 else ""
    files = {k: f"{prefix}.{v}{gz}" for k, v in outputs.items()}
    case["expect"] = dict(
        files=["companion/" + f for f in files.values()],
        reply=dict(result={**expect, **files}),
        model=dict(body_count=1),
    )
    (tests / f"review-{key}.json").write_text(json.dumps(case))
    if count:
        case["params"] = dict(build_placed=True)
        case["expect"] = dict(
            error="invalid_input",
            message="host review requires undisplaced contacts",
            model=dict(body_count=1),
        )
        (tests / f"strict-{key}.json").write_text(json.dumps(case))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("wasm", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--sections", type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    tests = install(args.out, args.wasm)
    for source in corpus(args.sections):
        add(tests, source)
    subprocess.run(
        [
            "solidcraft-cli",
            "plugin",
            "test",
            tests.parent,
            "--require-cases",
            "--out",
            args.out / "results",
        ],
        check=True,
    )


if __name__ == "__main__":
    main()
