#!/usr/bin/env python3
"""Replay a reviewed section set with another build, without changing its layout."""

from argparse import ArgumentParser
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def content(path):
    data = path.read_bytes()
    if path.suffix == ".step":
        # Ignore only the STEP file timestamp. All DATA references, full
        # precision numbers, labels and entity order must be identical.
        data, n = re.subn(
            rb"(?m)^(FILE_NAME\('[^']*',')\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ('.*,.*)$",
            rb"\g<1>\g<2>",
            data,
        )
        if n != 1:
            raise ValueError(f"{path}: unexpected STEP header")
    return data


def sketch_contacts(source):
    """Independent check of the authored line and construction circle pairs."""
    sketches = {}
    result = set()
    for op in json.loads(source.read_text())["script"]["commands"]:
        feature = op["params"]["feature"]
        if feature["type"] == "sketch":
            sketches[feature["id"]] = feature["sketch"]
        if feature["type"] != "extrude":
            continue
        key = feature["sketch"]
        data = sketches[key]
        for c in data.get("constraints", []):
            if c["type"] == "tangent":
                pair = [data["curves"][c[k]] for k in ("a", "b")]
                line, guide = sorted(pair, key=lambda x: x["type"] != "line")
                if line["type"] == "line" and guide["type"] == "circle":
                    prefix = f"feature-{feature['id']}/sketch-{key}/"
                    result.add((prefix + line["id"], prefix + guide["id"]))
    return result


def ordinary(folder, info, binaries):
    """Call only the production-equivalent replay regardless of the oracle."""
    with TemporaryDirectory() as work:
        source = folder / "source.json"
        out = Path(work) / "candidate"
        run = subprocess.run(
            [binaries / "replay_native_history", source, out],
            capture_output=True,
            text=True,
            timeout=420,
        )
        if run.returncode:
            raise ValueError(f"{source}: {run.stderr}")
        report = run.stdout.strip().split("\t")
        if len(report) != 7:
            raise ValueError(f"{source}: incomplete candidate description")
        expected = {"placed.timeline.json": source}
        if info["status"] == "refused":
            old, prefix = folder / "review", "review"
            if report[3] != "column_transition":
                raise ValueError(f"{source}: transition evidence lost")
            for item in ("vertices.txt", "changes.tsv"):
                expected[item] = old / item
        else:
            old, prefix = folder / "source", "placed"
            if info["contacts"]:
                expected["placed.contacts.txt"] = old / "placed.contacts.txt"
        extra = set()
        if info["status"] == "refused" and (pairs := sketch_contacts(source)):
            extra.add("sketch-contacts.json")
            records = json.loads((out / "sketch-contacts.json").read_text())
            if (
                len(records) != len(pairs)
                or {(q["line"], q["guide"]) for q in records} != pairs
                or any(not isinstance(q["exact"], bool) for q in records)
            ):
                raise ValueError(f"{source}: changed sketch contact witnesses")
        for item in ("body.json", "step"):
            expected["placed." + item] = old / (prefix + "." + item)
        if set(expected) | extra != {p.name for p in out.iterdir()}:
            raise ValueError(f"{source}: unexpected set of outputs")
        for name, reference in expected.items():
            if content(out / name) != content(reference):
                raise ValueError(f"{source}: different {name}")


def rebuild(folder, info, binaries):
    with TemporaryDirectory() as work:
        new = Path(work)
        source = folder / "source.json"
        primary = subprocess.run(
            [binaries / "wide_columns", source, new / "placed", "--oriented"],
            capture_output=True,
            text=True,
            timeout=420,
        )
        if info["status"] == "refused":
            if (
                primary.returncode != 1
                or primary.stderr.strip() != info["reason"]
                or any(new.iterdir())
            ):
                raise ValueError(f"{source}: changed refusal or partial write")
            subprocess.run(
                [binaries / "audit_tangent_columns", source, new / "review"],
                capture_output=True,
                check=True,
                timeout=420,
            )
            old, new = folder / "review", new / "review"
            required = {
                "review.body.json",
                "review.step",
                "changes.tsv",
                "vertices.txt",
            }
        else:
            primary.check_returncode()
            old = folder / "source"
            required = {"placed.body.json", "placed.step", "placed.clock.txt"}
            # The host replay removes a zero-length contact log. The
            # raw example always writes one, even for an exact construction.
            required.add("placed.contacts.txt")
        if {p.name for p in new.iterdir()} != required:
            raise ValueError(f"{source}: changed outputs")
        for filename in sorted(required):
            expected = (
                b""
                if filename == "placed.contacts.txt" and not info["contacts"]
                else content(old / filename)
            )
            if expected != content(new / filename):
                raise ValueError(f"{source}: different {filename}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("review", type=Path, help="directory produced by review.py")
    parser.add_argument("bin", type=Path, help="candidate release examples directory")
    parser.add_argument(
        "--diagnostics", action="store_true", help="also check individual layout tools"
    )
    args = parser.parse_args()
    records = json.loads((args.review / "results.json").read_bytes())
    summary = json.loads((args.review / "review.json").read_bytes())
    if not records or set(records) != set(summary):
        raise ValueError("incomplete reference decision table")
    aliases = args.review / "aliases.json"
    if aliases.exists():
        records.update(json.loads(aliases.read_bytes()))
    for key, info in sorted(records.items()):
        ordinary(args.review / key, info, args.bin.resolve())
        if args.diagnostics:
            rebuild(args.review / key, info, args.bin.resolve())
        print(key, "unchanged", flush=True)


if __name__ == "__main__":
    main()
