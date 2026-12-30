"""Replay unloaded counterexamples in fresh SolidCraft files. Preserve negative results."""

import argparse
from pathlib import Path
import subprocess
from ledger import read, sha, guard, HERE
from designs import cli, timeline, features, place, compare, cut
from records import dump


def diagnose(tools, path, out):
    out.mkdir()
    create = out / "create.json"
    dump(create, read(path)["script"])
    drawing = out / (path.stem + ".sc")
    cli(create, "--save", drawing, "--results")
    inspect = out / "inspect.json"
    dump(inspect, {"commands": [{"command": "timeline.export_script", "params": {}}]})
    current = timeline(drawing, inspect)
    if len(features(current)) != len(read(path)["script"]["commands"]):
        raise ValueError("history changed")
    dump(out / "source.json", current)
    info = cli("--in", drawing)
    if info["body_count"] != 1 or not info["bodies"][0]["closed"]:
        raise ValueError("expected a single closed solid")
    dump(out / "source.summary.json", info["bodies"][0])
    cli("--in", drawing, "--out", out / "source.step")
    result = dict(
        name=path.stem,
        source_sha256=sha(path),
        drawing_sha256=sha(drawing),
        host_mm3=info["bodies"][0]["volume_mm3"],
    )
    try:
        audit = place(
            tools / "replay_native_history", out, "source", tools / "wide_columns"
        )
    except RuntimeError as err:
        result.update(status="refused", reason=str(err).strip())
    else:
        verify = compare(tools / "material", out, "source")
        result.update(status="placed", native=audit, comparison=verify)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tools", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--cases", type=Path, default=HERE / "refused")
    parser.add_argument("--reserve-gib", type=float, default=100)
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(exist_ok=False, parents=True)
    records = []
    for src in sorted(args.cases.glob("*.json")):
        guard(root, args.reserve_gib)
        try:
            row = diagnose(args.tools.resolve(), src, root / src.stem)
        except subprocess.TimeoutExpired as e:
            row = dict(name=src.stem, status="timeout", seconds=e.timeout)
        except Exception as e:
            row = dict(name=src.stem, status="indeterminate", reason=str(e))
        dump(root / src.stem / "result.json", row)
        records.append(row)
        print(src.stem, row["status"], row.get("reason", "")[:120], flush=True)
    if not records:
        raise ValueError("empty diagnostic set")
    dump(root / "index.json", records)
    if args.cases == HERE / "refused":
        same = cut(
            args.tools.resolve() / "material",
            root / "rod_web_from_0/source.step",
            root / "rod_web_from_minus_10/source.step",
        )
        dump(root / "equivalence.json", same)
        if same["extra"] or same["missing"]:
            raise ValueError("the two histories no longer conserve material")
    if any(r["status"] in ("timeout", "indeterminate") for r in records):
        raise SystemExit("inspect incomplete cases")


if __name__ == "__main__":
    main()
