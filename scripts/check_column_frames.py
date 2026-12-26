"""Exercise the same box/cylinder histories in all planar signed permutations."""
from pathlib import Path
import json

from check_placed_cells import generate, replay, transform


def orbit(export):
    for mirrored in (False, True):
        for turn in range(4):
            candidate = transform(export, turn, 1, [0, 0, 0])
            if mirrored:
                for command in candidate["script"]["commands"]:
                    f = command["params"]["feature"]
                    if f["type"] == "box":
                        f["corner"][0] = -f["corner"][0] - int(f["length"])
                    else:
                        f["base"][0] *= -1
            yield candidate


def inputs(root):
    root.mkdir()
    generate(root / "seed")
    cases = root / "inputs"
    cases.mkdir()
    for path in sorted((root / "seed").glob("*.json")):
        for i, data in enumerate(orbit(json.loads(path.read_text()))):
            (cases / f"{path.stem}-{i}.json").write_text(json.dumps(data))


def public(exe, root):
    fixtures = Path(__file__).resolve().parents[1] / "tests" / "regressions"
    cases = root / "public"
    cases.mkdir()
    for folder in ("hidden_circles", "column_frames"):
        for path in sorted((fixtures / folder).glob("*.export.json")):
            name = path.name.split(".")[0]
            for i, data in enumerate(orbit(json.loads(path.read_text()))):
                # Include a second scale and a different physical origin.
                data = transform(data, 0, 2, [-13, 17, -8])
                (cases / f"{name}-{i}.json").write_text(json.dumps(data))
    results = replay(exe, cases, root / "public-results")
    if len(results) != 4 * 8 or not all(isinstance(r, list) for r in results.values()):
        raise ValueError("public orientation regression")


def check(exe, root):
    results = replay(exe, root / "inputs", root / "results")
    changed = []
    total = 0
    for raw in sorted((root / "seed").glob("*.json")):
        ok = [isinstance(results[f"{raw.stem}-{i}"], list) for i in range(8)]
        if len(set(ok)) != 1:
            changed.append((raw.stem, ok))
        total += sum(ok)
    print("assembled", total, "of", len(results), "changed", changed)
    if changed or total < 50 * 8:
        raise ValueError("orientation acceptance gate failed")


if __name__ == "__main__":
    import sys
    work = Path(sys.argv[2])
    inputs(work)
    exe = Path(sys.argv[1]).resolve()
    check(exe, work)
    public(exe, work)
