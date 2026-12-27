"""Evaluate the frozen face problem and report physical displacement probes."""

from pathlib import Path
import itertools, sys, json, subprocess
import numpy as np


def run(solver, path, selector, h, local=False):
    args = [solver, "--faces", "feature-1", selector, "1"]
    if local:
        args.append("--resolve-load")
    for p in json.loads(path.read_text())["parents"]:
        c = np.array(p["controls"], float)
        a, b = c[[0, -1], 2] / c[[0, -1], 3]
        for u, v, w in itertools.product((0.25, 0.75), (0.25, 0.75), (0.35, 0.8)):
            args.extend(["--at", p["id"], str(u), str(v), str(a + w * (b - a))])
    r = subprocess.run([*args, str(h), path], text=True, capture_output=True)
    records = []
    for line in r.stderr.splitlines():
        if line.startswith("sample "):
            records.append(json.loads("[" + line[7:].replace("] [", "],[") + "]"))
        else:
            print(line, flush=True)
    if r.returncode:
        print("refused", path, h, flush=True)
        return
    _, count, work, *_ = r.stdout.split()
    print(path, h, count, float(work) / 2, flush=True)
    P, U, _ = map(np.array, zip(*records))
    np.savez_compressed(
        path.with_suffix(f".local.{h}.npz" if local else f".{h}.npz"),
        P=P,
        U=U,
        energy=float(work) / 2,
    )


if __name__ == "__main__":
    local = sys.argv[4:] == ["--resolve-load"]
    for h in (3,) if local else (6, 4, 3, 2):
        run(sys.argv[1], Path(sys.argv[2]), sys.argv[3], h, local)
