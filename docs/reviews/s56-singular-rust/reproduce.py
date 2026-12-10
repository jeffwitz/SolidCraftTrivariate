"""Run the bounded reception from a clean checkout with an explicitly built Rust solver."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

from oracle import ROOT, FEATURES
from compare import ORDERS


def reproduce(out, binary):
    out.mkdir(parents=True, exist_ok=False)
    here = Path(__file__).resolve().parent
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def run(*args):
        subprocess.run([sys.executable, *map(str, args)], env=env, check=True)

    run(here / "oracle.py", out / "oracle")
    run(here / "boundary.py", out / "oracle" / "boundary.json")
    for case, feature in FEATURES.items():
        for rule, q in ORDERS:
            job = out / "oracle" / f"{case}-{rule}-{q}" / "job.json"
            run(
                ROOT / "scripts/solve_native.py",
                "--engine",
                "rust",
                "--rust-polynomial",
                binary,
                "--field",
                "certified-polynomial-q2-c0",
                "--quadrature",
                rule,
                "--stiffness",
                "--model",
                feature,
                "--job",
                job,
                "--output",
                out / f"{case}-{rule}-{q}",
            )
    run(here / "compare.py", out, out / "reception")
    run(here / "package.py", out, out / "reception", out / "reception.zip")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("solver", type=Path)
    a = parser.parse_args()
    reproduce(a.out.resolve(), a.solver.resolve())
