"""Compare the opt-in Rust solve against the independent Python snapshots."""

import argparse
import subprocess
import tempfile
from pathlib import Path
from replay import make_bodies

CASES = {
    "gestures_13_two_stacked_bosses": (
        62500.88453960011,
        72,
        16,
        {6: (17055, 789.0506904950776), 4: (31530, 791.4410465925216)},
    ),
    "placement_08_plate_boss_cut_by_step": (
        38698.8995106877,
        47,
        9,
        {6: (13788, 508.8664147182959), 4: (23586, 509.2210917323579)},
    ),
}


def replay(args):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        make_bodies(args, folder, CASES)
        for name, (volume, marks, gauges, grids) in CASES.items():
            body = folder / (name + ".body.json")
            before = body.read_bytes()
            for h, (size, work) in grids.items():
                line = subprocess.check_output(
                    [args.solver, "--cubic", str(h), body], text=True
                )
                path, n, w, v, r, m, g, j, a = line.rsplit(maxsplit=8)
                assert Path(path) == body and body.read_bytes() == before
                assert (int(n), int(m), int(g)) == (size, marks, gauges)
                errors = [
                    abs(float(w) / work - 1),
                    abs(float(v) / volume - 1),
                    *map(float, (r, j, a)),
                ]
                assert all(0 <= x < 1e-8 for x in errors), line
                print(name, h, size, *errors, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--builder", type=Path, required=True)
    replay(parser.parse_args())
