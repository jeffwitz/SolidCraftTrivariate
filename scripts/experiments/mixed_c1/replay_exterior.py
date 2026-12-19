"""Read-only algebra and local mechanics on the audited crossing and a similarity."""

import sys
from pathlib import Path
import numpy as np
from exterior import extend
from ring_elastic import Patch
from replay_star import inputs
from test_turn import moved
from test_exterior import patch, check_space


def replay(folder):
    b, c, mat = inputs(folder)
    a = Patch(b, c, 16)
    t = Patch(moved(b), c, 16)
    if a.maps != t.maps or a.columns != t.columns:
        raise AssertionError("transformation")
    check_space(a)
    ring = a.ring
    print(
        "neighbors,attachments,joins,ends",
        len(ring.maps),
        len(ring.attachments),
        len(ring.joins),
        len(ring.ends),
        flush=True,
    )
    for d, count in [(4, 41), (5, 41), (6, 42), (-4, 4), (-6, 4), (-7, 4)]:
        s = extend(ring, a.inner.columns, abs(d), closed=d < 0)
        print(
            "degree",
            abs(d),
            "closed",
            d < 0,
            "allowed",
            len(s.allowed),
            "ring-only",
            s.free_exterior,
            flush=True,
        )
        if len(s.allowed) != count:
            raise AssertionError("unexpected trace compatibility")
    for m in (a, t):
        previous = None
        for n in (16, 20):
            sol, errors = patch(m, mat["young_mpa"], mat["poisson"], n)
            print(
                "q",
                n,
                "energy",
                sol.work,
                "residual",
                sol.residual,
                "tensor errors",
                errors,
                flush=True,
            )
            if previous is not None:
                np.testing.assert_allclose(sol.work, previous, atol=0, rtol=1e-8)
            previous = sol.work
        if m is a:
            baseline = previous
        else:
            np.testing.assert_allclose(
                previous, baseline * [8, 8, 2], atol=0, rtol=1e-8
            )
    print("PASS: local Neumann only")


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
