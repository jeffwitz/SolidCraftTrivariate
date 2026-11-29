#!/usr/bin/env python3
"""Regenerate the seeded planar offset corpus (no production imports)."""
import json
import random
from fractions import Fraction as F
from pathlib import Path


OUT = Path(__file__).with_name("offset_corpus.json")
SEED = 271828


def s(q):
    q = F(q)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def main():
    rng = random.Random(SEED)
    base = json.loads(OUT.read_text())
    cases = [c for c in base["cases"] if not c["id"].startswith("seeded-line-")]
    triples = [(m * m - n * n, 2 * m * n, m * m + n * n)
               for m in range(2, 12) for n in range(1, m) if (m - n) % 2]
    for i in range(50):
        a, b, norm = triples[i % len(triples)]
        scale = F(rng.randint(1, 9), rng.randint(1, 5))
        x0, y0 = F(rng.randint(-8, 8), 3), F(rng.randint(-8, 8), 5)
        x1, y1 = x0 + scale * a, y0 + scale * b
        distance = F(rng.randint(1, 5), rng.randint(2, 11))
        side = "left" if i % 2 == 0 else "right"
        sign = 1 if side == "left" else -1
        nx, ny = -sign * F(b, norm), sign * F(a, norm)
        dx, dy = distance * nx, distance * ny
        lo = F(rng.randint(-5, 0), rng.randint(1, 7))
        hi = lo + F(rng.randint(1, 9), rng.randint(1, 4))
        controls = [[s(x0), s(y0), "0", "1"], [s(x1), s(y1), "0", "1"]]
        exact = [[s(x0 + dx), s(y0 + dy), "0", "1"],
                 [s(x1 + dx), s(y1 + dy), "0", "1"]]
        cases.append({
            "id": f"seeded-line-{i:02d}", "kind": "line", "degree": 1,
            "controls": controls, "domain": [s(lo), s(hi)], "offset": s(distance),
            "orientation": side, "exact": True, "exact_offset_controls": exact,
            "seed": SEED, "uniform_scale": s(scale), "translation": [s(x0), s(y0)]
        })
    base["cases"] = cases
    OUT.write_text(json.dumps(base, indent=2) + "\n")


if __name__ == "__main__":
    main()
