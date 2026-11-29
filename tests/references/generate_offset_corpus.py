#!/usr/bin/env python3
"""Regenerate the seeded planar offset corpus (no production imports)."""
import json
import hashlib
import random
import sys
from fractions import Fraction as F
from pathlib import Path


OUT = Path(__file__).with_name("offset_corpus.json")
SEED = 271828
sys.path.insert(0, str(Path(__file__).parent))
import edge_offset_oracle as oracle  # independent exact predicate only


def s(q):
    q = F(q)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def vec_round(rows, t):
    rows = [[F(v) for v in row] for row in rows]
    while len(rows) > 1:
        rows = [[(1 - t) * a + t * b for a, b in zip(rows[i], rows[i + 1])]
                for i in range(len(rows) - 1)]
    return rows[0]


def split(rows, t):
    levels = [[F(v) for v in row] for row in rows]
    left, right = [levels[0]], [levels[-1]]
    while len(levels) > 1:
        levels = [[(1 - t) * a + t * b for a, b in zip(levels[i], levels[i + 1])]
                  for i in range(len(levels) - 1)]
        left.append(levels[0])
        right.append(levels[-1])
    return left, list(reversed(right))


def elevate(rows):
    old = [[F(v) for v in row] for row in rows]
    n = len(old) - 1
    out = [old[0]]
    for i in range(1, n + 1):
        out.append([F(i, n + 1) * old[i - 1][k] +
                    F(n + 1 - i, n + 1) * old[i][k] for k in range(4)])
    out.append(old[-1])
    return out


def circle_controls(cx, cy, radius, half_cos, half_sin, start_cos, start_sin):
    u = (start_cos, start_sin)
    m = (half_cos * u[0] - half_sin * u[1], half_sin * u[0] + half_cos * u[1])
    end_cos = half_cos * half_cos - half_sin * half_sin
    end_sin = 2 * half_cos * half_sin
    e = (end_cos * u[0] - end_sin * u[1], end_sin * u[0] + end_cos * u[1])
    return [[cx + radius * u[0], cy + radius * u[1], F(0), F(1)],
            [half_cos * cx + radius * m[0], half_cos * cy + radius * m[1], F(0), half_cos],
            [cx + radius * e[0], cy + radius * e[1], F(0), F(1)]]


def reparam_mobius(rows, alpha):
    n = len(rows) - 1
    return [[alpha ** i * F(v) for v in row] for i, row in enumerate(rows)]


def transform(rows, *, scale=F(1), rotate=False, dx=F(0), dy=F(0)):
    out = []
    for x, y, z, w in rows:
        x, y, z, w = map(F, (x, y, z, w))
        if rotate:
            x, y = -y, x
        out.append([scale * x + dx * w, scale * y + dy * w, scale * z, w])
    return out


def add_curve(cases, *, ident, controls, target, distance, orientation="left",
              kind="generated", domain=(F(0), F(1)), metadata=None):
    item = {"id": ident, "kind": kind, "degree": len(controls) - 1,
            "controls": [[s(x) for x in row] for row in controls],
            "domain": [s(v) for v in domain], "offset": s(distance),
            "orientation": orientation,
            "exact": True, "exact_offset_controls": [[s(x) for x in row] for row in target]}
    if metadata:
        item.update(metadata)
    cases.append(item)
    return item


def main():
    rng = random.Random(SEED)
    base = json.loads(OUT.read_text())
    cases = [c for c in base["cases"] if not c["id"].startswith(("seeded-line-", "phase12-"))]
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
    # Several rational circle arcs with distinct rational half-angle weights,
    # centers, radii, and start orientations. The start rotation also avoids
    # making every corpus arc axis-aligned.
    circles = []
    for i, (c, ss, ac, ass, cx, cy, radius, distance) in enumerate([
        (F(3, 5), F(4, 5), F(5, 13), F(12, 13), F(2, 7), F(-3, 8), F(7, 3), F(1, 5)),
        (F(5, 13), F(12, 13), F(8, 17), F(15, 17), F(-4, 9), F(5, 11), F(11, 4), F(1, 7)),
        (F(8, 17), F(15, 17), F(3, 5), F(4, 5), F(13, 6), F(2, 5), F(5, 2), F(1, 9)),
        (F(12, 13), F(5, 13), F(5, 13), F(12, 13), F(-2, 3), F(-1, 4), F(13, 5), F(1, 8)),
    ]):
        source = circle_controls(cx, cy, radius, c, ss, ac, ass)
        target_radius = radius - distance
        target = circle_controls(cx, cy, target_radius, c, ss, ac, ass)
        circles.append((source, target, distance, c))
        add_curve(cases, ident=f"phase12-circle-{i}", controls=source, target=target,
                  distance=distance, kind="rational_circle_asymmetric_weight",
                  metadata={"circle_weight": s(c), "center": [s(cx), s(cy)], "radius": s(radius)})

    # Algebraically exact representation changes of the first circular case.
    source, target, distance, _ = circles[0]
    alpha = F(3, 2)
    add_curve(cases, ident="phase12-mobius-reparameterized", controls=reparam_mobius(source, alpha),
              target=reparam_mobius(target, alpha), distance=distance,
              kind="exact_mobius_parameter_change", metadata={"mobius_alpha": s(alpha)})
    split_t = F(2, 5)
    source_l, source_r = split(source, split_t)
    target_l, target_r = split(target, split_t)
    add_curve(cases, ident="phase12-subdivision-left", controls=source_l, target=target_l,
              distance=distance, kind="exact_subdivision", domain=(F(0), split_t))
    add_curve(cases, ident="phase12-subdivision-right", controls=source_r, target=target_r,
              distance=distance, kind="exact_subdivision", domain=(split_t, F(1)))
    add_curve(cases, ident="phase12-knot-insertion-left", controls=source_l, target=target_l,
              distance=distance, kind="exact_knot_insertion", domain=(F(0), split_t))
    add_curve(cases, ident="phase12-knot-insertion-right", controls=source_r, target=target_r,
              distance=distance, kind="exact_knot_insertion", domain=(split_t, F(1)))
    add_curve(cases, ident="phase12-degree-elevation", controls=elevate(source), target=elevate(target),
              distance=distance, kind="exact_degree_elevation")
    # Reversing parameter direction swaps left/right and reverses the same locus.
    add_curve(cases, ident="phase12-reversed-right", controls=list(reversed(source)),
              target=list(reversed(target)), distance=distance, orientation="right",
              kind="exact_orientation_reversal")
    # Rigid and power-of-two scale copies of the same rational arc.
    add_curve(cases, ident="phase12-rigid-transformed", controls=transform(source, rotate=True, dx=F(9, 7), dy=F(-5, 6)),
              target=transform(target, rotate=True, dx=F(9, 7), dy=F(-5, 6)), distance=distance,
              kind="exact_rigid_motion")
    scale = F(2)
    add_curve(cases, ident="phase12-scaled-copy", controls=transform(source, scale=scale),
              target=transform(target, scale=scale), distance=scale * distance,
              kind="exact_uniform_scale")

    # Generic seeded rational cubic and quintic spans selected by exact
    # non-square hodograph identities, not by observed output of the operator.
    for degree, requested in ((3, 8), (5, 8)):
        emitted = 0
        attempts = 0
        while emitted < requested and attempts < 1000:
            attempts += 1
            controls = []
            x, y = F(0), F(0)
            for j in range(degree + 1):
                # Strictly increasing x controls plus positive weights make
                # the rational Bezier x-coordinate monotone on [0,1], giving
                # a simple regularity guarantee independent of the offset code.
                x += F(rng.randint(1, 9), 7)
                y += F(rng.randint(-6, 8), 9)
                w = F(rng.randint(3, 12), rng.randint(2, 9))
                controls.append([x * w, y * w, F(0), w])
            case_check = {"controls": [[s(v) for v in row] for row in controls]}
            if oracle.has_rational_normal(case_check):
                continue
            distance = F(rng.randint(1, 4), rng.randint(7, 20))
            ident = f"phase12-generic-{degree}-{emitted:02d}"
            cases.append({"id": ident, "kind": "generic_rational", "degree": degree,
                          "controls": [[s(v) for v in row] for row in controls],
                          "domain": ["0", "1"], "offset": s(distance),
                          "orientation": "left", "exact": False,
                          "approximation_budget_mm": "1/1000", "max_subdivision_depth": 12,
                          "seed": SEED})
            emitted += 1
        if emitted != requested:
            raise RuntimeError(f"could only generate {emitted}/{requested} generic degree-{degree} spans")

    # The inherited elbow span is copied from the independent serialized
    # control-net inventory, not reconstructed from treatment code. These are
    # the three planar controls at indices 0,2,4 of the recorded 2x1x1 patch.
    bracket_arc = [[F(0), F(0), F(0), F(4503599627370496)],
                   [F(43943239765609632), F(43943239765609632), F(0), F(4503599627370496)],
                   [F(31525197391593472), F(0), F(0), F(4503599627370496)]]
    if oracle.has_rational_normal({"controls": [[s(v) for v in row] for row in bracket_arc]}):
        raise RuntimeError("inherited bracket span no longer matches its generic rational class")
    cases.append({"id": "phase12-inherited-bracket-elbow-span", "kind": "legacy_bracket_arc",
                  "degree": 2, "controls": [[s(v) for v in row] for row in bracket_arc],
                  "domain": ["0", "1"], "offset": "1/10", "orientation": "left",
                  "exact": False, "approximation_budget_mm": "1/1000", "max_subdivision_depth": 12,
                  "provenance": {"file": "tests/references/bracket_controls.txt",
                                 "patch": "elbow_east_z0_10", "control_indices": [0, 2, 4],
                                 "sha256": hashlib.sha256((Path(__file__).parents[2] /
                                                           "tests/references/bracket_controls.txt").read_bytes()).hexdigest()}})

    # Closed-span degeneracies and malformed weights exercise typed refusal
    # paths separately from the admitted seeded corpus.
    refusals = [
        {"id": "phase12-endpoint-zero-hodograph", "degree": 2,
         "controls": [["0", "0", "0", "1"], ["0", "0", "0", "1"], ["1", "0", "0", "1"]],
         "expected_refusal": "DegenerateHodograph"},
        {"id": "phase12-interior-sign-changing-normal", "degree": 2,
         "controls": [["1", "0", "0", "1"], ["0", "0", "0", "1"], ["1", "0", "0", "1"]],
         "expected_refusal": "NormalNotPositiveOnClosedSpan"},
        {"id": "phase12-nonpositive-weight", "degree": 2,
         "controls": [["0", "0", "0", "1"], ["1", "0", "0", "-1"], ["2", "0", "0", "1"]],
         "expected_refusal": "NonPositiveWeight"},
    ]
    for item in refusals:
        item.update({"kind": "invalid_near_miss", "domain": ["0", "1"], "offset": "1/10",
                     "orientation": "left", "exact": False})
    for item in cases:
        if not item.get("exact") and not item.get("expected_refusal"):
            item.setdefault("approximation_budget_mm", "1/1000")
            item.setdefault("max_subdivision_depth", 12)
    base["cases"] = cases
    base["refusal_cases"] = refusals
    OUT.write_text(json.dumps(base, indent=2) + "\n")


if __name__ == "__main__":
    main()
