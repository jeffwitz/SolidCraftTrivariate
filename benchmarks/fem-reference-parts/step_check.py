"""Verify the mapping from STEP entity names to Gmsh surfaces before meshing."""

import math
import subprocess
from collections import Counter

from ledger import sha


def signatures(g):
    return {
        t: [g.occ.getMass(2, t), *g.occ.getCenterOfMass(2, t)]
        for _, t in g.getEntities(2)
    }


def agrees(a, b, span):
    return (
        all(math.isfinite(x) for x in (*a, *b))
        and a[0] > 0
        and b[0] > 0
        and abs(a[0] / b[0] - 1) <= 1.0e-6
        and math.dist(a[1:], b[1:]) <= 1.0e-6 * span
    )


def assignment(transferred, observed, labels, span):
    # OCCT Entity->Shape is the identity oracle. No guessing a label or
    # permuting faces to repair a non-bijective STEP shell.
    if len(labels) != len(observed) or len(transferred) != len(observed):
        raise ValueError("STEP face inventory changed")
    owners = {}
    taken = set()
    for (tag, got), label in zip(observed.items(), labels, strict=True):
        indices = [
            i for i, (_, want) in enumerate(transferred) if agrees(want, got, span)
        ]
        if len(indices) != 1 or indices[0] in taken:
            raise ValueError(f"unverified Gmsh face {tag}, candidates {indices}")
        index = indices[0]
        if transferred[index][0] != label:
            raise ValueError(f"Gmsh face {tag}, order disagrees with STEP transfer")
        taken.add(index)
        owners[tag] = label
    return owners


def verify(tool, step, case, host_volume):
    import gmsh
    from code_aster_case import names

    source = subprocess.run(
        [tool, "--faces", step], check=True, capture_output=True, text=True, timeout=120
    )
    transferred = []
    for line in source.stdout.splitlines():
        *values, label = line.split("\t")
        if len(values) != 4:
            raise ValueError("invalid OCCT surface receipt")
        transferred.append((label, list(map(float, values))))
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        g = gmsh.model
        g.occ.importShapes(str(step))
        g.occ.synchronize()
        [(_, solid)] = g.getEntities(3)
        volume = g.occ.getMass(3, solid)
        box = g.getBoundingBox(3, solid)
        span = math.dist(box[:3], box[3:])
        if not (0 < volume and abs(volume / host_volume - 1) <= 1.0e-6):
            raise ValueError(f"STEP/host mismatch {volume} vs {host_volume}")
        sig = signatures(g)
        owners = assignment(transferred, sig, names(step), span)
        counts = Counter(owners.values())
        if set(case["sets"]) - counts.keys():
            raise ValueError("missing boundary group")
        return {
            "sha256": sha(step),
            "volume": volume,
            "span": span,
            "faces": [
                {"tag": t, "name": label, "signature": sig[t]}
                for t, label in owners.items()
            ],
            "area": {
                key: sum(sig[t][0] for t, label in owners.items() if label == key)
                for key in case["sets"]
            },
        }
    finally:
        gmsh.finalize()
