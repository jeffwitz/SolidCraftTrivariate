"""Verify the mapping from STEP entity names to Gmsh surfaces before meshing."""

import math
import re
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


def surface_groups(case, labels):
    """Resolve short solver group names to persistent STEP face identities."""
    raw = case["sets"]
    if not isinstance(raw, dict) or not raw:
        raise ValueError("sets must map solver groups to STEP face identities")
    if len(set(labels)) != len(labels):
        raise ValueError("duplicate persistent STEP face names")
    available = set(labels)
    owners = {}
    groups = {}
    for group, values in raw.items():
        if not isinstance(group, str) or not re.fullmatch(
            r"[A-Z][A-Z0-9_]{0,7}", group
        ):
            raise ValueError(f"invalid Code_Aster group name {group!r}")
        faces = [values] if isinstance(values, str) else values
        if not isinstance(faces, list) or not faces or not all(
            isinstance(face, str) and face for face in faces
        ):
            raise ValueError(
                f"{group}: expected one or more persistent STEP face names"
            )
        if len(set(faces)) != len(faces):
            raise ValueError(f"{group}: duplicate face identity")
        missing = set(faces) - available
        if missing:
            raise ValueError(f"{group}: STEP faces not found: {sorted(missing)}")
        overlap = set(faces) & owners.keys()
        if overlap:
            raise ValueError(f"STEP faces assigned to multiple groups: {sorted(overlap)}")
        groups[group] = faces
        owners.update({face: group for face in faces})
    return groups, owners


def parse_aster_version(report):
    versions = re.findall(r"\bcode_aster\s+(\d+\.\d+\.\d+)\b", report)
    if not versions:
        raise ValueError(f"Code_Aster version not found in runner output: {report!r}")
    return versions[-1]


def verify_probes(g, case, groups, owners, span):
    """Prove each frozen probe lies on a face in its declared solver group."""
    points = case.get("points", [])
    if not points:
        return []
    group = case.get("probe_set")
    if group not in groups:
        raise ValueError("a case with probes must name an existing probe_set")
    faces = groups[group]
    tags = [tag for tag, name in owners.items() if name in faces]
    if not tags:
        raise ValueError(f"probe group {group} has no transferred faces")
    tolerance = 1.0e-6 * span
    result = []
    for index, point in enumerate(points):
        if (
            not isinstance(point, list)
            or len(point) != 3
            or not all(math.isfinite(value) for value in point)
        ):
            raise ValueError(f"probe {index} must be a finite 3D point")
        candidates = []
        for tag in tags:
            closest, parameter = g.getClosestPoint(2, tag, point)
            if g.isInside(2, tag, parameter, True):
                candidates.append((math.dist(point, closest), owners[tag]))
        if not candidates:
            raise ValueError(f"probe {index} projects outside faces in {group}")
        distance, face = min(candidates)
        if distance > tolerance:
            raise ValueError(
                f"probe {index} is {distance:.9g} mm from {group} faces "
                f"(limit {tolerance:.9g} mm)"
            )
        result.append(
            {"index": index, "group": group, "face": face, "distance_mm": distance}
        )
    return result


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
        groups, face_owner = surface_groups(case, names(step))
        grouped = {tag: face_owner.get(label) for tag, label in owners.items()}
        group_counts = Counter(group for group in grouped.values() if group is not None)
        if set(groups) - group_counts.keys():
            raise ValueError("missing boundary group")
        probes = verify_probes(g, case, groups, owners, span)
        return {
            "sha256": sha(step),
            "volume": volume,
            "span": span,
            "faces": [
                {
                    "tag": t,
                    "name": label,
                    "group": grouped[t],
                    "signature": sig[t],
                }
                for t, label in owners.items()
            ],
            "area": {
                key: sum(sig[t][0] for t, group in grouped.items() if group == key)
                for key in groups
            },
            "probes": probes,
        }
    finally:
        gmsh.finalize()
