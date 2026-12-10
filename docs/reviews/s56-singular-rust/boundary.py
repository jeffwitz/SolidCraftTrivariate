"""Audit support and loaded trace measures independently of stiffness quadrature."""

import argparse
import json
from pathlib import Path
import numpy as np
from oracle import FEATURES, JOB, solve_fillet
from topology import topology


def surface_weights(case, order):
    body = json.loads(FEATURES[case].read_bytes())["body"]
    cells = solve_fillet.make_cells(body)
    ownership, _ = topology(body, cells)
    n = 1 + max(int(m.max()) for m in ownership.values())
    xy, w = solve_fillet.grid(order, 2)
    result = {}
    job = json.loads(JOB.read_bytes())
    for name, selection in [
        ("support", job["supports"][0]["select"]),
        ("load", job["loads"][0]["select"]),
    ]:
        basis_area = np.zeros(n)
        moment = np.zeros(3)
        seen = set()
        for rec in body["boundary_regions"]:
            if rec["feature"] != selection["feature"]:
                continue
            reg = rec["region"]
            for cell in solve_fillet.side_cells(cells, reg).values():
                ax = reg["axis"]
                end = int(reg["upper"])
                tangents = [i for i in range(3) if i != ax]
                face = np.take(cell.h, -1 if end else 0, axis=ax)
                normal = selection["plane"]["axis"]
                if not np.all(
                    face[..., normal]
                    == selection["plane"]["coordinate_mm"] * face[..., 3]
                ):
                    continue
                side = cell.id, ax, end
                if side in seen:
                    raise ValueError("duplicate boundary face")
                seen.add(side)
                coords = np.empty((len(w), 3))
                coords[:, ax] = end
                coords[:, tangents] = xy
                xyz, J = solve_fillet.maps(cell, coords)
                measure = w * np.linalg.norm(
                    np.cross(J[:, :, tangents[0]], J[:, :, tangents[1]]), axis=1
                )
                N, _ = solve_fillet.tensor([2] * 3, coords)
                np.add.at(basis_area, ownership[cell.id].ravel(), N.T @ measure)
                moment += measure @ xyz
        expected = (
            100.0
            if name == "support"
            else 100.0 - np.pi * (2.125 if case == "fillet" else 2.0) ** 2
        )
        centroid = np.array([5.0, 5.0, selection["plane"]["coordinate_mm"]])
        result[name] = dict(
            side_count=len(seen),
            area_mm2=float(basis_area.sum()),
            area_analytical_mm2=expected,
            relative_area_error=abs(basis_area.sum() / expected - 1),
            centroid_error_mm=float(
                np.linalg.norm(moment / basis_area.sum() - centroid)
            ),
            basis_area=basis_area,
        )
    return result


def audit(case):
    reference = surface_weights(case, 24)
    rows = {}
    for q in (8, 12, 16, 24):
        row = surface_weights(case, q)
        for tag, item in row.items():
            weights = item.pop("basis_area")
            ref = reference[tag]["basis_area"]
            item["relative_vector_of_basis_areas_vs_q24"] = np.linalg.norm(
                weights - ref
            ) / np.linalg.norm(ref)
            if (
                q >= 12
                and max(
                    item["relative_area_error"],
                    item["relative_vector_of_basis_areas_vs_q24"],
                )
                > 1e-7
            ):
                raise ValueError(f"boundary measure {case}:{tag} q{q}")
            if item["centroid_error_mm"] > 1e-9:
                raise ValueError("boundary centroid")
        rows[q] = row
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps({c: audit(c) for c in FEATURES}, indent=2) + "\n")
