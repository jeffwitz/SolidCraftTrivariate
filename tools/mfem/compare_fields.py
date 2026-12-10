"""Compare a common rational-Q2 MFEM result with Rust's actual analysis coefficients."""

import argparse
import json
from pathlib import Path
import numpy as np
from qualification import map_errors


def compare(mfem, rust, manifest):
    lookup = {b["id"]: b for b in rust["analysis_blocks"]}
    if len(lookup) != len(manifest["cells"]):
        raise ValueError("unmatched Rust and MFEM analysis cells")
    coefficient = np.array(rust["displacement_mm_xyz"]).reshape(-1, 3)
    expected = []
    for c in manifest["cells"]:
        b = lookup[c["id"]]
        a = np.array(c["controls_homogeneous"], dtype=object)
        h = np.array(b["controls"], dtype=object)
        if b["degrees"] != [2] * 3 or a.shape != (27, 4) or h.shape != a.shape:
            raise ValueError("different field or geometry degree")
        if np.any(a * h[0, 3] != h * a[0, 3]):
            raise ValueError("different rational patches")
        expected.append(coefficient[b["dofs"]])
    expected = np.array(expected)

    def relative(actual, reference):
        n = np.linalg.norm(reference)
        return (
            float(np.linalg.norm(np.array(actual) - reference) / n)
            if n
            else float(np.linalg.norm(actual))
        )

    position, derivative = map_errors(mfem, manifest["cells"])
    force = np.array(mfem["applied_force_n"])
    errors = {
        "position": position,
        "derivative": derivative,
        "displacement_coefficients": relative(mfem["patch_displacements_mm"], expected),
        "energy": relative(mfem["strain_energy_n_mm"], rust["strain_energy_n_mm"]),
        "volume": relative(mfem["volume_mm3"], rust["volume_mm3"]),
        "compliance": relative(mfem["compliance_n_mm"], rust["external_work_n_mm"]),
        "force": relative(force, rust["applied_resultant_n"]),
        "force_balance": relative(mfem["reaction_force_n"], -force),
        "residual": mfem["relative_residual"],
    }
    limits = {
        "position": 1e-10,
        "derivative": 1e-10,
        "displacement_coefficients": 1e-5,
        "energy": 1e-6,
        "volume": 1e-7,
        "compliance": 1e-6,
        "force": 1e-6,
        "force_balance": 1e-6,
        "residual": 1e-8,
    }
    counts = {
        "scalar_dofs": mfem["scalar_dofs"] == rust["scalar_dofs"],
        "vector_dofs": mfem["vector_dofs"] == 3 * rust["scalar_dofs"],
        "free_dofs": mfem["free_dofs"]
        == sum(len(v["free_roots"]) for v in rust["component_lifts"]),
    }
    return {
        "passed": all(counts.values())
        and all(errors[k] <= v for k, v in limits.items()),
        "counts": counts,
        "relative_errors": errors,
        "limits": limits,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("mfem", "rust", "manifest"):
        p.add_argument(n, type=Path)
    a = p.parse_args()
    result = compare(
        *(json.loads(path.read_text()) for path in (a.mfem, a.rust, a.manifest))
    )
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["passed"] else 1)
