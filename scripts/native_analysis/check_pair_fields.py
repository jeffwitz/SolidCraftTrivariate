"""Independently integrate two patchwise rational Q2 displacement fields."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


def rel(actual, expected):
    a, b = np.asarray(actual), np.asarray(expected)
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def gauss_basis(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    t = (1 + nodes) / 2
    b = np.column_stack(((1 - t) ** 2, 2 * t * (1 - t), t**2))
    db = np.column_stack((-2 * (1 - t), 2 - 4 * t, 2 * t))

    def tensor(x, y, z):
        return np.einsum("pi,qj,rk->pqrijk", x, y, z).reshape(order**3, 27)

    return (
        tensor(b, b, b),
        np.stack([tensor(db, b, b), tensor(b, db, b), tensor(b, b, db)], axis=2),
        np.einsum("i,j,k->ijk", weights / 2, weights / 2, weights / 2).ravel(),
    )


def integrate(controls, coefficients, basis, material):
    b, db, quadrature = basis
    w = controls[:, 3]
    x = controls[:, :3] / w[:, None]
    W = b @ w
    r = b * w / W[:, None]
    dr = (
        db * w[None, :, None]
        - r[:, :, None] * np.einsum("qia,i->qa", db, w)[:, None, :]
    ) / W[:, None, None]
    jac = np.einsum("ia,qib->qab", x, dr)
    det = np.linalg.det(jac)
    if np.min(det) <= 0:
        raise ValueError("nonpositive sampled determinant")
    gradient = np.einsum("ia,qib->qab", coefficients, dr) @ np.linalg.inv(jac)
    strain = (gradient + gradient.transpose(0, 2, 1)) * 0.5
    e, nu = material["young_mpa"], material["poisson"]
    mu, lam = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
    sigma = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[
        :, None, None
    ] * np.eye(3)
    dv = quadrature * det
    return np.array(
        [
            sum(dv),
            sum(dv * np.sum((r @ coefficients) ** 2, axis=1)),
            sum(dv * np.sum(strain * sigma, axis=(1, 2))) / 2,
        ]
    )


def compare(rust, external, geometry, xml_path, fields):
    nodes = {int(g.attrib["id"]): g for g in ET.parse(xml_path).findall("Geometry")}
    ordinal = {p["native_parent_id"]: p["gismo_id"] for p in geometry["parents"]}
    if len(ordinal) != len(rust["analysis_blocks"]) or len(nodes) != len(ordinal):
        raise ValueError("inconsistent number of patches")
    basis = gauss_basis(rust["job"]["order"])
    sums = np.zeros((3, 3))
    u = np.array(rust["displacement_mm_xyz"]).reshape(-1, 3)
    geometry_discrepancy = 0.0
    gauge_discrepancy = 0.0
    for block in rust["analysis_blocks"]:
        p = ordinal[block["id"]]
        node = nodes[p]
        w = (
            np.fromstring(node.find(".//weights").text, sep=" ")
            .reshape(3, 3, 3)
            .transpose(2, 1, 0)
            .ravel()
        )
        pts = (
            np.fromstring(node.find("coefs").text, sep=" ")
            .reshape(3, 3, 3, 3)
            .transpose(2, 1, 0, 3)
            .reshape(27, 3)
        )
        h = np.array(block["controls"], dtype=float)
        geometry_discrepancy = max(
            geometry_discrepancy, rel(pts, h[:, :3] / h[:, 3, None])
        )
        gauge_discrepancy = max(
            gauge_discrepancy, rel(w / w.max(), h[:, 3] / h[:, 3].max())
        )
        local = u[block["dofs"]]
        other = np.array(external["patch_displacements_mm"][p])
        for i, v in enumerate((local, other, other - local)):
            sums[i] += integrate(h, v, basis, rust["job"]["material"])
    forces = np.array([external[k] for k in ("applied_force_n", "reaction_force_n")])
    files = [
        ET.parse(fields / (name + ".vtu")).findall(".//Piece")
        for name in ("rust", "external", "external-minus-rust")
    ]
    if any(len(pieces) != len(ordinal) for pieces in files):
        raise ValueError("VTU piece count")
    vtu_error = {"displacement_mm": 0.0, "stress_mpa": 0.0}

    def values(piece, name):
        return np.fromstring(piece.find(f".//DataArray[@Name='{name}']").text, sep=" ")

    for triplet in zip(*files):
        for name in ("connectivity", "position_mm", "uvw", "offsets", "types"):
            if not all(
                np.array_equal(values(triplet[0], name), values(piece, name))
                for piece in triplet[1:]
            ):
                raise ValueError(f"mismatched VTU sampling: {name}")
        for name in vtu_error:
            r, e, d = [values(piece, name) for piece in triplet]
            vtu_error[name] = max(vtu_error[name], float(np.max(abs(e - r - d))))
        for piece in triplet:
            stress = values(piece, "stress_mpa").reshape(-1, 3, 3)
            dev = (
                stress
                - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
            )
            if not np.allclose(
                values(piece, "von_mises_mpa"),
                np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2))),
                rtol=1e-10,
                atol=1e-13,
            ):
                raise ValueError(
                    "VTU equivalent stress is inconsistent with its tensor"
                )
    return dict(
        patches=len(nodes),
        scalar_dofs=rust["scalar_dofs"],
        free_dofs_rust=sum(len(lift["free_roots"]) for lift in rust["component_lifts"]),
        free_dofs_external=external["free_dofs"],
        relative_lattice_position_discrepancy=float(geometry_discrepancy),
        relative_lattice_weight_discrepancy=float(gauge_discrepancy),
        volume_mm3=sums[0, 0],
        integrated_rust_energy_n_mm=sums[0, 2],
        integrated_external_energy_n_mm=sums[1, 2],
        rust_energy_reintegration_relative=abs(
            sums[0, 2] / rust["strain_energy_n_mm"] - 1
        ),
        external_energy_reintegration_relative=abs(
            sums[1, 2] / external["strain_energy_n_mm"] - 1
        ),
        relative_energy_norm=(sums[2, 2] / sums[0, 2]) ** 0.5,
        relative_displacement_l2=(sums[2, 1] / sums[0, 1]) ** 0.5,
        external_force_balance=np.linalg.norm(sum(forces)) / np.linalg.norm(forces[0]),
        relative_total_energy=rel(
            external["strain_energy_n_mm"], rust["strain_energy_n_mm"]
        ),
        relative_compliance=rel(
            external["compliance_n_mm"], rust["external_work_n_mm"]
        ),
        relative_applied_force=rel(forces[0], rust["applied_resultant_n"]),
        relative_reaction=rel(forces[1], rust["support_reaction_n"]),
        relative_external_work_identity=rel(
            external["compliance_n_mm"], 2 * external["strain_energy_n_mm"]
        ),
        rust_force_balance=rust["relative_force_balance"],
        relative_residual_rust=rust["relative_residual"],
        relative_residual_external=external["relative_residual"],
        vtu_difference_identity_max_mm=vtu_error["displacement_mm"],
        vtu_difference_identity_max_mpa=vtu_error["stress_mpa"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("rust", "external", "geometry_map", "geometry_xml", "fields"):
        parser.add_argument(name, type=Path)
    a = parser.parse_args()
    result = compare(
        *(json.loads(p.read_bytes()) for p in (a.rust, a.external, a.geometry_map)),
        a.geometry_xml,
        a.fields,
    )
    print(json.dumps(result, indent=2))
    limits = {
        "relative_lattice_position_discrepancy": 1e-10,
        "relative_lattice_weight_discrepancy": 1e-10,
        "relative_energy_norm": 1e-5,
        "relative_displacement_l2": 1e-5,
        "relative_total_energy": 1e-6,
        "relative_compliance": 1e-6,
        "relative_residual_rust": 1e-8,
        "relative_residual_external": 1e-8,
        "relative_reaction": 1e-6,
        "relative_applied_force": 1e-6,
        "external_force_balance": 1e-6,
        "rust_force_balance": 1e-6,
    }
    failed = [name for name, limit in limits.items() if not result[name] <= limit]
    if result["free_dofs_rust"] != result["free_dofs_external"]:
        failed.append("free_dofs")
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))
