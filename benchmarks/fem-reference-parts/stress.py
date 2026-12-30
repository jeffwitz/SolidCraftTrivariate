"""Stress, displacement and free/internal traction. No nodal averaging of IGA stress."""

import math
from pathlib import Path
import interior
import numpy as np
from ledger import read
from finish_spans import check_direct_knots
from meridian import STATION, angles
from shoulder import AZIMUTHS, position, REACH
from summarise import write_csv


def tensor(stresses):
    # Both raw solvers use xx,yy,zz,xy,xz,yz, physical shear stress.
    t = np.asarray(stresses, dtype=float)
    if t.ndim != 2 or t.shape[1] != 6 or not np.isfinite(t).all():
        raise ValueError("invalid stress components")
    return t[:, [0, 3, 4, 3, 1, 5, 4, 5, 2]].reshape(-1, 3, 3)


def principal(s):
    return np.linalg.eigvalsh(s)[:, -1]


def vm(s):
    dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2)))


def rotate(raw, azimuth):
    a = math.radians(azimuth)
    c, s = math.cos(a), math.sin(a)
    basis = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    return basis.T @ raw @ basis


def traction(s, theta):
    # Unit normal from the fillet into air.
    a = np.deg2rad(theta)
    n = np.stack((np.cos(a), np.zeros_like(a), np.sin(a)), axis=1)
    return np.linalg.norm(np.einsum("ijk,ik->ij", s, n), axis=1)


def axis_reference(directory, output):
    last = {}
    table = []
    ref = {}
    files = sorted(
        directory.glob("axis-*-q6.json"), key=lambda x: int(x.stem.split("-")[1])
    )
    for file in files:
        result = read(file)
        if sorted(r["support"] for r in result) != ["axial", "clamp"]:
            raise ValueError("both meridian support definitions required")
        for r in result:
            key = r["support"]
            if r["angles"] != angles() or r["order"] != 6:
                raise ValueError("inconsistent angular grid")
            t = tensor(r["stress"])
            p = principal(t)
            old = last.get(key)
            du = dp = None
            if old:
                if r["grid"] != old[0] * 2:
                    raise ValueError("meridian grid did not double")
                du = 100 * abs(old[1] / r["energy"] - 1)
                dp = 100 * np.abs(p - old[2]).max() / p.max()
            table.append(
                dict(
                    support=key,
                    grid=r["grid"],
                    unknowns=r["free"],
                    energy=r["energy"],
                    peak=p.max(),
                    peak_angle=r["angles"][p.argmax()],
                    residual=r["residual"],
                    energy_change_pct=du,
                    profile_change_pct=dp,
                    free_traction_max=traction(t, r["angles"]).max(),
                )
            )
            last[key] = (r["grid"], r["energy"], p)
            if (
                len(table) >= 5
                and dp is not None
                and dp < 0.5
                and du < 0.1
                and key not in ref
            ):
                ref[key] = r
    write_csv(output / "reference.csv", table)
    if len(ref) != 2 or ref["clamp"]["grid"] != ref["axial"]["grid"]:
        raise ValueError("indeterminate meridian reference")
    return ref["clamp"]


def gap_metrics(values, stations, angle):
    v = np.array(values)

    def match(a):
        return next(i for i, t in enumerate(stations) if abs(t - a) < 1.0e-9)

    return [v[match(angle + h)] - v[match(angle - h)] for h in (0.1, 0.01, 0.001)]


def arc_metrics(label, row, ref, azimuth, points):
    a = row["angles"]
    if len(set(a)) != len(a) or not set(ref["angles"]) <= set(a):
        raise ValueError("different field probe plan")
    for point, theta in zip(points, a, strict=True):
        if math.dist(point["at"], position(theta, azimuth)) > REACH:
            raise ValueError("inverse map mismatch")
    raw = rotate(tensor([r["stress"] for r in points]), azimuth)
    full = principal(raw)
    target = ref["angles"]
    idx = [a.index(t) for t in target]
    t = raw[idx]
    exact = tensor(ref["stress"])
    reference = principal(exact)
    scale = reference.max()
    vm_diff = abs(vm(t) - vm(exact))
    component_diff = abs(t - exact).max(axis=(1, 2))
    traction_mag = traction(t, target)
    p = full[idx]
    peak_error = 100 * (p.max() / scale - 1)
    gap, medium, fine = gap_metrics(full, a, STATION)
    stable = abs(medium - fine) <= 0.005 * scale
    desc = dict(
        run=label,
        azimuth=azimuth,
        unknowns=row["free"],
        spans=row["spans"],
        energy=row["energy"],
        energy_error_pct=100 * (row["energy"] / ref["energy"] - 1),
        peak=p.max(),
        peak_angle=target[p.argmax()],
        peak_error_pct=peak_error,
        p35=p[target.index(35)],
        p40=p[target.index(40)],
        principal_error_pct=100 * abs(p - reference).max() / scale,
        component_pct=100 * component_diff.max() / scale,
        component_at=target[component_diff.argmax()],
        vm_pct=100 * vm_diff.max() / scale,
        vm_at=target[vm_diff.argmax()],
        free_traction_MPa=traction_mag.max(),
        free_traction_pct=100 * traction_mag.max() / scale,
        gap_0p1_MPa=gap,
        gap_0p01_MPa=medium,
        gap_0p001_MPa=fine,
        stable=stable,
        local_jump=stable and abs(fine) > 0.02 * scale,
        moved_gap_MPa=None,
        contact_0_MPa=None,
        contact_90_MPa=None,
        peak_ok=abs(peak_error) <= 2,
        local_ok=max(vm_diff.max(), component_diff.max()) <= 0.05 * scale,
    )
    if label.startswith("ring-"):
        desc["moved_gap_MPa"] = gap_metrics(full, a, math.degrees(2 * math.atan(0.5)))[
            -1
        ]
    if min(a) < 0 and max(a) > 90:
        for x in (0, 90):
            desc[f"contact_{x}_MPa"] = gap_metrics(full, a, x)[-1]
    return desc


def derivatives(parent, bits):
    c = np.array(parent["controls"], dtype=float).reshape(*parent["shape"], 4)
    xyz = c[..., :3] / c[..., 3, None]
    idx = tuple(-b for b in bits)
    cols = []
    for i, b in enumerate(bits):
        pos = list(idx)
        pos[i] = -2 if b else 1
        cols.append((1 - 2 * b) * (xyz[tuple(pos)] - xyz[idx]))
    return np.array(cols)


def junction(label, body, field, peak):
    """Traction jump with one common normal, from actual adjoining parents."""
    local = {}
    for address, sample in zip(field["addresses"], field["direct"], strict=True):
        i, *bits = address
        p = body["parents"][i]
        if (
            sample["parent"] != i
            or sample["uvw"] != bits
            or math.dist(sample["at"], position(STATION, 0)) > REACH
        ):
            raise ValueError("different material point in a direct query")
        local[p["id"]] = i, bits, sample, derivatives(p, bits)
    if len(local) != 6:
        raise ValueError("unexpected incidence at the witness")
    for interface in body["interfaces"]:
        sides = [interface[k] for k in ("first", "second")]
        if not all(s["parent"] in local for s in sides):
            continue
        normals = []
        pts = []
        for side in sides:
            i, bits, v, columns = local[side["parent"]]
            a = side["axis"]
            uv = [bits[j] for j in range(3) if j != a]
            if bits[a] != int(side["upper"]) or not all(
                lo[0] / lo[1] <= x <= hi[0] / hi[1]
                for x, (lo, hi) in zip(uv, side["domain"], strict=True)
            ):
                break
            normal = np.cross(columns[(a + 1) % 3], columns[(a + 2) % 3])
            normals.append(normal / np.linalg.norm(normal))
            pts.append(v)
        if len(pts) != 2:
            continue
        if abs(abs(normals[0] @ normals[1]) - 1) > 1.0e-10:
            raise ValueError("interfaces have different tangent planes")
        ta, tb = tensor([p["stress"] for p in pts])
        jump = np.linalg.norm((ta - tb) @ normals[0])
        yield dict(
            run=label,
            a=pts[0]["parent"],
            b=pts[1]["parent"],
            principal_a=principal(ta[None])[0],
            principal_b=principal(tb[None])[0],
            displacement_gap_mm=math.dist(*(p["displacement"] for p in pts)),
            traction_MPa=jump,
            traction_pct_peak=100 * jump / peak,
            traction_pct_nominal=100 * jump / 100.0,
        )


def gather(folder):
    for p in sorted(folder.glob("*.json")):
        if (
            not p.name.endswith((".body.json", ".diff.json"))
            and p.name != "corner.json"
        ):
            yield p


def require_coverage(raw):
    native = {f"original-{i}" for i in range(9)} | {"original-1-q6", "original-1-q12"}
    rings = {
        f"{name}-{h}"
        for name in ("contact", "original_station", "moved")
        for h in (40.8248, 13.6083, 8.0)
    }
    knots = {
        "original-5-" + name
        for name in (
            "interior-2",
            "tangent-2",
            "both-2",
            "interior-2-endpoints",
            "interior-3-endpoints",
            "boundary-3-endpoints",
        )
    }
    for folder, expected in (
        ("native-diagnostic", native),
        ("ring", rings),
        ("knots", knots),
    ):
        actual = {p.stem for p in gather(raw / folder)}
        if actual != expected:
            raise ValueError(f"{folder} coverage mismatch {sorted(expected ^ actual)}")
    if {p.name for p in (raw / "knots").glob("*.diff.json")} != {
        n + ".diff.json" for n in knots
    }:
        raise ValueError("missing or unexpected knot receipt")


def check_transfer(raw, geom, base):
    for path in (raw / "knots").glob("*.diff.json"):
        diff = read(path)
        if any(c["removed"] for c in diff["changes"]):
            raise ValueError(f"{path}: lost earlier knot")
        if "-interior-" in path.name:
            depth = int(path.name.split("-interior-")[1][0])
            check_direct_knots(geom, base, diff, depth, "endpoints" in path.name)
    boundary = raw / "knots/original-5-boundary-3-endpoints.json"
    a = read(boundary)
    b = read(raw / "knots/original-5-interior-3-endpoints.json")
    for key in ["knots", "degrees", "free", "spans", "angles"]:
        if a[key] != b[key]:
            raise ValueError("the boundary rule changes the final field space")
    for k in ("stress", "displacement"):
        x, y = [
            np.array([p[k] for p in r["points"] + r["inside"] + r["direct"]])
            for r in (a, b)
        ]
        if not np.allclose(x, y, rtol=1.0e-7, atol=1.0e-8):
            raise ValueError("different field under the boundary rule")


def analyse(raw, body, output):
    require_coverage(raw)
    output.mkdir(exist_ok=False, parents=True)
    ref = axis_reference(raw / "axis", output)
    peak = principal(tensor(ref["stress"])).max()
    geom = read(body)
    base = read(raw / "native-diagnostic/original-5.json")
    check_transfer(raw, geom, base)
    check = [v for v in read(raw / "axis/axis-128-q6.json") if v["support"] == "clamp"][
        0
    ]
    stats, pairs, extra, sensitivity = [], [], [], []
    for folder in ("native-diagnostic", "ring", "knots"):
        for path in gather(raw / folder):
            label = (
                path.stem if folder == "native-diagnostic" else folder + "-" + path.stem
            )
            r = read(path)
            if (
                r["azimuths"] != list(AZIMUTHS)
                or r["missing"]
                or len(r["points"]) != len(AZIMUTHS) * len(r["angles"])
            ):
                raise ValueError(f"{label}: missing probes")
            if abs(r["volume"] / ref["volume"] - 1) > 1.0e-6:
                raise ValueError(f"{label}: different volume")
            for i, angle in enumerate(AZIMUTHS):
                n = len(r["angles"])
                stats.append(
                    arc_metrics(label, r, ref, angle, r["points"][i * n : (i + 1) * n])
                )
            extra.extend(interior.compare(label, r, ref, peak, REACH))
            sensitivity.extend(interior.compare(label, r, check, peak, REACH))
            if r["direct"]:
                pairs.extend(junction(label, geom, r, peak))
    write_csv(output / "interior.csv", extra)
    write_csv(output / "interior-sensitivity.csv", sensitivity)
    write_csv(output / "profiles.csv", stats)
    write_csv(output / "interfaces.csv", pairs)
    print("profiles", len(stats), "interfaces", len(pairs))
    return stats


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("body", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    analyse(args.raw, args.body, args.out)
