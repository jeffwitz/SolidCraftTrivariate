"""One-sided stress traces on conforming native polynomial cells."""

from collections import defaultdict
from itertools import product

import numpy as np
from .sample_nodal_fields import evaluate


def face_pairs(body, cells):
    # Cancel internal faces by their exact shared serialized span bounds.
    pending = {}
    for i, cell in enumerate(cells):
        bounds = tuple(map(tuple, cell["domain"]))
        for axis, side in product(range(3), range(2)):
            rect = bounds[:axis] + bounds[axis + 1 :]
            key = cell["native_parent_id"], axis, bounds[axis][side], rect
            face = (i, axis, side)
            if key in pending:
                other = pending.pop(key)
                if other[2] == side:
                    raise ValueError("Duplicate internal face")
                yield other, face, {}, False
            else:
                pending[key] = face
    outer = defaultdict(list)
    for (name, axis, _, rect), face in pending.items():
        outer[name, axis, bool(face[2])].append((np.array(rect), face))

    def region(spec):
        group = outer[spec["parent"], spec["axis"], spec["upper"]]
        domain = np.array([[a / b for a, b in interval] for interval in spec["domain"]])
        low, high = domain.T
        selected = []
        for rect, face in group:
            mid = rect.mean(axis=1)
            if np.all((low <= mid) & (mid < high)):
                selected.append(((rect - low[:, None]) / (high - low)[:, None], face))
        return selected

    used = set()
    for link in body["interfaces"]:
        o = link["orientation"]
        flip = np.array([o["flip_first"], o["flip_second"]])
        left = region(link["first"])
        right = region(link["second"])
        if not left or len(left) != len(right):
            raise ValueError("Nonconforming interface subdivision")
        for rect, a in left:
            target = np.where(flip[:, None], 1 - rect[:, ::-1], rect)
            if o["swap"]:
                target = target[::-1]
            # Both rectangles belong to the same declared native interface.
            matches = [
                b
                for box, b in right
                if np.allclose(target, box, rtol=0, atol=128 * np.finfo(float).eps)
            ]
            if len(matches) != 1 or a in used or matches[0] in used:
                raise ValueError("Unmatched or ambiguous interface trace")
            used.update([a, matches[0]])
            yield a, matches[0], o, True
    for boundary in body["boundary_regions"]:
        for _, face in region(boundary["region"]):
            if face in used:
                raise ValueError("Duplicate face coverage")
            used.add(face)
    if used != set(pending.values()):
        raise ValueError("Incomplete face coverage")


def measure(body, result, material, order=4, *, evaluator=evaluate):
    if (result.get("face_extensions") or result.get("field_basis") == "experimental_affine_rational") and evaluator is evaluate:
        raise ValueError("use the extended field evaluator for this trial")
    cells = result["sampled_cells"]
    parents = {p["id"]: p for p in body["parents"]}
    x, w = np.polynomial.legendre.leggauss(order)
    uv = np.array(list(product((x + 1) / 2, repeat=2)))
    weights = np.outer(w, w).ravel() / 4

    def trace(face, points):
        i, k, t = face
        c = cells[i]
        p = parents[c["native_parent_id"]]
        xyz, u, s, j = evaluator(
            p,
            c,
            np.insert(points, k, t, axis=1),
            material,
            stresses=True,
            point_cloud=True,
            trace=True,
        )
        a = np.cross(j[:, :, (k + 1) % 3], j[:, :, (k + 2) % 3]) * (2 * t - 1)
        return xyz, u, s, a

    def mises(stress):
        dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        return np.sqrt(1.5 * (dev**2).sum(axis=(1, 2)))

    records = []
    for a, b, o, inter in face_pairs(body, cells):
        q = uv.copy()
        for k, key in enumerate(["flip_first", "flip_second"]):
            if o.get(key):
                q[:, k] = 1 - q[:, k]
        x1, u1, s1, n1 = trace(a, uv)
        x2, u2, s2, n2 = trace(b, q[:, ::-1] if o.get("swap") else q)
        scale = max(np.abs(x1).max(), np.ptp(x1, axis=0).max())
        if not np.allclose(x1, x2, atol=512 * np.finfo(float).eps * scale, rtol=0):
            raise ValueError("Interface sample mismatch")
        ds = np.linalg.norm(n1, axis=1)
        if (
            not np.isfinite(ds).all()
            or np.any(ds <= 0)
            or np.any((n1 * n2).sum(axis=1) >= 0)
        ):
            raise ValueError("Invalid opposing normals")
        jump = np.einsum("ijk,ik->ij", s1 - s2, n1 / ds[:, None])
        sq = weights @ (ds * (jump**2).sum(axis=1))
        area = weights @ ds
        records.append(
            dict(
                first=a,
                second=b,
                between_parents=inter,
                area_mm2=float(area),
                vm_jump_mpa=float(np.abs(mises(s1) - mises(s2)).max()),
                rms_mpa=float(np.sqrt(sq / area)),
                max_u_jump_mm=float(np.linalg.norm(u1 - u2, axis=1).max()),
            )
        )
        if evaluator is not evaluate:
            records[-1]["tensor_jump_mpa"] = float(
                np.linalg.norm(s1 - s2, axis=(1, 2)).max()
            )

    def rms(rows):
        if not rows:
            return None
        return float(
            np.sqrt(
                np.average(
                    [r["rms_mpa"] ** 2 for r in rows],
                    weights=[r["area_mm2"] for r in rows],
                )
            )
        )

    return dict(
        order=order,
        all_mpa=rms(records),
        parent_mpa=rms([r for r in records if r["between_parents"]]),
        max_u_jump_mm=max((r["max_u_jump_mm"] for r in records), default=None),
        faces=records,
    )
