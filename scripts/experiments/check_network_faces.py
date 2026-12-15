"""One-sided incremental C0 and C1 checks on aligned rail chains."""

import argparse, json, sys
from itertools import product
from pathlib import Path
import numpy as np
from network_field import correction

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_analysis"))
from sample_nodal_fields import evaluate


def audit(body, solution, rows, exact=None):
    cells = solution["sampled_cells"]
    parents = {p["id"]: p for p in body["parents"]}
    selected = {tuple(p) for p in solution["c1_cell_pairs"]}
    jumps = []
    slopes = []
    for i, coeff in rows.items():
        c = cells[i]
        for (a, hi), (b, hb) in c["rails"]:
            axis = 3 - a - b
            for end in (0, 1):
                if any(r[0] == [axis, bool(end)] for r in c["rails"]):
                    continue

                def connections(j):
                    y = cells[j]
                    if any(c["domain"][d] != y["domain"][d] for d in (a, b)):
                        return False
                    x0, y0 = c["domain"][axis][end], y["domain"][axis][1 - end]
                    if c["native_parent_id"] == y["native_parent_id"]:
                        return x0 == y0
                    if x0 != end or y0 != 1 - end:
                        return False
                    # Tangents are aligned in this diagnostic. For partial
                    # joins compare the actual source domains below.
                    return False

                js = [j for j in rows if connections(j)]
                if not js:
                    for l in body["interfaces"]:
                        for f, g in [
                            (l["first"], l["second"]),
                            (l["second"], l["first"]),
                        ]:
                            if (
                                f["parent"] != c["native_parent_id"]
                                or f["axis"] != axis
                                or f["upper"] != end
                                or c["domain"][axis][end] != end
                            ):
                                continue
                            if (
                                any(l["orientation"].values())
                                or g["axis"] != axis
                                or g["upper"] == end
                            ):
                                raise ValueError("unsupported join")

                            def relative(cell, face):
                                domain = np.array(face["domain"], float)
                                lo, hi = (domain[:, :, 0] / domain[:, :, 1]).T
                                return (
                                    np.delete(cell["domain"], axis, 0) - lo[:, None]
                                ) / (hi - lo)[:, None]

                            src = relative(c, f)
                            if src.min() < -1e-12 or src.max() > 1 + 1e-12:
                                continue
                            for j in rows:
                                y = cells[j]
                                if (
                                    y["native_parent_id"] == g["parent"]
                                    and y["domain"][axis][1 - end] == 1 - end
                                    and np.allclose(
                                        src, relative(y, g), rtol=0, atol=1e-12
                                    )
                                ):
                                    js.append(j)
                if len(js) != 1:
                    raise ValueError((i, axis, end, js))
                j = js[0]
                if exact is not None:
                    left = exact[i, axis, end]
                    right = exact[j, axis, 1 - end]
                    if left[:2] != right[:2] or left[2] != 0 or right[2] != 0:
                        raise ValueError("incompatible lift traces")
                    if (i, axis, end, j, axis, 1 - end) in selected or (
                        j,
                        axis,
                        1 - end,
                        i,
                        axis,
                        end,
                    ) in selected:
                        if (
                            left[4] != 0
                            or right[4] != 0
                            or not any(left[5])
                            or not any(right[5])
                            or any(
                                left[3] * v != right[3] * u
                                for u, v in zip(left[5], right[5])
                            )
                        ):
                            raise ValueError("incompatible lift jets")
                if j < i:
                    continue

                def trace(k, side):
                    grid = [[0.07, 0.23, 0.47, 0.71, 0.93]] * 3
                    grid[axis] = [float(side)]
                    x = np.array(list(product(*grid)))
                    y = cells[k]
                    u, du = correction(y, rows[k], x)
                    pos, _, _, jac = evaluate(
                        parents[y["native_parent_id"]],
                        y,
                        x,
                        dict(young_mpa=1.0, poisson=0.3),
                        stresses=True,
                        trace=True,
                        point_cloud=True,
                        field_weights=y["probe_weights"],
                    )
                    return pos, u, du @ np.linalg.inv(jac)

                p, u, d = trace(i, end)
                q, v, e = trace(j, 1 - end)
                np.testing.assert_allclose(p, q, atol=1e-10, rtol=0)
                jumps.append(np.abs(u - v).max())
                if (i, axis, end, j, axis, 1 - end) in selected or (
                    j,
                    axis,
                    1 - end,
                    i,
                    axis,
                    end,
                ) in selected:
                    slopes.append(np.abs(d - e).max())
    return dict(
        pairs=len(jumps),
        jump=max(jumps),
        c1=len(slopes),
        gradient=max(slopes, default=0),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("feature", "result", "rows"):
        cli.add_argument(key, type=Path)
    a = cli.parse_args()
    rows = {
        int(i): list(map(float, data))
        for i, *data in (line.split() for line in a.rows.read_text().splitlines())
    }
    print(
        json.dumps(
            audit(
                json.loads(a.feature.read_text())["body"],
                json.loads(a.result.read_text()),
                rows,
            )
        )
    )
