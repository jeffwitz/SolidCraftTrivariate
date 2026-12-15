"""Apply the frozen gates to both sequences. Keep the raster diagnostic separate."""

import json
from pathlib import Path
import numpy as np
from profiles import A, Y, OFFSETS
from curvature import extrema


def peak(values, points):
    idx = values.argmax()
    return dict(mpa=values[idx], xyz=points[idx].tolist())


def relative(v, w):
    return float(np.linalg.norm(v - w) / np.linalg.norm(v))


def change(new, old):
    return dict(
        peak=abs(new["mpa"] - old["mpa"]) / new["mpa"],
        movement_mm=np.linalg.norm(np.subtract(new["xyz"], old["xyz"])),
    )


def level(name, p, previous):
    data = json.loads(Path(name + ".json").read_text())
    with np.load(name + "-volume.npz") as v:
        assert len(v["vm"]) == 4 * data["tets"]
        data["raw"] = peak(v["vm"], v["xyz"])
        near = np.abs(v["xyz"][:, 1] - 15) < 0.25
        data["floor_band"] = peak(v["vm"][near], v["xyz"][near])
    data["name"] = name
    data["traces"] = []
    vm = np.load(name + "-probes.npy")
    if previous:
        old = np.load(previous["name"] + "-probes.npy")
        data["energy_change"] = abs(1 - previous["energy"] / data["energy"])
        data["raw_change"] = change(data["raw"], previous["raw"])
    for j, y in enumerate(Y):
        for i, d in enumerate(OFFSETS):
            x = p["xyz"][j, i]
            v, q = vm[j, i], p["iga"][j, i]
            r = dict(
                y=y,
                offset=d,
                fem=peak(v, x),
                iga=peak(q, x),
                l2_iga=relative(v, q),
                foot_fem=p["xz"][v.argmax()].tolist(),
                foot_iga=p["xz"][q.argmax()].tolist(),
                fem_at_iga=v[q.argmax()],
                iga_at_fem=q[v.argmax()],
                peak_distance_mm=np.linalg.norm(x[q.argmax()] - x[v.argmax()]),
            )
            r["half_peaks_mpa"] = [
                float(v[mask].max())
                for mask in (p["xz"][:, 0] < 10, p["xz"][:, 0] >= 10)
            ]
            if previous:
                prev = previous["traces"][len(data["traces"])]
                r["change"] = dict(
                    l2=relative(v, old[j, i]), **change(r["fem"], prev["fem"])
                )
            data["traces"].append(r)
    return data


def series(names, p):
    rows = []
    for name in names:
        rows.append(level(name, p, rows[-1] if rows else None))
    last = rows[-2:]

    def check(items):
        criteria = {"peak": 0.05, "movement_mm": 0.75, "l2": 0.03}
        return {
            key: bool(max(row[key] for row in items) < criteria[key])
            for key in items[0]
        }

    gates = dict(
        energy=max(row["energy_change"] for row in last) < 0.005,
        raw=check([row["raw_change"] for row in last]),
        traces=[check([row["traces"][k]["change"] for row in last]) for k in range(4)],
    )
    return dict(rows=rows, gates=gates)


def sections(name):
    rows = []
    for j, y in enumerate(Y):
        with np.load(f"{name}-cut{j}.npz") as pic:
            x, z = np.meshgrid(pic["x"], pic["z"])
            q, f = pic["q"], pic["f"]
            assert np.array_equal(np.isnan(f), np.isnan(q))

            def pair(v):
                k = np.nanargmax(v)
                return dict(xz=[x.flat[k], z.flat[k]], iga=q.flat[k], fem=f.flat[k])

            a, b = pair(q), pair(f)
            rows.append(
                dict(
                    y=y,
                    fem_location=b,
                    iga_location=a,
                    distance_mm=np.linalg.norm(np.subtract(a["xz"], b["xz"])),
                )
            )
    return rows


if __name__ == "__main__":
    p = np.load("probes.npz")
    model = json.loads((A / "grid21q12.json").read_text())
    iga = {
        k: model[k]
        for k in [
            "strain_energy_n_mm",
            "free_dofs",
            "relative_residual",
            "frame",
            "order",
            "load_order",
        ]
    }
    out = dict(
        iga=iga,
        curvature_x_z_inverse_mm=extrema(),
        stations=len(p["s"]),
        step_mm=np.diff(p["s"])[0],
        max_join_gap_mm=float(p["join_gap"]),
        max_join_angle_deg=np.degrees(2 * np.arcsin(p["turn"] / 2)),
        wall_iga=[
            dict(y=y, mpa=v.max(), xz=p["xz"][v.argmax()].tolist())
            for y, v in zip(Y, p["surface"])
        ],
        sampled_curvature_max=p["k"].max(),
        quadratic=series([f"L{i}" for i in range(1, 7)], p),
        enriched=series(["P3", "P4", "P5"], p),
        sections={n: sections(n) for n in ("L6", "P3", "P4", "P5")},
    )
    Path("comparison.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    for key in ["quadratic", "enriched"]:
        print(key, out[key]["gates"])
