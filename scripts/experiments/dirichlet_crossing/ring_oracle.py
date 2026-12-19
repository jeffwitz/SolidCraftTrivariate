"""Lamé reference and one-sided errors. Run after the numerical solves."""

import json
from pathlib import Path
import numpy as np
from rings import Ring


def lame(h):
    # Unknown stress constants P,Q in sigma_rr=P-Q/r², sigma_tt=P+Q/r².
    def law(r, phase):
        gain = (1 + h.nu) / (h.E * h.ratio**phase)
        z = np.zeros((3, 4))
        z[:, 2 * phase : 2 * phase + 2] = [
            [gain * (1 - 2 * h.nu) * r, gain / r],
            [1, -1 / r**2],
            [1, 1 / r**2],
        ]
        return z

    C = law(h.c, 0) - law(h.c, 1)
    loads = np.array([h.travel if h.imposed else -1, 0.0, 0.0, 0.0])
    coef = np.linalg.solve(
        np.vstack([law(h.a, 0)[0 if h.imposed else 1], law(h.b, 1)[1], C[:2]]), loads
    )
    return lambda r: law(r, int(r >= h.c)) @ coef


def probe(h, d, r, t):
    v, w, *e = [mat @ d for mat in h.shape(r, t)]
    return np.array([v, w, *h.stresses(r, *e)])


def evaluate(h, d, raw):
    exact = lame(h)
    u, s, _ = exact(h.a)
    uc, sc, _ = exact(h.c)
    theta = (np.arange(17) + 0.5) * np.pi / 34
    radial = np.r_[
        h.a + (h.c - h.a) * (np.arange(40) + 0.5) / 40,
        h.c + (h.b - h.c) * (np.arange(40) + 0.5) / 40,
    ]
    r, t = np.meshgrid(radial, theta)
    v = probe(h, d, r.ravel(), t.ravel())[2:]
    truth = np.array([exact(x)[1:] for x in r.ravel()]).T
    err = np.sqrt(
        (np.sum((v[:2] - truth) ** 2) + 2 * np.sum(v[2] ** 2)) / np.sum(truth**2)
    )
    one, two = [
        probe(h, d, np.full_like(theta, np.nextafter(h.c, y)), theta)
        for y in (h.a, h.b)
    ]
    gap = np.max(np.linalg.norm((one - two)[:2], axis=0)) / abs(uc)
    jump = np.max(np.linalg.norm((one - two)[[2, 4]], axis=0)) / abs(sc)
    bore = probe(h, d, np.full_like(theta, h.a), theta)
    wall = np.max(abs(bore[0] / u - 1))
    reaction = abs(raw["pressure"] / (-s) - 1)
    energy = -np.pi * h.a * u * s / 4
    work = abs(raw["energy"] / energy - 1)
    return dict(
        **raw,
        exact_energy=energy,
        exact_u=u,
        exact_pressure=-s,
        profile_error=err,
        energy_error=work,
        bore_max_error=wall,
        pressure_error=reaction,
        gap=gap,
        jump=jump,
        passed=bool(
            raw["residual"] < 1e-8
            and max(err, reaction, jump) <= 0.05
            and max(wall, gap, work) <= 0.01
        ),
    )


def main():
    raw = json.loads(Path("raw.json").read_text())
    sol = np.load("rings.npz")
    out = {}
    for tag, d in sol.items():
        h = Ring(16.0, 5.0, True) if tag[0] == "H" else Ring(15.0, 10.0, tag[0] == "D")
        a = out[tag] = evaluate(h, d, raw[tag])
        print(
            tag,
            *(
                f"{100 * a[k]:.6g}"
                for k in [
                    "energy_error",
                    "bore_max_error",
                    "pressure_error",
                    "profile_error",
                    "gap",
                    "jump",
                ]
            ),
            a["passed"],
        )
    Path("cylinders.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
