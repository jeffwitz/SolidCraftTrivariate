"""Affine patch, manufactured traction mismatch and refusal checks."""

from itertools import product, permutations
from random import Random
import numpy as np
from native_analysis.traction_jump import measure
from fieldcraft_study import execute

MAT = dict(young_mpa=1200.0, poisson=0.25)


def make_case(i, scale, shift):
    swap, fu, fv = list(product([False, True], repeat=3))[i % 8]
    sides = []
    parents = []
    cells = []
    boundaries = []
    rot = np.eye(3)[list(list(permutations(range(3)))[i % 6])]
    rot[0] *= np.linalg.det(rot)
    for side in range(2):

        def physical(q):
            x, u, v = q
            if side:
                if swap:
                    u, v = v, u
                if fu:
                    u = 1 - u
                if fv:
                    v = 1 - v
                x = 1 + (1 - x if swap ^ fu ^ fv else x)
            return (np.array([x, u, v]) @ rot) * scale + shift

        name = str(side)
        parents.append(
            dict(
                id=name,
                shape=[2] * 3,
                degrees=[1] * 3,
                knots=[[[0, 1]] * 2 + [[1, 1]] * 2] * 3,
                controls=[[*physical(q), 1] for q in product([0.0, 1.0], repeat=3)],
            )
        )
        cells.append(
            dict(
                native_parent_id=name,
                domain=[[0.0, 1.0]] * 3,
                u_mm=[physical(q) * 0.001 for q in product([0.0, 0.5, 1.0], repeat=3)],
            )
        )
        for axis, upper in product(range(3), range(2)):
            face = dict(
                parent=name, axis=axis, upper=bool(upper), domain=[[[0, 1], [1, 1]]] * 2
            )
            if axis == 0 and upper == (swap ^ fu ^ fv if side else 1):
                sides.append(face)
            else:
                boundaries.append(dict(region=face))
    link = dict(
        first=sides[0],
        second=sides[1],
        orientation=dict(swap=swap, flip_first=fu, flip_second=fv),
    )
    return (
        dict(parents=parents, interfaces=[link], boundary_regions=boundaries),
        dict(sampled_cells=cells),
        rot[0],
    )


def check():
    rng = Random(625)
    for i in range(50):
        scale = rng.uniform(0.25, 8)
        shift = np.array([rng.uniform(-5, 5) for _ in range(3)])
        body, result, n = make_case(i, scale, shift)
        report = measure(body, result, MAT)
        assert report["parent_mpa"] < 1e-10
        assert np.isclose(report["faces"][0]["area_mm2"], scale**2)
        for u in result["sampled_cells"][1]["u_mm"]:
            u += n * ((u - shift * 0.001) @ n - scale * 0.001)
        report = measure(body, result, MAT)
        assert report["max_u_jump_mm"] < 1e-12
        assert abs(report["parent_mpa"] - 1.44) < 1e-10
    for level in [-1, 3, True, 1.5]:
        try:
            execute(None, dict(analysis_h_level=level), "solve")
        except ValueError:
            pass
        else:
            raise AssertionError(level)
    for links in [[], body["interfaces"] * 2]:
        try:
            measure(dict(body, interfaces=links), result, MAT)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid topology")
    print("50 affine and manufactured traction pairs, six refusals passed")


if __name__ == "__main__":
    check()
