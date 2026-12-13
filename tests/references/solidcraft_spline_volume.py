"""Check the actual STEP opening independently of the desktop mass estimator."""
from math import comb, isclose
from pathlib import Path
import re
import sys
import zipfile


def area(points):
    """Green's integral x dy, integrating Bernstein products analytically."""
    return sum(
        p[0] * 3 * (points[j + 1][1] - points[j][1])
        * comb(3, i) * comb(2, j) / (6 * comb(5, i + j))
        for i, p in enumerate(points) for j in range(3)
    )


def reference():
    """Integrate the periodic chord-length fit before and after the sketch grid."""
    import numpy as np
    from scipy.interpolate import CubicSpline

    points = np.array([[7, 8], [12, 13], [18, 5], [7, 8]])
    lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
    knots = np.r_[0, np.cumsum(lengths)]
    spline = CubicSpline(knots, points, bc_type="periodic")
    ideal = rounded = 0.0
    for i, length in enumerate(lengths):
        controls = np.array([
            points[i],
            points[i] + spline(knots[i], 1) * length / 3,
            points[i+1] - spline(knots[i+1], 1) * length / 3,
            points[i+1],
        ])
        ideal += area(controls)
        rounded += area(np.rint(controls * 1024) / 1024)
    assert isclose((468 - abs(ideal)) * 12, 4685.321115617777, rel_tol=1e-12)
    return (468 - abs(rounded)) * 12


def check(path):
    with zipfile.ZipFile(path) as archive:
        step, = [name for name in archive.namelist() if name.endswith(".step")]
        text = archive.read(step).decode()
    points = {
        index: tuple(map(float, coords.split(",")))
        for index, coords in re.findall(r"#(\d+) = CARTESIAN_POINT\('',\((.*?)\)\);", text)
    }
    rings = {0: [], 12: []}
    for line in text.splitlines():
        match = re.search(r" B_SPLINE_CURVE\(3,\((.*?)\)", line)
        if not match:
            continue
        weights = re.search(r"RATIONAL_B_SPLINE_CURVE\(\((.*?)\)\)", line)
        assert weights and set(map(float, weights[1].split(","))) == {1.0}
        segment = [points[index] for index in re.findall(r"#(\d+)", match[1])]
        assert len(segment) == 4
        z, = {p[2] for p in segment}
        rings[z].append(segment)

    for z, segments in rings.items():
        assert segments and sorted(s[0] for s in segments) == sorted(s[-1] for s in segments)
        volume = (26 * 18 - abs(sum(map(area, segments)))) * 12
        assert isclose(volume, reference(), rel_tol=1e-12), volume
        print(f"z={z} mm, volume={volume} mm³")


if __name__ == "__main__":
    check(Path(sys.argv[1]) / "extrude-rectangle-spline-opening.sc")
