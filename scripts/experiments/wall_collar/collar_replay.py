"""Read the two original sketch loops from the tracked integration fixture."""

from fractions import Fraction as F
import json
from pathlib import Path
from zipfile import ZipFile
from bands import bands


def fixture():
    path = (
        Path(__file__).resolve().parents[3]
        / "docs/results/crossed-localization/inputs.zip"
    )
    with ZipFile(path) as archive:
        feature = json.loads(archive.read("feature.json"))
    base = feature["section"]["base"]
    (hole,) = base["operations"]
    edit, rounding = feature["edits"]
    req = edit["request"]
    assert hole["operation"] == "remove" and hole["z_interval_mm"] == [
        0,
        base["height_mm"],
    ]
    assert (
        edit["kind"] == "transverse_profile_cut" and req["direction"] == "into_material"
    )
    assert rounding["cap"] == "end" and rounding["operation"]["kind"] == "fillet"
    assert rounding["wall_feature"] == "outer/" + base["outer"]["id"]
    vertices = []
    for e in base["outer"]["nurbs_entities"]:
        assert e["degree"] == 1
        x, y, w = e["controls"][0]
        vertices.append((F(x, w), F(y, w)))
    x, y = [tuple(sorted(set(t))) for t in zip(*vertices)]
    assert vertices == [(x[0], y[0]), (x[1], y[0]), (x[1], y[1]), (x[0], y[1])]

    def scalar(t):
        return F(int(t["numerator"]), int(t["denominator"]))

    assert {k: list(map(scalar, v)) for k, v in req["frame"].items()} == dict(
        origin=[0, y[0], 0], x_axis=[1, 0, 0], y_axis=[0, 0, 1], normal=[0, -1, 0]
    )
    return (
        (x, y, (0, F(base["height_mm"]))),
        F(*rounding["operation"]["radius_mm"]),
        hole["nurbs_entities"],
        req["profile"]["nurbs_entities"],
        scalar(req["depth"]),
    )


if __name__ == "__main__":
    from collar_basis import extraction, smooth

    for band in bands(*fixture()):
        section = band.section
        nodes, parts = extraction(section, band.depth)
        print(
            band.owner,
            band.axes,
            band.depth,
            section.box,
            len(parts),
            "regular cells",
            len(nodes),
            "scalar functions",
        )
        print(
            "independent angular derivatives at:",
            [s.source for i, s in enumerate(section.spans) if not smooth(section, i)],
        )
