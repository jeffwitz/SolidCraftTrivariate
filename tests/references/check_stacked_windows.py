"""Check exported three-window solids against independent OCCT Booleans."""

import sys
from pathlib import Path
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GeomAbs import GeomAbs_Circle
from OCP.gp import gp_Pnt, gp_Ax2, gp_Dir


def entities(shape, kind):
    e = TopExp_Explorer(shape, kind)
    while e.More():
        yield e.Current()
        e.Next()


def vol(s):
    p = GProp_GProps()
    BRepGProp.VolumeProperties_s(s, p, 1e-10)
    return p.Mass()


def cut(s, t):
    c = BRepAlgoAPI_Cut(s, t)
    assert c.IsDone()
    return c.Shape()


def box(a, b):
    return BRepPrimAPI_MakeBox(gp_Pnt(*a), gp_Pnt(*b)).Shape()


s = cut(
    box([1, -3, 0], [9, 5, 8]),
    BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(5, 1, 6), gp_Dir(0, 0, 1)), 1.0, 3.0
    ).Shape(),
)
f = BRepFilletAPI_MakeFillet(s)
for e in entities(s, TopAbs_EDGE):
    e = TopoDS.Edge(e)
    c = BRepAdaptor_Curve(e)
    if c.GetType() == GeomAbs_Circle and abs(c.Circle().Location().Z() - 8) < 1e-6:
        f.Add(1 / 16, e)
        break
base = f.Shape()
print("base", vol(base))
for i in range(4):
    r = STEPControl_Reader()
    path = Path(sys.argv[1]) / f"windows-{i}.step"

    r.ReadFile(str(path))
    r.TransferRoots()
    shape = r.OneShape()
    assert BRepCheck_Analyzer(shape).IsValid()
    assert len(list(entities(shape, TopAbs_SOLID))) == 1
    ref = base
    w = 0.6 if i % 2 == 0 else 0.5
    for lo, hi, d in [(5.75, 6.25, 3.75), (6.5, 6.75, 4), (7, 7.5, 4.25)]:
        corners = [
            ([5 - w, -4, lo], [5 + w, -3 + d, hi]),
            ([9 - d, 1 - w, lo], [10, 1 + w, hi]),
            ([5 - w, 5 - d, lo], [5 + w, 6, hi]),
            ([0, 1 - w, lo], [1 + d, 1 + w, hi]),
        ]
        ref = cut(ref, box(*corners[i]))
    extra, missing = vol(cut(shape, ref)), vol(cut(ref, shape))
    print(i, vol(shape), vol(ref), extra, missing)
    # Two sides, linear taper from 1 micron to zero over at most 4.25 mm.
    limit = 1e-7 if i % 2 == 0 else 0.001 * 4.25 * 1.25
    assert abs(vol(shape) - vol(ref)) <= limit
    assert abs(extra) + abs(missing) <= limit
