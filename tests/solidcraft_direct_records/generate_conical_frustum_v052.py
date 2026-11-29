"""Generate a rational ruled conical frustum direct-record probe."""

import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
OUT.mkdir(parents=True, exist_ok=True)
TOL = 1e-8
R0, R1, HEIGHT = 5.0, 2.0, 4.0
TAU = 2 * math.pi
W = 2**-0.5
CIRCLE = [(1,0,1),(1,1,W),(0,1,1),(-1,1,W),(-1,0,1),(-1,-1,W),(0,-1,1),(1,-1,W),(1,0,1)]
KNOTS = [0,0,0]
for j in range(1,4): KNOTS += [j*math.pi/2,j*math.pi/2]
KNOTS += [TAU]*3


def circle(radius, z):
    return {"kind":"rational_spline", "knots":KNOTS,
            "homogeneous":[[radius*x*w,radius*y*w,z*w,w] for x,y,w in CIRCLE]}


def pcurve_line(a, b, end=1.0):
    return {"kind":"spline", "knots":[0,0,end,end], "points":[a,b]}


def main():
    bottom = circle(R0, 0)
    top = circle(R1, HEIGHT)
    rows = []
    for x,y,w in CIRCLE:
        rows.append([[R0*x*w,R0*y*w,0,w],[R1*x*w,R1*y*w,HEIGHT*w,w]])
    side = {"surface":{"kind":"rational_spline","u_knots":KNOTS,
                       "v_knots":[0,0,1,1],"homogeneous":rows},
            "domain":[[0,TAU],[0,1]],
            "loops":[{"kind":"edges","edges":[
                {"edge":0,"forward":True,"pcurve":pcurve_line([0,0],[TAU,0],TAU)},
                {"edge":1,"forward":True,"pcurve":pcurve_line([TAU,0],[TAU,1])},
                {"edge":2,"forward":False,"pcurve":pcurve_line([0,1],[TAU,1],TAU)},
                {"edge":1,"forward":False,"pcurve":pcurve_line([0,0],[0,1])},
            ]}]}
    bottom_face = {"surface":{"kind":"plane","origin":[0,0,0],"u_axis":[1,0,0],"v_axis":[0,-1,0]},
                   "domain":[[-R0,R0],[-R0,R0]],"loops":[{"kind":"edges","edges":[
                       {"edge":0,"forward":False,"pcurve":{"kind":"rational_spline","knots":KNOTS,
                         "homogeneous":[[R0*x*w,-R0*y*w,w] for x,y,w in CIRCLE]}}]}]}
    top_face = {"surface":{"kind":"plane","origin":[0,0,HEIGHT],"u_axis":[1,0,0],"v_axis":[0,1,0]},
                "domain":[[-R1,R1],[-R1,R1]],"loops":[{"kind":"edges","edges":[
                    {"edge":2,"forward":True,"pcurve":{"kind":"rational_spline","knots":KNOTS,
                      "homogeneous":[[R1*x*w,R1*y*w,w] for x,y,w in CIRCLE]}}]}]}
    faces=[side,bottom_face,top_face]
    edges=[
        {"curve":{"kind":"circle","frame":{"origin":[0,0,0],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":R0},"nurbs":bottom,"interval":[0,TAU],"vertices":[0,0],"tolerance":TOL,"uses":[{"face":0,"loop":0,"position":0,"upper":False},{"face":1,"loop":0,"position":0,"upper":True}]},
        {"curve":{"kind":"line","start":[R0,0,0],"end":[R1,0,HEIGHT]},"interval":[0,1],"vertices":[0,1],"tolerance":TOL,"uses":[{"face":0,"loop":0,"position":1,"upper":False},{"face":0,"loop":0,"position":3,"upper":True}]},
        {"curve":{"kind":"circle","frame":{"origin":[0,0,HEIGHT],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":R1},"nurbs":top,"interval":[0,TAU],"vertices":[1,1],"tolerance":TOL,"uses":[{"face":0,"loop":0,"position":2,"upper":True},{"face":2,"loop":0,"position":0,"upper":False}]},
    ]
    brep={"version":4,"tolerance":TOL,"regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
          "shells":[{"kind":"faces","faces":[{"face":0,"forward":True},{"face":1,"forward":True},{"face":2,"forward":True}],"wires":[]}],
          "faces":faces,"edges":edges,"vertices":[{"point":[R0,0,0],"tolerance":TOL},{"point":[R1,0,HEIGHT],"tolerance":TOL}]}
    records={"system":"SCT direct-record probe","bodies":[{"name":"ConicalFrustum","brep":brep,"face_origin":[0,1,2]}]}
    feature={"type":"import","name":"R1.10 conical-frustum probe","file":"conical-frustum.json","step":"","id":1,"suppressed":False,"records":records,"body_names":["ConicalFrustum"]}
    commands=[{"command":"timeline.add","params":{"feature":feature}},
              {"command":"model.faces","params":{"body":"ConicalFrustum"}},
              {"command":"model.edges","params":{"body":"ConicalFrustum"}},
              {"command":"timeline.compute_all","params":{}},
              {"command":"inspect.measure","params":{"bodies":["ConicalFrustum"]}},
              {"command":"file.save_as","params":{"path":str(OUT/"R1.10-conical-frustum.sc"),"format":"container"}},
              {"command":"file.export","params":{"bodies":["ConicalFrustum"],"path":str(OUT/"ConicalFrustum.step"),"format":"step"}}]
    (OUT/"R1.10-conical-frustum.json").write_text(json.dumps({"commands":commands},indent=2)+"\n")
    selections=[]
    for kind,count in (("face",3),("edge",3)):
        for index in range(count):
            selections += [{"command":"select.set","params":{"items":[{"type":kind,"body":"ConicalFrustum","index":index}]}},{"command":"selection.get","params":{}}]
    (OUT/"R1.10-conical-frustum-selections.json").write_text(json.dumps({"commands":selections},indent=2)+"\n")
    (OUT/"R1.10-conical-frustum-reopen.json").write_text(json.dumps({"commands":[{"command":"model.faces","params":{"body":"ConicalFrustum"}},{"command":"model.edges","params":{"body":"ConicalFrustum"}},{"command":"inspect.measure","params":{"bodies":["ConicalFrustum"]}}]},indent=2)+"\n")


if __name__ == "__main__": main()
