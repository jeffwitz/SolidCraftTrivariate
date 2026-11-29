"""Generate a quarter-bend tube with an exact rational toroidal patch."""

import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
OUT.mkdir(parents=True, exist_ok=True)
R, r, TOL = 10.0, 2.0, 1e-8
W = math.sqrt(0.5)
MAJOR_KNOTS = [0, 0, 0, 1, 1, 1]
MINOR_KNOTS = [0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1]
MAJOR = [(R, 0, 1), (R, R, W), (0, R, 1)]
MINOR = [(1,0,1),(1,1,W),(0,1,1),(-1,1,W),(-1,0,1),(-1,-1,W),(0,-1,1),(1,-1,W),(1,0,1)]


def rational_circle3(center_x, center_y, axis="z"):
    controls = []
    for x, y, weight in MINOR:
        if axis == "z":
            controls.append([center_x*weight + r*x*weight, center_y*weight, r*y*weight, weight])
        else:
            controls.append([center_x*weight, center_y*weight + r*x*weight, r*y*weight, weight])
    return {"kind":"rational_spline","knots":MINOR_KNOTS,"homogeneous":controls}


def circle2d(reflect_u=False):
    sign = -1 if reflect_u else 1
    return {"kind":"rational_spline","knots":MINOR_KNOTS,
            "homogeneous":[[sign*r*x*w,r*y*w,w] for x,y,w in MINOR]}


def line_uv(a,b):
    return {"kind":"spline","knots":[0,0,1,1],"points":[a,b]}


def edge(curve, vertices, uses):
    return {"curve":curve,"nurbs":None,"interval":[0,1],"vertices":vertices,"tolerance":TOL,"uses":uses}


def main():
    vertices=[{"point":[R+r,0,0],"tolerance":TOL},{"point":[0,R+r,0],"tolerance":TOL}]
    seam_controls=[]
    for x,y,w in MAJOR:
        seam_controls.append([(R+r)*x/R*w,(R+r)*y/R*w,0,w])
    seam_curve={"kind":"rational_spline","knots":MAJOR_KNOTS,"homogeneous":seam_controls}
    start_circle=rational_circle3(R,0,"z")
    end_circle=rational_circle3(0,R,"y")
    edges=[
        edge(seam_curve,[0,1],[]),
        edge(end_circle,[1,1],[]),
        edge(start_circle,[0,0],[]),
    ]
    surface_controls=[]
    for ax,ay,aw in MAJOR:
        row=[]
        for cx,cy,cw in MINOR:
            row.append([(R*cw+r*cx*cw)*ax/R*aw,(R*cw+r*cx*cw)*ay/R*aw,r*cy*aw*cw,aw*cw])
        surface_controls.append(row)
    torus={"surface":{"kind":"rational_spline","u_knots":MAJOR_KNOTS,"v_knots":MINOR_KNOTS,"homogeneous":surface_controls},
           "domain":[[0,1],[0,1]],"loops":[{"kind":"edges","edges":[
               {"edge":0,"forward":True,"pcurve":line_uv([0,0],[1,0])},
               {"edge":1,"forward":True,"pcurve":line_uv([1,0],[1,1])},
               {"edge":0,"forward":False,"pcurve":line_uv([0,1],[1,1])},
               {"edge":2,"forward":False,"pcurve":line_uv([0,0],[0,1])},
           ]}]}
    start_cap={"surface":{"kind":"plane","origin":[R,0,0],"u_axis":[1,0,0],"v_axis":[0,0,1]},
               "domain":[[-r,r],[-r,r]],"loops":[{"kind":"edges","edges":[{"edge":2,"forward":True,"pcurve":circle2d()}]}]}
    end_cap={"surface":{"kind":"plane","origin":[0,R,0],"u_axis":[0,-1,0],"v_axis":[0,0,1]},
             "domain":[[-r,r],[-r,r]],"loops":[{"kind":"edges","edges":[{"edge":1,"forward":False,"pcurve":circle2d(True)}]}]}
    faces=[torus,start_cap,end_cap]
    for fi,face in enumerate(faces):
        for li,loop in enumerate(face["loops"]):
            for pos,co in enumerate(loop["edges"]):
                edges[co["edge"]]["uses"].append({"face":fi,"loop":li,"position":pos,"upper":not co["forward"]})
    brep={"version":4,"tolerance":TOL,"regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
          "shells":[{"kind":"faces","faces":[{"face":0,"forward":True},{"face":1,"forward":True},{"face":2,"forward":False}],"wires":[]}],
          "faces":faces,"edges":edges,"vertices":vertices}
    records={"system":"SCT direct-record probe","bodies":[{"name":"ToroidalSector","brep":brep,"face_origin":[0,1,2]}]}
    feature={"type":"import","name":"R1.9 toroidal-sector probe","file":"toroidal-sector.json","step":"","id":1,"suppressed":False,"records":records,"body_names":["ToroidalSector"]}
    commands=[{"command":"timeline.add","params":{"feature":feature}},
              {"command":"model.faces","params":{"body":"ToroidalSector"}},
              {"command":"model.edges","params":{"body":"ToroidalSector"}},
              {"command":"timeline.compute_all","params":{}},
              {"command":"inspect.measure","params":{"bodies":["ToroidalSector"]}},
              {"command":"file.save_as","params":{"path":str(OUT/"R1.9-toroidal-sector.sc"),"format":"container"}},
              {"command":"file.export","params":{"bodies":["ToroidalSector"],"path":str(OUT/"ToroidalSector.step"),"format":"step"}}]
    (OUT/"R1.9-toroidal-sector.json").write_text(json.dumps({"commands":commands},indent=2)+"\n")
    selection=[]
    for kind,count in (("face",3),("edge",3)):
        for index in range(count):
            selection.extend([{"command":"select.set","params":{"items":[{"type":kind,"body":"ToroidalSector","index":index}]}},{"command":"selection.get","params":{}}])
    (OUT/"R1.9-toroidal-sector-selections.json").write_text(json.dumps({"commands":selection},indent=2)+"\n")
    reopen=[{"command":"model.faces","params":{"body":"ToroidalSector"}},{"command":"model.edges","params":{"body":"ToroidalSector"}},
            {"command":"timeline.inspect","params":{"feature":1}},{"command":"inspect.measure","params":{"bodies":["ToroidalSector"]}}]
    (OUT/"R1.9-toroidal-sector-reopen.json").write_text(json.dumps({"commands":reopen},indent=2)+"\n")

if __name__=="__main__": main()
