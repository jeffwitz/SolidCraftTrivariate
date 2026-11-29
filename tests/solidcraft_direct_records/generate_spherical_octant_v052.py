"""Generate a rational sphere octant closed by its three coordinate planes."""

import json
import math
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/os.environ.get("SCT_DIRECT_RECORDS_BUILD","build/solidcraft-direct-records-0.52.0")
OUT.mkdir(parents=True,exist_ok=True)
TOL=1e-8; R=5.0; W=2**-0.5
K2=[0,0,0,1,1,1]; K1=[0,0,1,1]


def arc(a,b):
    """Exact quarter-circle arc from orthogonal radius vectors a to b."""
    return {"kind":"rational_spline","knots":K2,
            "homogeneous":[[*a,1],[(a[0]+b[0])*W,(a[1]+b[1])*W,(a[2]+b[2])*W,W],[*b,1]]}


def arc2(a,b):
    return {"kind":"rational_spline","knots":K2,
            "homogeneous":[[*a,1],[(a[0]+b[0])*W,(a[1]+b[1])*W,W],[*b,1]]}


def line(a,b): return {"kind":"spline","knots":K1,"points":[a,b]}


def plane(origin,u,v,loop):
    return {"surface":{"kind":"plane","origin":origin,"u_axis":u,"v_axis":v},
            "domain":[[-R,R],[-R,R]],"loops":[{"kind":"edges","edges":loop}]}


def main():
    # Stereographic coordinates avoid the collapsed pole edge: the octant
    # trims the regular tensor surface to u>=0, v>=0, u^2+v^2<=1.
    net=[]
    for i in range(3):
        row=[]
        for j in range(3):
            denominator=1+(i==2)+(j==2)
            row.append([R*(0 if i==0 else 1 if i==1 else 2),
                        R*(0 if j==0 else 1 if j==1 else 2),
                        R*(1-(i==2)-(j==2)), denominator])
        net.append(row)
    sphere={"surface":{"kind":"rational_spline","u_knots":[0,0,0,1,1,1],
                        "v_knots":[0,0,0,1,1,1],"homogeneous":net},
            "domain":[[0,1],[0,1]],"loops":[{"kind":"edges","edges":[
                {"edge":0,"forward":False,"pcurve":line([1,0],[0,0])},
                {"edge":1,"forward":True,"pcurve":arc2([1,0],[0,1])},
                {"edge":2,"forward":True,"pcurve":line([0,1],[0,0])},
            ]}]}
    zface=plane([0,0,0],[1,0,0],[0,-1,0],[
        {"edge":3,"forward":True,"pcurve":line([0,0],[0,-R])},
        {"edge":1,"forward":False,"pcurve":arc2([R,0],[0,-R])},
        {"edge":4,"forward":False,"pcurve":line([0,0],[R,0])},
    ])
    yface=plane([0,0,0],[1,0,0],[0,0,1],[
        {"edge":4,"forward":True,"pcurve":line([0,0],[R,0])},
        {"edge":0,"forward":True,"pcurve":{"kind":"rational_spline","knots":K2,"homogeneous":[[2*R,0,2],[R,R,1],[0,R,1]]}},
        {"edge":5,"forward":False,"pcurve":line([0,0],[0,R])},
    ])
    xface=plane([0,0,0],[0,0,1],[0,1,0],[
        {"edge":5,"forward":True,"pcurve":line([0,0],[R,0])},
        {"edge":2,"forward":False,"pcurve":{"kind":"rational_spline","knots":K2,"homogeneous":[[0,2*R,2],[R,R,1],[R,0,1]]}},
        {"edge":3,"forward":False,"pcurve":line([0,0],[0,R])},
    ])
    faces=[sphere,zface,yface,xface]
    edges=[
        {"curve":{"kind":"rational_spline","knots":K2,"homogeneous":[[2*R,0,0,2],[R,0,R,1],[0,0,R,1]]},"interval":[0,1],"vertices":[0,1],"tolerance":TOL,"uses":[]},
        {"curve":arc([R,0,0],[0,R,0]),"interval":[0,1],"vertices":[0,2],"tolerance":TOL,"uses":[]},
        {"curve":{"kind":"rational_spline","knots":K2,"homogeneous":[[0,2*R,0,2],[0,R,R,1],[0,0,R,1]]},"interval":[0,1],"vertices":[2,1],"tolerance":TOL,"uses":[]},
        {"curve":{"kind":"line","start":[0,0,0],"end":[0,R,0]},"interval":[0,1],"vertices":[3,2],"tolerance":TOL,"uses":[]},
        {"curve":{"kind":"line","start":[0,0,0],"end":[R,0,0]},"interval":[0,1],"vertices":[3,0],"tolerance":TOL,"uses":[]},
        {"curve":{"kind":"line","start":[0,0,0],"end":[0,0,R]},"interval":[0,1],"vertices":[3,1],"tolerance":TOL,"uses":[]},
    ]
    # Canonical vertex order is first occurrence along the ordered edge table.
    vertex_points=[[R,0,0],[0,0,R],[0,R,0],[0,0,0]]
    verts=vertex_points
    for fi,f in enumerate(faces):
        for li,loop in enumerate(f["loops"]):
            for pos,co in enumerate(loop["edges"]):
                edges[co["edge"]]["uses"].append({"face":fi,"loop":li,"position":pos,"upper":not co["forward"]})
    brep={"version":4,"tolerance":TOL,"regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
          "shells":[{"kind":"faces","faces":[{"face":i,"forward":True} for i in range(4)],"wires":[]}],
          "faces":faces,"edges":edges,"vertices":[{"point":p,"tolerance":TOL} for p in verts]}
    records={"system":"SCT direct-record probe","bodies":[{"name":"SphericalOctant","brep":brep,"face_origin":[0,1,2,3]}]}
    feature={"type":"import","name":"R1.11 spherical-octant probe","file":"spherical-octant.json","step":"","id":1,"suppressed":False,"records":records,"body_names":["SphericalOctant"]}
    commands=[{"command":"timeline.add","params":{"feature":feature}},{"command":"model.faces","params":{"body":"SphericalOctant"}},{"command":"model.edges","params":{"body":"SphericalOctant"}},{"command":"timeline.compute_all","params":{}},{"command":"inspect.measure","params":{"bodies":["SphericalOctant"]}},{"command":"file.save_as","params":{"path":str(OUT/"R1.11-spherical-octant.sc"),"format":"container"}},{"command":"file.export","params":{"bodies":["SphericalOctant"],"path":str(OUT/"SphericalOctant.step"),"format":"step"}}]
    (OUT/"R1.11-spherical-octant.json").write_text(json.dumps({"commands":commands},indent=2)+"\n")
    selections=[]
    for kind,count in (("face",4),("edge",6)):
        for index in range(count):
            selections += [{"command":"select.set","params":{"items":[{"type":kind,"body":"SphericalOctant","index":index}]}},{"command":"selection.get","params":{}}]
    (OUT/"R1.11-spherical-octant-selections.json").write_text(json.dumps({"commands":selections},indent=2)+"\n")
    reopen=[{"command":"model.faces","params":{"body":"SphericalOctant"}},{"command":"model.edges","params":{"body":"SphericalOctant"}},{"command":"inspect.measure","params":{"bodies":["SphericalOctant"]}}]
    (OUT/"R1.11-spherical-octant-reopen.json").write_text(json.dumps({"commands":reopen},indent=2)+"\n")


if __name__=="__main__": main()
