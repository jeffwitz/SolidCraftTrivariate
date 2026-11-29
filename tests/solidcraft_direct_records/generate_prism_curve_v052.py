"""Generate the R1.7 rational quadratic prism probe."""

import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records-0.52.0")
OUT.mkdir(parents=True, exist_ok=True)
R, H, TOL = 5.0, 12.0, 1e-8
SQRT_HALF = math.sqrt(0.5)


def qcurve(kind):
    if kind == "rational_quadratic":
        knots = [0, 0, 0, 1, 1, 1]
        controls = [[R, 0, 1], [R, R, SQRT_HALF], [0, R, 1]]
        degree = 2
    else:
        knots = [0, 0, 0, 0, 1, 1, 1, 1]
        controls = [[R, 0, 1], [R, R / 3, 1], [R / 3, R, 1], [0, R, 1]]
        degree = 3
    return {"kind": "rational_spline", "knots": knots,
            "homogeneous": [[x * w, y * w, 0, w] for x, y, w in controls]}, controls, degree, knots


def line(a, b):
    return {"kind": "line", "start": a, "end": b}


def uv_line(a, b):
    return {"kind": "spline", "knots": [0, 0, 1, 1], "points": [a, b]}


def add_use(edge_id, face_id, position, upper):
    return {"edge": edge_id, "forward": upper, "pcurve": None, "loop": 0, "position": position}


def main():
    case = os.environ.get("SCT_PRISM_CURVE_CASE", "rational_quadratic")
    curve, ctrl, degree, knots = qcurve(case)
    arc_2d = {"kind": "rational_spline", "knots": knots,
              "homogeneous": [[x * w, y * w, w] for x, y, w in ctrl]}
    edge_arc = {"curve": curve, "nurbs": None, "interval": [0, 1], "vertices": [1, 2], "tolerance": TOL, "uses": []}
    # Vertex order: origin, x-axis endpoint, y-axis endpoint, then their top copies.
    vertices = [{"point": p, "tolerance": TOL} for p in ([0,0,0], [R,0,0], [0,R,0], [0,0,H], [R,0,H], [0,R,H])]
    edges = [
        {"curve": line([0,0,0],[R,0,0]), "nurbs": None, "interval":[0,1], "vertices":[0,1], "tolerance":TOL,"uses":[]},
        edge_arc,
        {"curve": line([0,R,0],[0,0,0]), "nurbs": None, "interval":[0,1], "vertices":[2,0], "tolerance":TOL,"uses":[]},
        {"curve": line([0,0,H],[R,0,H]), "nurbs": None, "interval":[0,1], "vertices":[3,4], "tolerance":TOL,"uses":[]},
        {"curve": {"kind":"rational_spline","knots":knots,
                   "homogeneous":[[x*w,y*w,H*w,w] for x,y,w in ctrl]}, "nurbs":None,"interval":[0,1],"vertices":[4,5],"tolerance":TOL,"uses":[]},
        {"curve": line([0,R,H],[0,0,H]), "nurbs": None, "interval":[0,1], "vertices":[5,3], "tolerance":TOL,"uses":[]},
        {"curve": line([0,0,0],[0,0,H]), "nurbs": None, "interval":[0,1], "vertices":[0,3], "tolerance":TOL,"uses":[]},
        {"curve": line([R,0,0],[R,0,H]), "nurbs": None, "interval":[0,1], "vertices":[1,4], "tolerance":TOL,"uses":[]},
        {"curve": line([0,R,0],[0,R,H]), "nurbs": None, "interval":[0,1], "vertices":[2,5], "tolerance":TOL,"uses":[]},
    ]
    # Coedges each carry a p-curve using the same edge parameter, with directions
    # expressed in the local (u,v) coordinates of their surface.
    def pc_edge(i, forward, pcurve): return {"edge":i,"forward":forward,"pcurve":pcurve}
    arc_2d_bottom = {"kind":"rational_spline", "knots":knots,
                     "homogeneous":[[x*w, -y*w, w] for x,y,w in ctrl]}
    bottom = {"surface":{"kind":"plane","origin":[0,0,0],"u_axis":[1,0,0],"v_axis":[0,-1,0]},"domain":[[0,R],[-R,0]],
              "loops":[{"kind":"edges","edges":[pc_edge(2,False,uv_line([0,-R],[0,0])),pc_edge(1,False,arc_2d_bottom),pc_edge(0,False,uv_line([0,0],[R,0]))]}]}
    top = {"surface":{"kind":"plane","origin":[0,0,H],"u_axis":[1,0,0],"v_axis":[0,1,0]},"domain":[[0,R],[0,R]],
           "loops":[{"kind":"edges","edges":[pc_edge(3,True,uv_line([0,0],[R,0])),pc_edge(4,True,arc_2d),pc_edge(5,True,uv_line([0,R],[0,0]))]}]}
    # Ruled surface is a tensor product of the outline curve and a linear axial basis.
    # Control grid is u-major, v-minor; axial weights stay constant.
    surface_controls = [[[x*w, y*w, z*w, w] for z in (0, H)] for x, y, w in ctrl]
    curved = {"surface":{"kind":"rational_spline",
                         "u_knots":knots,"v_knots":[0,0,H,H],"homogeneous":surface_controls},
              "domain":[[0,1],[0,H]],"loops":[{"kind":"edges","edges":[pc_edge(1,True,uv_line([0,0],[1,0])),
                  pc_edge(8,True,uv_line([1,0],[1,H])),pc_edge(4,False,uv_line([0,H],[1,H])),pc_edge(7,False,uv_line([0,0],[0,H]))]}]}
    xside = {"surface":{"kind":"plane","origin":[0,0,0],"u_axis":[1,0,0],"v_axis":[0,0,1]},"domain":[[0,R],[0,H]],
             "loops":[{"kind":"edges","edges":[pc_edge(0,True,uv_line([0,0],[R,0])),pc_edge(7,True,uv_line([R,0],[R,H])),
                 pc_edge(3,False,uv_line([0,H],[R,H])),pc_edge(6,False,uv_line([0,0],[0,H]))]}]}
    yside = {"surface":{"kind":"plane","origin":[0,0,0],"u_axis":[0,0,1],"v_axis":[0,1,0]},"domain":[[0,H],[0,R]],
             "loops":[{"kind":"edges","edges":[pc_edge(6,True,uv_line([0,0],[H,0])),pc_edge(5,False,uv_line([H,R],[H,0])),
                 pc_edge(8,False,uv_line([0,R],[H,R])),pc_edge(2,True,uv_line([0,R],[0,0]))]}]}
    faces=[bottom,top,curved,xside,yside]
    # Direct records require canonical first-use ordering for both edge and vertex tables.
    edge_order = [2, 1, 0, 3, 4, 5, 8, 7, 6]
    edge_remap = {old: new for new, old in enumerate(edge_order)}
    edges = [edges[old] for old in edge_order]
    for edge_item in edges:
        edge_item["vertices"] = [({2: 0, 0: 1, 1: 2, 3: 3, 4: 4, 5: 5}[v]) for v in edge_item["vertices"]]
    vertices = [vertices[i] for i in [2, 0, 1, 3, 4, 5]]
    for face_item in faces:
        for loop_item in face_item["loops"]:
            for coedge_item in loop_item["edges"]:
                coedge_item["edge"] = edge_remap[coedge_item["edge"]]
    # Edge-use list is emitted in face loop order; host validates it against the coedges.
    for fi, face in enumerate(faces):
        for li, loop in enumerate(face["loops"]):
            for pos, co in enumerate(loop["edges"]):
                edges[co["edge"]]["uses"].append({"face":fi,"loop":li,"position":pos,"upper":not co["forward"]})
    brep={"version":4,"tolerance":TOL,"regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
          "shells":[{"kind":"faces","faces":[{"face":i,"forward":True} for i in range(len(faces))],"wires":[]}],
          "faces":faces,"edges":edges,"vertices":vertices}
    name="R1.7-rational-arc-prism" if degree==2 else "R1.8-polynomial-cubic-prism"
    body="RationalArcPrism" if degree==2 else "CubicPrism"
    records={"system":"SCT direct-record probe","bodies":[{"name":body,"brep":brep,"face_origin":list(range(len(faces)))}]}
    feature={"type":"import","name":name,"file":name+".json","step":"","id":1,"suppressed":False,"records":records,"body_names":[body]}
    commands=[{"command":"timeline.add","params":{"feature":feature}},
              {"command":"model.faces","params":{"body":body}}, {"command":"model.edges","params":{"body":body}},
              {"command":"timeline.compute_all","params":{}}, {"command":"inspect.measure","params":{"bodies":[body]}},
              {"command":"file.save_as","params":{"path":str(OUT/(name+".sc")),"format":"container"}},
              {"command":"file.export","params":{"bodies":[body],"path":str(OUT/(body+".step")),"format":"step"}}]
    (OUT/(name+".json")).write_text(json.dumps({"commands":commands},indent=2)+"\n")
    selections=[]
    for kind,count in (("face",len(faces)),("edge",len(edges))):
        for index in range(count):
            selections.extend([{"command":"select.set","params":{"items":[{"type":kind,"body":body,"index":index}]}},{"command":"selection.get","params":{}}])
    (OUT/(name+"-selections.json")).write_text(json.dumps({"commands":selections},indent=2)+"\n")
    reopen=[{"command":"model.faces","params":{"body":body}},{"command":"model.edges","params":{"body":body}},
            {"command":"timeline.inspect","params":{"feature":1}},{"command":"inspect.measure","params":{"bodies":[body]}}]
    (OUT/(name+"-reopen.json")).write_text(json.dumps({"commands":reopen},indent=2)+"\n")

if __name__=="__main__": main()
