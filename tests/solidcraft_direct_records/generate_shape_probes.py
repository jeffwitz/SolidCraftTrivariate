"""Generate direct-record fixtures for WP-R1.1 through R1.5."""

import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / os.environ.get("SCT_DIRECT_RECORDS_BUILD", "build/solidcraft-direct-records")
OUT.mkdir(parents=True, exist_ok=True)
TOL = 1e-8


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    n = sum(x * x for x in a) ** 0.5
    return tuple(x / n for x in a)


def face(outer, holes=()):
    """A planar face whose boundary loops are already oriented outward."""
    origin = outer[0]
    u_axis = norm(sub(outer[1], origin))
    normal = norm(cross(sub(outer[1], origin), sub(outer[2], origin)))
    v_axis = cross(normal, u_axis)
    loops = []
    for points in (outer, *holes):
        uv = [(dot(sub(p, origin), u_axis), dot(sub(p, origin), v_axis)) for p in points]
        loops.append({"points": points, "uv": uv})
    return {"origin": origin, "u": u_axis, "v": v_axis, "loops": loops}


def prism_faces(blind, zfloor=8.0):
    # Independent analytic geometry: 20 x 16 x 12 box; square opening [7,13]^2.
    z0, z1 = 0.0, 12.0
    xf, xb, yf, yb = 0.0, 20.0, 0.0, 16.0
    xa, xc, ya, yc = 7.0, 13.0, 5.0, 11.0
    p = lambda x, y, z: (x, y, z)
    outer_bottom = [p(xf,yf,z0), p(xf,yb,z0), p(xb,yb,z0), p(xb,yf,z0)]
    outer_top = [p(xf,yf,z1), p(xb,yf,z1), p(xb,yb,z1), p(xf,yb,z1)]
    inner_bottom = [p(xa,ya,z0), p(xc,ya,z0), p(xc,yc,z0), p(xa,yc,z0)]
    inner_top = [p(xa,ya,z1), p(xa,yc,z1), p(xc,yc,z1), p(xc,ya,z1)]
    faces = [face(outer_bottom, [inner_bottom]) if not blind else face(outer_bottom)]
    faces.extend([
        face(outer_top, [inner_top]),
        face([p(xf,yf,z0), p(xb,yf,z0), p(xb,yf,z1), p(xf,yf,z1)]),
        face([p(xf,yb,z0), p(xf,yb,z1), p(xb,yb,z1), p(xb,yb,z0)]),
        face([p(xf,yf,z0), p(xf,yf,z1), p(xf,yb,z1), p(xf,yb,z0)]),
        face([p(xb,yf,z0), p(xb,yb,z0), p(xb,yb,z1), p(xb,yf,z1)]),
    ])
    if blind:
        # Pocket walls connect the top opening to its flat floor.
        faces.extend([
            face([p(xa,ya,zfloor), p(xa,yc,zfloor), p(xa,yc,z1), p(xa,ya,z1)]),
            face([p(xc,ya,zfloor), p(xc,ya,z1), p(xc,yc,z1), p(xc,yc,zfloor)]),
            face([p(xa,ya,zfloor), p(xa,ya,z1), p(xc,ya,z1), p(xc,ya,zfloor)]),
            face([p(xa,yc,zfloor), p(xc,yc,zfloor), p(xc,yc,z1), p(xa,yc,z1)]),
            face([p(xa,ya,zfloor), p(xc,ya,zfloor), p(xc,yc,zfloor), p(xa,yc,zfloor)]),
        ])
    else:
        # Through-hole wall normals point toward the opening.
        faces.extend([
            face([p(xa,ya,z0), p(xa,yc,z0), p(xa,yc,z1), p(xa,ya,z1)]),
            face([p(xc,ya,z0), p(xc,ya,z1), p(xc,yc,z1), p(xc,yc,z0)]),
            face([p(xa,ya,z0), p(xa,ya,z1), p(xc,ya,z1), p(xc,ya,z0)]),
            face([p(xa,yc,z0), p(xc,yc,z0), p(xc,yc,z1), p(xa,yc,z1)]),
        ])
    return faces


def records_for(name, blind, zfloor=8.0):
    faces = prism_faces(blind, zfloor=zfloor)
    vertices, vertex_ids, edges, edge_ids = [], {}, [], {}
    brep_faces = []
    for fi, f in enumerate(faces):
        out_loops = []
        for li, loop in enumerate(f["loops"]):
            points, uv = loop["points"], loop["uv"]
            coedges = []
            for pos, (a, b) in enumerate(zip(range(len(points)), list(range(1, len(points))) + [0])):
                va, vb = points[a], points[b]
                for point in (va, vb):
                    if point not in vertex_ids:
                        vertex_ids[point] = len(vertices)
                        vertices.append({"point": list(point), "tolerance": TOL})
                ia, ib = vertex_ids[va], vertex_ids[vb]
                key = tuple(sorted((ia, ib)))
                if key not in edge_ids:
                    ei = len(edges)
                    edge_ids[key] = ei
                    edges.append({
                        "curve": {"kind": "line", "start": list(va), "end": list(vb)},
                        "interval": [0.0, 1.0], "vertices": [ia, ib],
                        "tolerance": TOL, "uses": [],
                    })
                    forward = True
                else:
                    ei = edge_ids[key]
                    forward = edges[ei]["vertices"] == [ia, ib]
                uv_a, uv_b = uv[a], uv[b]
                edge_forward = edges[ei]["vertices"] == [ia, ib]
                if not edge_forward:
                    uv_a, uv_b = uv_b, uv_a
                edges[ei]["uses"].append({"face": fi, "loop": li, "position": pos, "upper": not edge_forward})
                coedges.append({
                    "edge": ei, "forward": edge_forward,
                    "pcurve": {"kind": "spline", "knots": [0.0,0.0,1.0,1.0], "points": [list(uv_a),list(uv_b)]},
                })
            out_loops.append({"kind": "edges", "edges": coedges})
        brep_faces.append({
            "surface": {"kind":"plane", "origin":list(f["origin"]), "u_axis":list(f["u"]), "v_axis":list(f["v"])},
            "domain": [[-1000.0,1000.0],[-1000.0,1000.0]], "loops":out_loops,
        })
    brep = {"version":4,"tolerance":TOL,
        "regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
        "shells":[{"kind":"faces","faces":[{"face":i,"forward":True} for i in range(len(faces))],"wires":[]}],
        "faces":brep_faces,"edges":edges,"vertices":vertices}
    return {"system":"SCT direct-record probe","bodies":[{"name":name,"brep":brep,"face_origin":list(range(len(faces)))}]}


def circle_pcurve(radius, y_sign=1.0, cx=0.0, cy=0.0):
    """Rational quadratic representation of one full circle, four quarter spans."""
    w = 2.0**-0.5
    xy = [(radius,0,1),(radius,radius,w),(0,radius,1),(-radius,radius,w),
          (-radius,0,1),(-radius,-radius,w),(0,-radius,1),(radius,-radius,w),(radius,0,1)]
    knots = [0.0,0.0,0.0]
    for j in range(1,4): knots += [j*math.pi/2,j*math.pi/2]
    knots += [2*math.pi]*3
    return {"kind":"rational_spline","knots":knots,
            "homogeneous":[[(x+cx)*wt,(y*y_sign+cy)*wt,wt] for x,y,wt in xy]}


def circle_nurbs(radius, z):
    pcurve=circle_pcurve(radius,1.0)
    homogeneous=[]
    for x,y,w in pcurve["homogeneous"]:
        homogeneous.append([x,y,z*w,w])
    return {"kind":"rational_spline","knots":pcurve["knots"],"homogeneous":homogeneous}


def cylinder_nurbs(radius, height):
    curve=circle_nurbs(radius,0)
    rows=[]
    for hx,hy,hz,w in curve["homogeneous"]:
        rows.append([[hx,hy,hz,w],[hx,hy,hz+height*w,w]])
    return {"kind":"rational_spline","u_knots":curve["knots"],"v_knots":[0,0,height,height],"homogeneous":rows}


def cylinder_records(name, with_box=False):
    """One periodic analytic cylinder, optionally as a bore in a box."""
    r, h = 5.0, 12.0
    tau = 2.0*math.pi
    vtol = TOL
    if not with_box:
        verts = [{"point":[r,0.0,0.0],"tolerance":vtol},{"point":[r,0.0,h],"tolerance":vtol}]
        edge_records = [
            {"curve":{"kind":"circle","frame":{"origin":[0,0,0],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r},"nurbs":circle_nurbs(r,0),"interval":[0,tau],"vertices":[0,0],"tolerance":vtol,"uses":[{"face":0,"loop":0,"position":0,"upper":False},{"face":1,"loop":0,"position":0,"upper":True}]},
            {"curve":{"kind":"line","start":[r,0,0],"end":[r,0,h]},"interval":[0,1],"vertices":[0,1],"tolerance":vtol,"uses":[{"face":0,"loop":0,"position":1,"upper":False},{"face":0,"loop":0,"position":3,"upper":True}]},
            {"curve":{"kind":"circle","frame":{"origin":[0,0,h],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r},"nurbs":circle_nurbs(r,h),"interval":[0,tau],"vertices":[1,1],"tolerance":vtol,"uses":[{"face":0,"loop":0,"position":2,"upper":True},{"face":2,"loop":0,"position":0,"upper":False}]},
        ]
        line0={"kind":"spline","knots":[0,0,tau,tau],"points":[[0,0],[tau,0]]}
        line1={"kind":"spline","knots":[0,0,1,1],"points":[[tau,0],[tau,h]]}
        line2={"kind":"spline","knots":[0,0,tau,tau],"points":[[0,h],[tau,h]]}
        line3={"kind":"spline","knots":[0,0,1,1],"points":[[0,0],[0,h]]}
        cyl_face={"surface":{"kind":"cylinder","frame":{"origin":[0,0,0],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r},"nurbs":cylinder_nurbs(r,h),"domain":[[0,tau],[0,h]],"loops":[{"kind":"edges","edges":[
            {"edge":0,"forward":True,"pcurve":line0},{"edge":1,"forward":True,"pcurve":line1},
            {"edge":2,"forward":False,"pcurve":line2},{"edge":1,"forward":False,"pcurve":line3}]}]}
        bottom={"surface":{"kind":"plane","origin":[0,0,0],"u_axis":[1,0,0],"v_axis":[0,-1,0]},"domain":[[-r,r],[-r,r]],"loops":[{"kind":"edges","edges":[{"edge":0,"forward":False,"pcurve":circle_pcurve(r,-1)}]}]}
        top={"surface":{"kind":"plane","origin":[0,0,h],"u_axis":[1,0,0],"v_axis":[0,1,0]},"domain":[[-r,r],[-r,r]],"loops":[{"kind":"edges","edges":[{"edge":2,"forward":True,"pcurve":circle_pcurve(r,1)}]}]}
        brep={"version":4,"tolerance":vtol,"regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
              "shells":[{"kind":"faces","faces":[{"face":i,"forward":True} for i in range(3)],"wires":[]}],
              "faces":[cyl_face,bottom,top],"edges":edge_records,"vertices":verts}
        return {"system":"SCT direct-record probe","bodies":[{"name":name,"brep":brep,"face_origin":[0,1,2]}]}
    # 20 x 20 x 12 stock with one centered through bore.
    z0,z1=0.0,h; x0,x1=-10.0,10.0; y0,y1=-10.0,10.0
    verts=[]; vids={}; edges=[]; edge_map={}; faces=[]
    def vertex(p):
        p=tuple(float(x) for x in p)
        if p not in vids:
            vids[p]=len(verts); verts.append({"point":list(p),"tolerance":vtol})
        return vids[p]
    def add_edge(key, curve, nurbs, interval, start, end, fi, li, pos, forward, pcurve):
        if key not in edge_map:
            ei=len(edges); edge_map[key]=ei
            edges.append({"curve":curve,"nurbs":nurbs,"interval":interval,"vertices":[vertex(start),vertex(end)],"tolerance":vtol,"uses":[]})
        ei=edge_map[key]
        e=edges[ei]
        # Full circles have a single vertex; lines use their stored endpoint order.
        actual_forward = forward if curve["kind"]=="circle" else e["vertices"]==[vertex(start),vertex(end)]
        e["uses"].append({"face":fi,"loop":li,"position":pos,"upper":not actual_forward})
        return {"edge":ei,"forward":actual_forward,"pcurve":pcurve}
    def line_key(a,b):
        return ("line",tuple(sorted((tuple(a),tuple(b)))))
    def plane_pcurve(origin,u,v,a,b):
        def uv(p):
            d=sub(p,origin); return [dot(d,u),dot(d,v)]
        return {"kind":"spline","knots":[0,0,1,1],"points":[uv(a),uv(b)]}
    def plane_edge_pcurve(key,origin,u,v,a,b):
        if key in edge_map:
            e=edges[edge_map[key]]
            a=verts[e["vertices"][0]]["point"]
            b=verts[e["vertices"][1]]["point"]
        return plane_pcurve(origin,u,v,a,b)
    # Caps, followed by the four stock sides. Their surface frames are chosen so
    # each listed outer polygon is CCW relative to that surface's natural normal.
    cap_specs=[
        ("bottom",[x0,y1,z0],[1,0,0],[0,-1,0],[[x0,y0,z0],[x0,y1,z0],[x1,y1,z0],[x1,y0,z0]],False),
        ("top",[x0,y0,z1],[1,0,0],[0,1,0],[[x0,y0,z1],[x1,y0,z1],[x1,y1,z1],[x0,y1,z1]],True),
    ]
    for name0,origin,u,v,outer,is_top in cap_specs:
        fi=len(faces); loop=[]
        for pos,(a,b) in enumerate(zip(outer,outer[1:]+outer[:1])):
            key=line_key(a,b)
            loop.append(add_edge(key,{"kind":"line","start":a,"end":b},None,[0,1],a,b,fi,0,pos,True,plane_edge_pcurve(key,origin,u,v,a,b)))
        circle_face_forward = False if is_top else True
        cp=circle_pcurve(r,1.0 if is_top else -1.0,10.0,10.0)
        cf=1 if is_top else 0
        start=(r,0.0,z1 if is_top else z0)
        ce_key=("circle",z1 if is_top else z0)
        curve={"kind":"circle","frame":{"origin":[0,0,z1 if is_top else z0],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r}
        loop_hole=[add_edge(ce_key,curve,circle_nurbs(r,z1 if is_top else z0),[0,tau],start,start,fi,1,0,circle_face_forward,cp)]
        surface={"kind":"plane","origin":origin,"u_axis":u,"v_axis":v}
        faces.append({"surface":surface,"domain":[[0,20],[0,20]],"loops":[{"kind":"edges","edges":loop},{"kind":"edges","edges":loop_hole}]})
    side_specs=[
      ([[x0,y0,z0],[x1,y0,z0],[x1,y0,z1],[x0,y0,z1]],[1,0,0],[0,0,1]),
      ([[x0,y1,z0],[x0,y1,z1],[x1,y1,z1],[x1,y1,z0]],[0,0,1],[1,0,0]),
      ([[x0,y0,z0],[x0,y0,z1],[x0,y1,z1],[x0,y1,z0]],[0,0,1],[0,1,0]),
      ([[x1,y0,z0],[x1,y1,z0],[x1,y1,z1],[x1,y0,z1]],[0,1,0],[0,0,1]),
    ]
    for points,u,v in side_specs:
        fi=len(faces); loop=[]; origin=points[0]
        for pos,(a,b) in enumerate(zip(points,points[1:]+points[:1])):
            key=line_key(a,b)
            loop.append(add_edge(key,{"kind":"line","start":a,"end":b},None,[0,1],a,b,fi,0,pos,True,plane_edge_pcurve(key,origin,u,v,a,b)))
        faces.append({"surface":{"kind":"plane","origin":origin,"u_axis":u,"v_axis":v},"domain":[[-20,20],[-20,20]],"loops":[{"kind":"edges","edges":loop}]})
    # Bore wall. The seam is shared twice on this one periodic face.
    fi=len(faces); seam0=(r,0.0,z0); seam1=(r,0.0,z1)
    bp0={"kind":"spline","knots":[0,0,tau,tau],"points":[[0,z0],[tau,z0]]}
    bp1={"kind":"spline","knots":[0,0,1,1],"points":[[tau,z0],[tau,z1]]}
    bp2={"kind":"spline","knots":[0,0,tau,tau],"points":[[0,z1],[tau,z1]]}
    bp3={"kind":"spline","knots":[0,0,1,1],"points":[[0,z0],[0,z1]]}
    cyl_loop=[
      add_edge(("circle",z0),{"kind":"circle","frame":{"origin":[0,0,z0],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r},circle_nurbs(r,z0),[0,tau],seam0,seam0,fi,0,0,True,bp0),
      add_edge(("seam",),{"kind":"line","start":seam0,"end":seam1},None,[0,1],seam0,seam1,fi,0,1,True,bp1),
      add_edge(("circle",z1),{"kind":"circle","frame":{"origin":[0,0,z1],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r},circle_nurbs(r,z1),[0,tau],seam1,seam1,fi,0,2,False,bp2),
      add_edge(("seam",),{"kind":"line","start":seam0,"end":seam1},None,[0,1],seam1,seam0,fi,0,3,False,bp3),
    ]
    faces.append({"surface":{"kind":"cylinder","frame":{"origin":[0,0,0],"x_axis":[1,0,0],"y_axis":[0,1,0]},"radius":r},"nurbs":cylinder_nurbs(r,h),"domain":[[0,tau],[0,h]],"loops":[{"kind":"edges","edges":cyl_loop}]})
    # The shell reverses this cylindrical face, so its seam's first use is
    # visited in reverse loop order by SolidCraft's canonical topology walk.
    edges[edge_map[("seam",)]]["uses"].reverse()
    brep={"version":4,"tolerance":vtol,"regions":[{"shells":[0],"void":False},{"shells":[0],"void":False}],
          "shells":[{"kind":"faces","faces":[{"face":i,"forward":i != len(faces)-1} for i in range(len(faces))],"wires":[]}],
          "faces":faces,"edges":edges,"vertices":verts}
    return {"system":"SCT direct-record probe","bodies":[{"name":name,"brep":brep,"face_origin":list(range(len(faces)))}]}


def main():
    cube_records=json.loads((OUT/"records.json").read_text())
    cube_feature={"type":"import","name":"R1.1 unit cube","file":"records.json","step":"","id":1,"suppressed":False,"records":cube_records,"body_names":["ProbeBody"]}
    cube_commands=[{"command":"timeline.add","params":{"feature":cube_feature}},
                   {"command":"inspect.measure","params":{"bodies":["ProbeBody"]}}]
    (OUT/"cube-measure.json").write_text(json.dumps({"commands":cube_commands},indent=2)+"\n")
    cases = {"through_rect": records_for("ThroughRect", False), "blind_rect": records_for("BlindRect", True),
             "full_cylinder": cylinder_records("FullCylinder"),
             "box_bore": cylinder_records("BoxBore", True)}
    for case, records in cases.items():
        (OUT / f"{case}.records.json").write_text(json.dumps(records, indent=2) + "\n")
    commands=[]
    query_commands=[]
    for i,(case,records) in enumerate(cases.items(),1):
        body=records["bodies"][0]["name"]
        feature={"type":"import","name":case,"file":f"{case}.json","step":"","id":i,"suppressed":False,"records":records,"body_names":[body]}
        commands += [{"command":"timeline.add","params":{"feature":feature}},
                     {"command":"model.faces","params":{"body":body}},
                     {"command":"model.edges","params":{"body":body}},
                     {"command":"model.body_features","params":{"body":body}},
                     {"command":"inspect.measure","params":{"bodies":[body]}}]
        brep=records["bodies"][0]["brep"]
        for kind,count in (("face",len(brep["faces"])),("edge",len(brep["edges"]))):
            for index in range(count):
                query_commands += [
                    {"command":"select.set","params":{"items":[{"type":kind,"body":body,"index":index}]}},
                    {"command":"selection.get","params":{}},
                ]
                if index == 0:
                    query_commands.append({"command":"select.clear","params":{}})
    commands += [{"command":"timeline.compute_all","params":{}},
                 {"command":"file.save_as","params":{"path":str(OUT/"shape-probes.sc"),"format":"container"}},
                 {"command":"timeline.export_script","params":{}}]
    (OUT/"shape-probes.json").write_text(json.dumps({"commands":commands},indent=2)+"\n")
    (OUT/"shape-selection-probes.json").write_text(json.dumps({"commands":query_commands},indent=2)+"\n")
    reopen=[]
    body_names=[records["bodies"][0]["name"] for records in cases.values()]
    for feature_id,body in enumerate(body_names,1):
        reopen += [{"command":"model.faces","params":{"body":body}},
                   {"command":"model.edges","params":{"body":body}},
                   {"command":"model.body_features","params":{"body":body}},
                   {"command":"timeline.inspect","params":{"feature":feature_id}}]
    reopen += [{"command":"inspect.measure","params":{"bodies":body_names}}]
    for body in body_names:
        reopen.append({"command":"file.export","params":{"bodies":[body],"path":str(OUT/f"{body}.step"),"format":"step"}})
    (OUT/"shape-reopen.json").write_text(json.dumps({"commands":reopen},indent=2)+"\n")

    # face_origin is a u64 source-file face index array. These variants test
    # whether it changes host handles or is exposed through host inspection.
    source=cases["through_rect"]
    origin_commands=[]
    string_command=None
    for i,(name,values) in enumerate((
        ("origin_sequential",list(range(10))),
        ("origin_permuted",[9,8,7,6,5,4,3,2,1,0]),
        ("origin_sparse",[1001,2003,4007,8011,16001,32003,64007,128021,256019,512009]),
        ("origin_strings",[f"semantic-{n}" for n in range(10)]),
    ),3):
        variant=json.loads(json.dumps(source))
        variant["bodies"][0]["name"]=name
        variant["bodies"][0]["face_origin"]=values
        feat={"type":"import","name":name,"file":f"{name}.json","step":"","id":i,"suppressed":False,"records":variant,"body_names":[name]}
        if name == "origin_strings":
            string_command={"commands":[{"command":"timeline.add","params":{"feature":feat}}]}
            continue
        origin_commands += [{"command":"timeline.add","params":{"feature":feat}},
                            {"command":"model.faces","params":{"body":name}},
                            {"command":"model.edges","params":{"body":name}},
                            {"command":"model.body_features","params":{"body":name}},
                            {"command":"timeline.inspect","params":{"feature":i}}]
    (OUT/"face-origin-probes.json").write_text(json.dumps({"commands":origin_commands},indent=2)+"\n")
    (OUT/"face-origin-string-refusal.json").write_text(json.dumps(string_command,indent=2)+"\n")

if __name__ == "__main__": main()
