#!/usr/bin/env python3
"""Independent exact planar assessment of T1/T2 and two-quad fan rotations.

This diagnostic never calls a production template constructor. Fractions check
convexity, material area, the complete outer edge chain and other design-corner
incidences. It does not prove a future rational 3D treatment or merge.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from math import ceil
import json
from pathlib import Path


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def cross(a, b):
    return a[0]*b[1]-a[1]*b[0]


def area(poly):
    return sum(cross(a, b) for a, b in zip(poly, poly[1:]+poly[:1]))/2


def convex(poly):
    return len(set(poly)) == 4 and all(
        cross(sub(poly[(i+1)%4], poly[i]), sub(poly[(i-1)%4], poly[i])) > 0
        for i in range(4))


def boundary(quads):
    edges = Counter()
    for quad in quads:
        for a, b in zip(quad, quad[1:]+quad[:1]):
            key = tuple(sorted((a, b)))
            edges[key] += 1 if a < b else -1
    return {edge: count for edge, count in edges.items() if count}


def counts(quads, vertices):
    return {vertex: sum(vertex in quad for quad in quads) for vertex in vertices}


def t1(a, b):
    e,p,i,q = (F(1),F(1)),(F(0),F(1)),(F(0),F(0)),(F(1),F(0))
    x,y,z,w,v = (a,F(1)),(F(1),a),(b,b),(a,b),(b,a)
    return [[e,x,w,z],[e,z,v,y],[x,p,i,w],[v,i,q,y],[z,w,i,v]]


def t2(gamma):
    half=F(1,2)
    e,a,d,m=(F(1),F(1)),(half,F(1)),(half,half+gamma),(half+gamma/2,half+gamma/2)
    first=[e,a,d,m]
    second=[e,m,(half+gamma,half),(F(1),half)]
    rotate=lambda p:(F(1)-p[1],p[0])
    quads=[]
    for _ in range(4):
        quads += [first,second]
        first=list(map(rotate,first)); second=list(map(rotate,second))
    core=[(half,half+gamma),(half-gamma,half),(half,half-gamma),(half+gamma,half)]
    return quads+[core]


def template_checks():
    # Distinct rational parameters; endpoints are deliberately excluded.
    for k in range(1,51):
        a=F(k,101); b=a+(1-a)*F((k%7)+1,9)
        quads=t1(a,b)
        assert all(convex(q) for q in quads)
        assert sum(map(area,quads)) == 1
        assert counts(quads,[(F(1),F(1)),(F(0),F(0))]) == {(F(1),F(1)):2,(F(0),F(0)):3}
        gamma=F(k,103)
        quads=t2(gamma)
        assert all(convex(q) for q in quads)
        assert sum(map(area,quads)) == 1
        assert area(quads[-1]) == 2*gamma*gamma
        assert all(area(q) == (1-2*gamma*gamma)/8 for q in quads[:-1])
        assert set(counts(quads,[(F(0),F(0)),(F(1),F(0)),(F(1),F(1)),(F(0),F(1))]).values()) == {2}
    e=(F(0),F(0))
    unsupported=[[(0,0),(1,0),(1,1),(-3,1)],
                 [(0,0),(-3,1),(-4,-1),(-3,-1)],
                 [(0,0),(-3,-1),(-1,-2),(3,-1)]]
    unsupported=[[tuple(map(F,v)) for v in q] for q in unsupported]
    assert all(convex(q) for q in unsupported)
    assert collar_fan(unsupported,e,{e}) == {'status':'no_existing_dividing_ray'}
    return {"t1_rational_instances":50,"t2_rational_instances":50,
            "t1_domain":"0 < alpha < beta < 1", "t2_domain":"0 < gamma < 1/2",
            "valid_fan_without_represented_dividing_ray":"explicit refusal checked",
            "scope":"exact planar reference templates; no production implementation"}


def inverse(matrix):
    a=[[F(x) for x in row]+[F(i==j) for j in range(3)] for i,row in enumerate(matrix)]
    for i in range(3):
        pivot=next(j for j in range(i,3) if a[j][i])
        a[i],a[pivot]=a[pivot],a[i]
        value=a[i][i]; a[i]=[x/value for x in a[i]]
        for j in range(3):
            if j != i:
                value=a[j][i]; a[j]=[x-value*y for x,y in zip(a[j],a[i])]
    return [row[3:] for row in a]


def source_point(recipe, point):
    while recipe.get("family") == "affine_image_v1":
        transform=recipe["transform"]; den=F(transform["denominator"])
        inv=inverse([[F(v)/den for v in row] for row in transform["matrix"]])
        p=[point[i]-F(transform["translation"][i])/den for i in range(3)]
        point=tuple(sum(inv[i][j]*p[j] for j in range(3)) for i in range(3))
        recipe=recipe["source"]
    return point


def cartesian(h):
    return tuple(F(v,h[3]) for v in h[:3])


def section_quad(block, recipe):
    p,q,r=block["degrees"]
    if p != 1 or q != 1:
        return None
    controls=block["controls"]
    return [source_point(recipe,cartesian(controls[(i*(q+1)+j)*(r+1)]))[:2]
            for i,j in [(0,0),(1,0),(1,1),(0,1)]]


def rotate_to(quad, e):
    i=quad.index(e)
    return quad[i:]+quad[:i]


def reduce_fan(quads, e, protected):
    original_boundary=boundary(quads)
    original_area=sum(map(area,quads))
    original_counts=counts(quads,protected-{e})
    seen=set(); reasons=Counter()
    def search(current, path):
        active=[i for i,q in enumerate(current) if e in q]
        if len(active)==2:
            assert boundary(current)==original_boundary
            assert sum(map(area,current))==original_area
            assert counts(current,protected-{e})==original_counts
            return current,path
        key=tuple(sorted(tuple(sorted(q)) for q in current))
        if key in seen:return None
        seen.add(key)
        for i in active:
            a=rotate_to(current[i],e)
            for j in active:
                if i==j:continue
                b=rotate_to(current[j],e)
                if a[3] != b[1]:continue
                ring=[e,a[1],a[2],a[3],b[2],b[3]]
                if len(set(ring))!=6:continue
                for diagonal,(first,second) in enumerate([
                    ([ring[k] for k in [1,2,3,4]],[ring[k] for k in [4,5,0,1]]),
                    ([ring[k] for k in [2,3,4,5]],[ring[k] for k in [5,0,1,2]])]):
                    if not convex(first) or not convex(second):
                        reasons['nonconvex_quad']+=1;continue
                    next_quads=[q for k,q in enumerate(current) if k not in (i,j)]+[first,second]
                    if counts(next_quads,protected-{e}) != original_counts:
                        reasons['other_design_corner_changed']+=1;continue
                    assert boundary(next_quads)==original_boundary
                    assert sum(map(area,next_quads))==original_area
                    result=search(next_quads,path+[{'diagonal':diagonal,'removed':[i,j],'new_quads':[first,second]}])
                    if result:return result
        return None
    result=search(quads,[])
    return result,dict(reasons)


def split_boundary(quads,extra_vertices=()):
    """Cancel matching subsegments, including exact N2 T-junctions."""
    vertices={v for q in quads for v in q}|set(extra_vertices)
    edges=Counter()
    for q in quads:
        for a,b in zip(q,q[1:]+q[:1]):
            v=sub(b,a); axis=next(i for i in range(2) if v[i])
            cuts=sorted(((p[axis]-a[axis])/v[axis],p) for p in vertices
                        if cross(sub(p,a),v)==0 and 0 <= (p[axis]-a[axis])/v[axis] <= 1)
            for (_,p),(_,r) in zip(cuts,cuts[1:]):
                key=tuple(sorted((p,r)));edges[key]+=1 if p<r else -1
    return {edge:count for edge,count in edges.items() if count}


def ordered_fan(quads,e):
    rotated=[rotate_to(q,e) for q in quads]
    incoming={q[3] for q in rotated}
    start=next(q[1] for q in rotated if q[1] not in incoming)
    by_start={q[1]:q for q in rotated};ordered=[]
    while start in by_start:
        q=by_start.pop(start);ordered.append(q);start=q[3]
    assert not by_start and len(ordered)==len(quads)
    return ordered


def ray_hit(ray,polyline):
    hits=set()
    for a,b in zip(polyline,polyline[1:]):
        v=sub(b,a);det=cross(ray,v)
        if not det:continue
        t=cross(a,v)/det;s=cross(a,ray)/det
        if t>0 and 0<=s<=1:hits.add(t)
    assert len(hits)==1,(ray,polyline,hits)
    return hits.pop()


def dyadic_junctions(quads,inner,source):
    fixed={v for q in source for v in q}|set(inner)
    moving={v for q in quads for v in q}-fixed
    locations={}
    for point in moving:
        hits=[]
        for i,(a,b) in enumerate(zip(inner,inner[1:])):
            d=sub(b,a);axis=next(j for j in range(2) if d[j])
            u=(point[axis]-a[axis])/d[axis]
            if cross(sub(point,a),d)==0 and 0<u<1:hits.append((i,a,d,u))
        assert len(hits)==1
        locations[point]=hits[0]
    for bits in range(1,65):
        denominator=1<<bits;replacements={};keys={i:[(F(0),F(0)),(F(1),F(1))] for i in range(4)}
        for point,(i,a,d,u) in locations.items():
            parameter=F((u*denominator+F(1,2)).numerator//(u*denominator+F(1,2)).denominator,denominator)
            replacements[point]=tuple(a[k]+parameter*d[k] for k in range(2))
            keys[i].append((u,parameter))
        if any(any(a[1]>=b[1] for a,b in zip(sorted(values),sorted(values)[1:])) for values in keys.values()):continue
        candidate=[[replacements.get(point,point) for point in q] for q in quads]
        if all(convex(q) for q in candidate):return candidate,bits
    raise AssertionError('dyadic junction budget exhausted')


def collar_fan(quads,e,protected,retain_quads=False,compact=True,dyadic=True):
    """A 2q+2 strict quad collar; N2 subfaces are intentionally retained."""
    ordered=ordered_fan(quads,e)
    rays=[]
    for q in ordered:rays.extend([sub(q[1],e),sub(q[2],e)])
    rays.append(sub(ordered[-1][3],e))
    r0,s0,slast,rq=rays[0],rays[1],rays[-2],rays[-1]
    def signs(v):return [cross(r0,v),cross(v,rq),cross(s0,v),cross(v,slast)]
    # A geometric corner of the inner polyline must lie on an existing fan ray.
    # Otherwise one remainder triangle is pentagonal, not the advertised quad.
    feasible=[v for v in rays[2:-2] if all(x>0 for x in signs(v))]
    if not feasible:return {'status':'no_existing_dividing_ray'}
    y=feasible[len(feasible)//2]
    # Integer outward factors and an integer upper ray bound retain the exact
    # strict inequalities without multiplying avoidable rational denominators.
    ratio=cross(r0,y)/(cross(s0,y)+cross(r0,s0))
    ratio_p=cross(y,rq)/(cross(slast,rq)+cross(y,slast))
    k=1+(ceil(ratio) if compact else ratio)
    kp=1+(ceil(ratio_p) if compact else ratio_p)
    scale=lambda a,v:tuple(a*x for x in v)
    inner=[r0,scale(k,s0),y,scale(kp,slast),rq]
    hits=[ray_hit(ray,inner) for ray in rays]
    lam=F(1,2*ceil(max(hits))) if compact else 1/(2*max(hits))
    move=lambda v:tuple(e[i]+lam*v[i] for i in range(2))
    a,z,y,zp,b=map(move,inner)
    folded=[[e,a,z,y],[e,y,zp,b]]
    cut=[move(scale(t,v)) for t,v in zip(hits,rays)]
    residual=[]
    for i,q in enumerate(ordered):
        ai,bi,aj=cut[2*i:2*i+3]
        residual.extend([[ai,q[1],q[2],bi],[bi,q[2],q[3],aj]])
    result=folded+residual
    bits=None
    if dyadic:result,bits=dyadic_junctions(result,[a,z,y,zp,b],quads)
    assert all(convex(q) for q in result)
    assert sum(map(area,result))==sum(map(area,quads))
    vertices={v for q in quads+result for v in q}
    assert split_boundary(result,vertices)==split_boundary(quads,vertices)
    assert sum(e in q for q in result)==2
    before=counts(quads,protected-{e});after=counts(result,protected-{e})
    changes=[{'vertex':v,'before_local':before[v],'after_local':after[v]}
             for v in before if before[v]!=after[v]]
    record={'status':'strict_collar','q_after':2,'quad_count':len(result),'scale':lam,'dyadic_bits':bits,
            'minimum_corner_determinant':min(cross(sub(q[(i+1)%4],q[i]),sub(q[(i-1)%4],q[i]))
                                             for q in result for i in range(4)),
            'other_design_corner_changes':changes,'folded_quads':folded}
    if retain_quads:record['quads']=result
    return record


def assess(census, models):
    rows=[]
    for case in census['cases']:
        record=case['census']
        if record['status']!='inventoried':continue
        recipe=case['source_recipe']
        model=json.loads((models/(case['case']+'.json')).read_text())
        blocks={b['id']:b for b in model['blocks']}
        targets=[segment for chain in record['chains'] if chain['class']=='V' for segment in chain['segments']]
        protected={source_point(recipe,cartesian(s['endpoints_homogeneous'][0]))[:2] for s in targets}
        for segment in targets:
            if segment['q'] < 3:continue
            e=source_point(recipe,cartesian(segment['endpoints_homogeneous'][0]))[:2]
            ids=[owner['block'] for owner in segment['incident_cells']]
            quads=[section_quad(blocks[id],recipe) for id in ids]
            row={'case':case['case'],'shell_edge':segment['shell_edge'],'q_before':segment['q'],'dihedral':segment['dihedral']}
            if any(q is None for q in quads):
                row.update(status='unsupported_curved_section')
            else:
                assert all(e in q and convex(q) for q in quads)
                result,reasons=reduce_fan(quads,e,protected)
                row.update(status='reduced_to_two' if result else 'no_convex_flip_sequence',rejected_candidates=reasons)
                if result:
                    row.update(q_after=2,flip_count=len(result[1]),source_blocks=ids,steps=result[1])
                row['collar']=collar_fan(quads,e,protected)
            rows.append(row)
    summary=Counter((r['status'],r['q_before'],r['dihedral']) for r in rows)
    return {'summary':[{'status':s,'q_before':q,'dihedral':d,'count':n} for (s,q,d),n in sorted(summary.items())],
            'fans':rows}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census',type=Path);parser.add_argument('models',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    result={'scope':'independent planar assessment; no production fan constructor',
            'templates':template_checks(),**assess(json.loads(args.census.read_text()),args.models)}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,default=str)+'\n')
    print(json.dumps(result['summary'],indent=2))


if __name__=='__main__':main()
