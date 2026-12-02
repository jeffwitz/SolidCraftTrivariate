#!/usr/bin/env python3
"""Independent exact sequential preparation of original vertical design corners.

Planar geometric witness only: persistent parents, semantic subface transport,
three-dimensional assembly and metric edge edits remain production obligations.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import embedded_edge_templates as t


def t1_on_quad(quad,e):
    e,p,i,q=t.rotate_to(quad,e)
    def mapped(uv):
        u,v=uv
        return tuple((1-u)*(1-v)*i[k]+u*(1-v)*q[k]+u*v*e[k]+(1-u)*v*p[k] for k in range(2))
    result=[[mapped(p) for p in cell] for cell in t.t1(F(1,3),F(2,3))]
    assert all(t.convex(q) for q in result)
    assert sum(map(t.area,result))==t.area(quad)
    return result


def prepare_section(cells,original_vertices,reverse_order=False):
    original=list(cells.values());protected={};steps=[]
    for step,e in enumerate(sorted(original_vertices,reverse=reverse_order)):
        owners={id:q for id,q in cells.items() if e in q}
        assert owners and not (set(owners)&set(protected))
        fan=list(owners.values());q=len(fan)
        if q==2 and all(not (set(cell)&(original_vertices-{e})) for cell in fan):
            protected.update(owners)
            steps.append({'q_before':q,'method':'retain_isolated_pair','created':0})
            continue
        if q==1:
            generated=t1_on_quad(fan[0],e);method='t1'
        else:
            collar=t.collar_fan(fan,e,original_vertices,retain_quads=True)
            if collar['status']!='strict_collar':
                return {'status':collar['status'],'step':step,'q_before':q}
            generated=collar['quads'];method='collar'
        assert all(not (set(cell)&(original_vertices-{e})) for cell in generated[:2])
        for id in owners:del cells[id]
        created={f'prepared-{step}-{i}':cell for i,cell in enumerate(generated)}
        cells.update(created)
        protected.update({f'prepared-{step}-{i}':generated[i] for i in range(2)})
        assert all(cells[id]==cell for id,cell in protected.items())
        steps.append({'q_before':q,'method':method,'created':len(generated)})
    result=list(cells.values())
    assert set(t.counts(result,original_vertices).values())=={2}
    assert all(t.convex(q) for q in result)
    assert sum(map(t.area,result))==sum(map(t.area,original))
    vertices={v for q in original+result for v in q}
    assert t.split_boundary(original,vertices)==t.split_boundary(result,vertices)
    assert len(protected)==2*len(original_vertices)
    return {'status':'prepared','original_design_vertices':len(original_vertices),
            'initial_cells':len(original),'final_cells':len(result),
            'protected_folded_cells':len(protected),'steps':steps}


def section_key(block,recipe):
    _,_,r=block['degrees'];controls=block['controls']
    a=t.source_point(recipe,t.cartesian(controls[0]))
    b=t.source_point(recipe,t.cartesian(controls[r]))
    assert a[:2]==b[:2] and a[2]!=b[2]
    return tuple(sorted((a[2],b[2])))


def assess(census,models):
    rows=[]
    for case in census['cases']:
        if case['census']['status']!='inventoried':continue
        recipe=case['source_recipe']
        blocks={b['id']:b for b in json.loads((models/(case['case']+'.json')).read_text())['blocks']}
        targets=[s for c in case['census']['chains'] if c['class']=='V' for s in c['segments']]
        layers=defaultdict(set)
        for s in targets:
            endpoints=[t.source_point(recipe,t.cartesian(p)) for p in s['endpoints_homogeneous']]
            assert endpoints[0][:2]==endpoints[1][:2]
            key=tuple(sorted((endpoints[0][2],endpoints[1][2])))
            assert all(section_key(blocks[o['block']],recipe)==key for o in s['incident_cells'])
            layers[key].add(endpoints[0][:2])
        for key,vertices in layers.items():
            cells={id:q for id,b in blocks.items() if (q:=t.section_quad(b,recipe)) is not None
                   and section_key(b,recipe)==key}
            for reverse in [False,True]:
                result=prepare_section(dict(cells),vertices,reverse)
                rows.append({'case':case['case'],'z_interval':key,'cell_counts_are_bilinear_only':True,
                             'order':'reverse' if reverse else 'forward',**result})
    return {'scope':'planar geometric sequential witness, not public edit qualification',
            'sections':rows,'summary':dict(Counter(r['status'] for r in rows))}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census',type=Path);parser.add_argument('models',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    result=assess(json.loads(args.census.read_text()),args.models)
    args.output.write_text(json.dumps(result,indent=2,default=str)+'\n')
    print(json.dumps(result['summary']))


if __name__=='__main__':main()
