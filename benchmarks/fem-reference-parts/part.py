"""Write the public benchmark histories (mm). Every part is a stack along z."""
import json, os, sys
from decimal import Decimal
OUT = str(__import__("pathlib").Path(__file__).parent / "histories")
class Part:
    def __init__(s, name): s.name, s.c, s.n = name, [], 0
    def add(s, **f):
        s.n += 1; f.update(id=s.n, suppressed=False); f.setdefault('name', f'F{s.n}')
        s.c.append(dict(command='timeline.add', params=dict(feature=f))); return s.n
    def solid(s, op, **f): return s.add(operation=op if s.n else 'new_body', body_names=['Body1'], **f)
    def box(s, op, x, y, z, l, w, h): return s.solid(op, type='box', corner=[x, y, z], length=str(l), width=str(w), height=str(h))
    def cyl(s, op, x, y, z, r, h, axis=(0, 0, 1)): return s.solid(op, type='cylinder', base=[x, y, z], axis=list(axis), radius=str(r), height=str(h))
    def poly(s, op, z, h, loop):
        """loop: points (x, y), or (x, y, cx, cy) when a counterclockwise arc starts there."""
        pts = [dict(fixed=True, id='origin', pos=[0., 0.])] + [dict(fixed=False, id=f'p{i}', pos=[float(p[0]), float(p[1])]) for i, p in enumerate(loop)]
        cur, n = [], len(loop)
        for i, p in enumerate(loop):
            e = dict(a=i+1, b=(i+1) % n+1, construction=False, id=f'l{i+1}', type='line')
            if len(p) == 4: pts.append(dict(fixed=False, id=f'c{i}', pos=[float(p[2]), float(p[3])])); e.update(type='arc', c=len(pts)-1)
            cur.append(e)
        plane = dict(type='origin', name='XY') if not z else dict(type='offset', base=dict(type='origin', name='XY'), distance=str(z))
        k = s.add(type='sketch', plane=plane, sketch=dict(constraints=[], counters={}, curves=cur, points=pts))
        first = not any('operation' in c['params']['feature'] for c in s.c)
        return s.add(type='extrude', operation='new_body' if first else op, body_names=['Body1'], param_names=[f'd{k}x'], sketch=k, profiles=dict(type='all'),
                     extent=dict(convention='total_distance', direction='positive', distance=str(h)))
    def finish(s, kind, size, edges): s.c.append(dict(command='solid.'+kind, params={'body': 'Body1', 'edges': edges, 'tangent_chain': True, 'radius' if kind == 'fillet' else 'distance': f'{size} mm'}))
    def write(s): json.dump(dict(omitted=[], path=None, script=dict(commands=s.c)), open(f'{OUT}/{s.name}.json', 'w'), indent=1)
