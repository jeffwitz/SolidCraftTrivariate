"""Offline development checks; run with assertions enabled and a fresh output directory."""
import argparse
from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction as F
import json
from itertools import combinations
from pathlib import Path
from subprocess import run

import cases
import oracle as ref

ROOT = Path(__file__).resolve().parents[3]
PLATE = ROOT / 'docs/results/planar-external-review/inputs/two_triangles.recipe.json'
OFFSET = ROOT / 'tests/counterexamples/nearest_wall_ring.recipe.json'
COPIES = [(1, 0, -89, 134), (0, 1, 0, 0), (3, 0, 0, 0), (3, 4, 17, -83)]


def probe(binary, job, *args, refuse=False):
    p = run([binary, '-', *args], input=json.dumps(job), capture_output=True, text=True, timeout=30)
    if refuse:
        assert p.returncode == 1 and not p.stdout and p.stderr.strip(), args
        return None
    assert p.returncode == 0, p.stderr
    return json.loads(p.stdout)


def disk_check(loops, row):
    i, u, j, v = row['key']
    a, b = [ref.edges(loops[t+1])[k] for t, k in [(i, u), (j, v)]]
    if not row['disks']:
        assert row['cue'] == 'none' and not row['proposed']
        return
    clear = True
    for disk in row['disks']:
        c, p, q = (tuple(F(x)*12 for x in xy) for xy in disk)
        assert any(ref.distance2(x, a) == ref.distance2(y, b) == 0 for x, y in [(p, q), (q, p)])
        r = sum((x-y)**2 for x, y in zip(c, p))
        assert r == sum((x-y)**2 for x, y in zip(c, q)) > 0
        for k, loop in enumerate(loops):
            d = min(ref.distance2(c, seg) for seg in ref.edges(loop))
            if k-1 in [i, j]:
                assert d == r
            elif d <= r:
                clear = False
    assert row['proposed'] == clear


def check_local(job, data):
    expected = ref.local(job)
    assert len(data['pairs']) == len(expected) and data['grid'] == 12
    loops = ref.coords(job)
    for w in data['pairs']:
        key = tuple(w['key'])
        assert (w['status'], w['nearest']) == expected[key][:2]
        if w['status'] == 'eligible':
            assert w['ceiling'] == ref.ceiling(ref.bridge(loops[1:], key), 12*job['height_mm'])
        disk_check(loops, w)
    return expected


def source(job, cells):
    # Subdivide each original wall at every incident vertex, not at
    # the planner's reported splits. Only a stock side may have children.
    boundary = {}
    for k, (p, loop) in enumerate(zip(ref.coords(job), [job['outer'], *job['cuts']])):
        for side, (a, b) in enumerate(ref.edges(p)):
            chain = sorted({x for q in cells for x in q if ref.distance2(x, (a, b)) == 0},
                           key=lambda x: sum((x[d]-a[d])**2 for d in range(2)))
            assert chain[0] == a and chain[-1] == b and (k == 0 or len(chain) == 2)
            if k:
                chain.reverse()
            for edge in zip(chain, chain[1:]):
                boundary[edge] = f"wall/{loop['id']}/{side}"
    return boundary


def check_plan(job, plan, marks):
    cells = [tuple(map(tuple, q)) for q in plan['cells']]
    h = job['height_mm']*12
    bounds = [ref.ceiling(q, h) for q in cells]
    assert all(bounds) and max(bounds) == plan['ceiling']
    for q, key in zip(cells, plan['bridges']):
        assert q == ref.bridge(ref.coords(job)[1:], key)
    assert all(tuple(k) in marks for k in plan['bridges']) == plan['proposed']
    assert tuple(map(sum, zip(*(ref.moments(q) for q in cells)))) == ref.material(job)
    trace = Counter(e for q in cells for e in ref.edges(q))
    walls = source(job, cells)
    assert max(trace.values()) == 1
    assert {e for e in trace if e[::-1] not in trace} == set(walls)
    # No transverse intersection, T-junction or overlap between unrelated sides.
    for a, b in combinations(trace, 2):
        if not set(a).intersection(b):
            assert ref.separated(a, b)
    return walls


def check_native(job, plan, body, walls):
    assert body['schema'] == 'native_nurbs_body_v1' and not body['embedded_edges']
    parents = {p['id']: p for p in body['parents']}
    assert len(parents) == len(body['parents']) == len(plan['cells'])
    exterior, internal = {}, {}
    for p, q in zip(body['parents'], plan['cells']):
        assert p['degrees'] == [1]*3 and p['shape'] == [2]*3
        assert p['knots'] == [[[0, 1]]*2 + [[1, 1]]*2]*3
        assert p['controls'] == [[*q[k], z, 12] for k in (0, 3, 1, 2) for z in [0, 12*job['height_mm']]]
        for axis in range(3):
            for upper in (False, True):
                side = p['id'], axis, upper
                if axis == 2:
                    exterior[side] = 'top' if upper else 'bottom'
                    continue
                xy = tuple(tuple(a[:2]) for k, a in enumerate(p['controls'])
                           if k % 2 == 0 and bool(k & (4 >> axis)) == upper)
                edge = xy if bool(axis) != upper else xy[::-1]
                if edge in walls:
                    exterior[side] = walls[edge]
                else:
                    internal[side] = xy

    def index(r):
        assert r['domain'] == [[[0, 1], [1, 1]]]*2
        return r['parent'], r['axis'], r['upper']
    for face in body['boundary_regions']:
        assert exterior.pop(index(face['region'])) == face['feature']
    for link in body['interfaces']:
        a, b = (internal.pop(index(link[k])) for k in ['first', 'second'])
        o = link['orientation']
        assert not o['swap'] and not o['flip_second']
        assert a == (b[::-1] if o['flip_first'] else b)
    assert not exterior and not internal


def similarities(binary, job, data, *options):
    for a, b, x, y in COPIES:
        transformed = cases.transform(job, a, b, x, y)
        target = deepcopy(data)
        for plan in target['plans']:
            for q in plan['cells']:
                q[:] = [[a*u-b*v+12*x, b*u+a*v+12*y] for u, v in q]
        for row in target['pairs']:
            for disk in row['disks'] or []:
                for point in disk:
                    u, v = map(F, point)
                    point[:] = [str(a*u-b*v+x), str(b*u+a*v+y)]
        assert probe(binary, transformed, *options) == target, (a, b, x, y)


def check(binary, job, dest, rail=None):
    options = [rail] if rail else []
    all_ = probe(binary, job, *options)
    status = check_local(job, all_)
    plans, rows = all_['plans'], all_['pairs']
    scores = [(len(p['cells']), p['ceiling']) for p in plans]
    assert scores == sorted(scores)
    summary = {frozenset(map(tuple, p['bridges'])): (p['placements'], p['ceiling'], p['ties'],
                len(p['cells']), p['centre']) for p in plans}
    assert len(summary) == len(plans) and summary == ref.layouts(job, status, rail)
    marks = {tuple(r['key']) for r in rows if r['proposed']}
    wall_sets = [check_plan(job, p, marks) for p in plans]
    stats = Counter(inputs=1, pairs=len(rows), eligible=sum(x['status']=='eligible' for x in rows),
                    complete=bool(plans), sets=len(plans), placements=sum(p['placements'] for p in plans))
    for name, flag in [('contacts', 'proposed'), ('nearest', 'nearest')]:
        result = probe(binary, job, *options, '--'+name+'-only')
        assert result['pairs'] == [x for x in rows if x[flag]]
        selected = {tuple(x['key']) for x in result['pairs']}
        expect = [p for p in plans if set(map(tuple, p['bridges'])) <= selected]
        assert expect == result['plans']
        stats[name+'_pairs'] = len(selected)
        stats[name+'_local'] = sum(x['status']=='eligible' for x in result['pairs'])
        stats[name+'_closed'] = int(bool(expect))
        stats[name+'_best'] = int(bool(expect) and (len(expect[0]['cells']), expect[0]['ceiling']) == scores[0])
    similarities(binary, job, all_, *options)
    if plans:
        body = probe(binary, job, *options, '--native')
        check_native(job, plans[0], body, wall_sets[0])
        dest.with_suffix('.native.json').write_text(json.dumps(body))
    else:
        probe(binary, job, *options, '--native', refuse=True)
    dest.with_suffix('.json').write_text(json.dumps(dict(job=job, data=all_, stats=stats)))
    return stats


def negatives(binary, job):
    bad = [dict(job, height_mm=0), dict(job, construction=[1]), dict(job, top_shift_mm=[0, 1]),
           dict(job, extra=True), dict(job, cuts=job['cuts'][:1])]
    def change(**edits):
        bad.append(dict(job, cuts=[job['cuts'][0], dict(job['cuts'][1], **edits)]))
    change(id=job['cuts'][0]['id'])
    change(z_interval_mm=[1, 20])
    change(vertices=job['cuts'][0]['vertices'])
    change(vertices=job['cuts'][1]['vertices'][::-1])
    change(vertices=[[53, 44], [96, 26], [92, 57]])
    change(vertices=[[73, 44], [96, 26], [80, 46], [92, 57]])
    change(vertices=[[73, 44], [96, 26], [120, 57]])
    change(vertices=[[73, 44], [96, 26], [1025, 57]])
    for c in bad:
        probe(binary, c, '--native', refuse=True)
    return len(bad)


def main():
    if not __debug__:
        raise SystemExit('assertions are required')
    # Same line, disjoint vs endpoint contact, overlap and crossing.
    edge = ((0, 0), (1, 0))
    assert ref.separated(edge, ((2, 0), (3, 0)))
    assert not ref.separated(edge, ((1, 0), (2, 0)))
    assert not ref.separated(edge, ((-1, 0), (2, 0)))
    assert not ref.separated(edge, ((0, -1), (1, 1)))
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary', type=Path)
    p.add_argument('dest', type=Path)
    p.add_argument('--all', action='store_true', help='all 50 per family instead of the short check')
    args = p.parse_args()
    root = args.dest
    root.mkdir(exist_ok=False)
    plate = json.loads(PLATE.read_bytes())
    print('invalid inputs:', negatives(args.binary, plate))
    two = check(args.binary, plate, root/'plate')
    assert two['contacts_closed'] and two['sets'] == two['placements'] == 1
    offset = check(args.binary, json.loads(OFFSET.read_bytes()), root/'offset')
    assert offset['complete'] and not offset['nearest_closed']
    seen, counts = set(), defaultdict(Counter)
    for family, i, job in cases.generated():
        if not args.all and i not in (0, 1, 15, 41):
            continue
        fingerprint = json.dumps(job, sort_keys=True)
        assert fingerprint not in seen
        seen.add(fingerprint)
        try:
            counts[family].update(check(args.binary, job, root/f'{family}-{i}'))
        except Exception:
            print('failed:', family, i)
            raise
    assert len(counts) == 10 and all(c['inputs'] == (50 if args.all else 4) for c in counts.values())
    totals = Counter()
    for k, v in counts.items():
        print(k, dict(v))
        totals.update(v)
    print('development only:', dict(totals))
    (root/'counts.json').write_text(json.dumps(counts, indent=2)+'\n')


if __name__ == '__main__':
    main()
