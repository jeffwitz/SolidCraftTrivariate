"""Exposed P2+ inputs: compare closed plans to the exact P1 diagnostic.

The body, not the planner report, supplies the wall, moment, interpolation
and spectral checks. The status of a search is independent of certification.
"""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path
from statistics import median

if __package__:
    from . import build, refinement
    from .measure import require
else:
    import build
    import refinement
    from measure import require


def trace(parent, face):
    """All break points of the linear trace over the restricted wall."""
    axis = face['axis']
    along, height = face['domain']
    start, end = [Q(*q) for q in along]
    require(start < end and [Q(*q) for q in height] == [0, 1], 'wall domain')
    knots = [Q(*q) for q in parent['knots'][1-axis][1:-1]]
    require(knots[0] <= start and end <= knots[-1], 'outside wall')
    nx, ny, nz = parent['shape']
    edge = (parent['shape'][axis]-1)*int(face['upper'])

    def point(i):
        u, v = (i, edge) if axis else (edge, i)
        x, y, _, w = parent['controls'][(ny*u+v)*nz]
        return Q(x, w), Q(y, w)

    for t in [start, *(x for x in knots if start < x < end), end]:
        i = min(len(knots)-2, bisect_right(knots, t)-1)
        r = (t-knots[i])/(knots[i+1]-knots[i])
        yield tuple(x+r*(y-x) for x, y in zip(point(i), point(i+1)))


def walls(job, body):
    """Check every labeled piece against the actual source, exactly once."""
    labels = {}
    for i, loop in enumerate([job['outer'], *job['cuts']]):
        xy = loop['vertices']
        name = loop['id']
        for j, a in enumerate(xy):
            labels[name+f'-e{j}'] = (a, xy[(j+1) % len(xy)], name+'-op' if i else 's-op',
                                     'through_wall' if i else 'lateral')
    parents = {p['id']: p for p in body['parents']}
    intervals = defaultdict(list)
    count = 0
    for region in body['boundary_regions']:
        face, origin = region['region'], region['lineage']
        if face['axis'] == 2:
            require(origin['role'] == ('cap_end' if face['upper'] else 'cap_start'), 'cap role')
            continue
        entity = origin['sketch_entity_id']
        a, b, op, role = labels[entity]
        require((origin['operation_id'], origin['role']) == (op, role), 'wrong operation')
        v = (b[0]-a[0], b[1]-a[1])
        dim = int(not v[0])
        samples = []
        for p in trace(parents[face['parent']], face):
            t = (p[dim]-a[dim])/v[dim]
            require(0 <= t <= 1 and all(p[k] == a[k]+v[k]*t for k in (0, 1)), 'false wall')
            samples.append(t)
        for x, y in zip(samples, samples[1:]):
            intervals[entity].append(sorted([x, y]))
        count += 1
    require(intervals.keys() == labels.keys(), 'missing wall')
    for pieces in intervals.values():
        last = 0
        for x, y in sorted(pieces):
            require(x == last and x < y, 'gap or duplicate wall')
            last = y
        require(last == 1, 'short wall')
    return count


def audit(job, out):
    if 'refusal' in out:
        require(set(out) == {'refusal'} and out['refusal'].startswith('NoPlan {'), 'unexpected refusal')
        return {'grade': 'miss', 'reserve': 'Err(Reserve)' in out['refusal']}
    fields = out['method'].split(';')
    level, added = refinement.check(job, {'body': out['initial']},
                                    dict(body=out['body'], method=';'.join(fields[:9])))
    source, _, size, accepted, stop, strict, cost, _, reserve, same = fields[9:]
    require(stop in ('BudgetReached', 'Exhausted') and 0 < int(accepted) <= int(size), 'search status')
    require((strict == 'C') == (level == 'C') and int(cost) >= int(fields[2]), 'invalid ranking')
    return dict(grade=level, added=added, count=walls(job, out['body']), spans=int(fields[2]),
                parents=len(out['body']['parents']), reserve=int(reserve)>0, source=source,
                angle=int(fields[4]), volume=int(fields[5]), strict=strict, changed=same == 'false',
                saved=int(cost)-int(fields[2]), candidates=int(size), budget=stop == 'BudgetReached')


def summarize(data, baseline):
    for name in ('plate', 'offset'):
        print(name, data.pop(name))
    print('family A B C miss with-reserve-miss lost more-spans downgraded')
    for family in sorted({k.split('-')[0] for k in data} | {'total'}):
        counter = Counter()
        for name, row in data.items():
            if family not in ('total', name.split('-')[0]):
                continue
            grade = row['grade']
            counter[grade] += 1
            old = baseline[name].get('method', '').split(';')
            if grade == 'miss':
                counter['reserve'] += row['reserve']
                counter['lost'] += bool(old[0])
            elif old[0] in ('A', 'B'):
                counter['more'] += row['spans'] > int(old[2])
                counter['worse'] += grade == 'C'
        print(family, *(counter[k] for k in 'A B C miss reserve lost more worse'.split()))
    ok = [r for r in data.values() if r['grade'] != 'miss']
    print('grades, strict grades, proposal', *(Counter(r[k] for r in ok) for k in ('grade', 'strict', 'source')))
    for k in ('added', 'count', 'parents', 'spans', 'changed', 'saved', 'budget'):
        print(k, sum(r[k] for r in ok))
    print('angle <= 10', sum(r['angle'] <= 10 for r in ok))
    print('trials median among successes', median(r['candidates'] for r in ok))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('p1', type=Path)
    p.add_argument('result', type=Path)
    p.add_argument('--adapter', type=Path, help='build fresh results')
    p.add_argument('--route', default='P2')
    args = p.parse_args()
    jobs = build.corpus()
    if args.adapter:
        args.result.mkdir(exist_ok=False)
    else:
        require({f.stem for f in args.result.glob('*.json')} == jobs.keys(), 'unexpected case set')

    def run(name):
        path = args.result / (name+'.json')
        if args.adapter:
            out = build.probe(args.adapter, args.route, build.section(jobs[name]))
            path.write_text(json.dumps(out, separators=(',', ':')))
        try:
            return audit(jobs[name], json.loads(path.read_bytes()))
        except Exception as exc:
            raise ValueError(f'{name}: {exc}') from exc

    with ThreadPoolExecutor(max_workers=4) as pool:
        data = dict(zip(jobs, pool.map(run, jobs), strict=True))
    summarize(data, {k: json.loads((args.p1/(k+'.json')).read_bytes()) for k in jobs})


if __name__ == '__main__':
    main()
