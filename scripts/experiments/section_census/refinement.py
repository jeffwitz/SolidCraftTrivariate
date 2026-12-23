"""Audit the P1 census. Exact equality of restrictions, not point sampling."""
import argparse
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

if __package__:
    from . import build, measure
else:
    import build
    import measure


def basis(coarse, fine):
    """Return the linear interpolation rows and per-interval subdivisions."""
    a, b = ([Q(*r) for r in x[1:-1]] for x in (coarse, fine))
    if not (a[0] == b[0] and a[-1] == b[-1] and set(a) <= set(b)):
        raise ValueError('not a refinement')
    factors = []
    for x, y in zip(a, a[1:]):
        q = [t for t in b if x <= t < y]
        if len(q) not in (1, 2, 4, 8, 16) or any(t != x+i*(y-x)/len(q) for i, t in enumerate(q)):
            raise ValueError('not uniform dyadic')
        factors.append(len(q))
    rows = []
    for t in b:
        i = min(len(a)-2, bisect_right(a, t)-1)
        f = (t-a[i])/(a[i+1]-a[i])
        rows.append([(j, v) for j, v in [(i, 1-f), (i+1, f)] if v])
    return rows, factors


def parent(a, b, axial):
    if a['id'] != b['id'] or a['degrees'] != b['degrees'] or a['degrees'] != [1, 1, 1]:
        raise ValueError('parent mismatch')
    if a == b and axial == 1:
        return
    rows, factors = zip(*(basis(*k) for k in zip(a['knots'], b['knots'], strict=True)))
    if list(map(len, rows)) != b['shape'] or factors[2] != [axial]:
        raise ValueError('axial count or shape')
    # P0 rejects variable weights on each linear span. The tensor product
    # restriction is trilinear, determined by its eight Euclidean corners.
    _, nv, nz = a['shape']
    for p, (u, v, w) in zip(b['controls'], product(*rows), strict=True):
        value = [0, 0, 0]
        for (i, x), (j, y), (k, z) in product(u, v, w):
            c = a['controls'][(i*nv+j)*nz+k]
            for d in range(3):
                value[d] += c[d]*x*y*z/c[3]
        if any(value[d]*p[3] != p[d] for d in range(3)):
            raise ValueError('restriction not identical')


def check(job, old, new):
    a, b = old['body'], new['body']
    for key in set(a) | set(b):
        if key != 'parents' and a[key] != b[key]:
            raise ValueError(f'changed body field {key}')
    source, result = measure.measure(job, a), measure.measure(job, b)
    level, n0, n1, height, angle, k, peak, count, corners = new['method'].split(';')
    axial, before, after = int(height), int(n0), int(n1)
    for p, r in zip(a['parents'], b['parents'], strict=True):
        parent(p, r, axial)
    spans = {p['id']: (x-1)*(y-1)*(z-1) for p in b['parents'] for x, y, z in [p['shape']]}
    if not (before == source['spans'] and after == result['spans'] and
            result['angle'] == source['angle'] == int(angle) and
            result['volume'] == int(k) <= 50 and max(spans.values()) == spans[peak] == int(count)):
        raise ValueError('inconsistent certificate')
    if int(corners) == 0:
        expected = ('A' if after == before and int(angle) <= 10 else
                    'B' if after <= 4*before and int(angle) <= 20 else 'C')
        if after > 16*before or expected != level:
            raise ValueError('inconsistent grade')
    return level, after != before


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('baseline', type=Path, help='P0 L1 directory')
    cmd.add_argument('output', type=Path, help='new P1 directory')
    cmd.add_argument('--adapter', type=Path, help='generate fresh bodies before audit')
    args = cmd.parse_args()
    jobs = build.corpus()
    if args.adapter:
        args.output.mkdir(exist_ok=False)

    def run(name):
        path = args.output / (name+'.json')
        if args.adapter:
            result = build.probe(args.adapter, 'P1', build.section(jobs[name]))
            path.write_text(json.dumps(result, separators=(',', ':')))
        else:
            result = json.loads(path.read_bytes())
        if 'refusal' in result:
            return result['refusal'].split('(')[0].split()[0], False
        old = json.loads((args.baseline / path.name).read_bytes())
        try:
            return check(jobs[name], old, result)
        except Exception as exc:
            raise ValueError(f'{name}: {exc}') from exc

    with ThreadPoolExecutor(max_workers=4) as pool:
        counts = dict(zip(jobs, pool.map(run, jobs), strict=True))
    for key in ('plate', 'offset'):
        print(key, counts.pop(key))
    print('development (grade or refusal, inserted):', Counter(counts.values()))


if __name__ == '__main__':
    main()
