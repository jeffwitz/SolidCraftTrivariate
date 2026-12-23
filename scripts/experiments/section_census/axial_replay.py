"""Development oracle: lock the certified cuts and knots, then raise height by 1 mm.

The input directory is the full independently audited P3 development census.
No edited reference is produced by a new layout or refinement search.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import json
from pathlib import Path

if __package__:
    from . import build, measure, search
    from .measure import require
else:
    import build
    import measure
    import search
    from measure import require


def raised(job, body):
    """Apply diag(1,1,(h+1)/h,1) directly to every homogeneous control."""
    job, body = deepcopy(job), deepcopy(body)
    h = job['height_mm']
    job['height_mm'] = h + 1
    for hole in job['cuts']:
        require(hole['z_interval_mm'] == [0, h], 'not a through hole')
        hole['z_interval_mm'][1] += 1
    for p in body['parents']:
        p['controls'] = [[x*h, y*h, z*(h+1), w*h] for x, y, z, w in p['controls']]
    return job, body


def canonical(body):
    """Ignore one positive projective gauge per parent, never one per point."""
    from fractions import Fraction
    data = deepcopy(body)
    for p in data['parents']:
        w = p['controls'][0][3]
        require(w > 0, 'nonpositive weight')
        p['controls'] = [[Fraction(x, w) for x in c] for c in p['controls']]
    return data


def first_failure(expected):
    """Find the first actual violating tensor span, independently of Rust."""
    for parent in expected['parents']:
        for span, (quad, _, z, top) in enumerate(measure.intervals(parent)):
            if any(not measure.bounds(g, 50)[2] for g in measure.gram(quad, top-z)):
                return {'refusal': f"edit: volume condition at {parent['id']} span {span}"}
    raise ValueError('no retained-grid violation')


def check(job, old, output):
    search.audit(job, old)
    new, expected = raised(job, old['body'])
    proof = measure.measure(new, expected)
    if proof['volume'] > 50:
        require(output == first_failure(expected), 'wrong retained-grid refusal or location')
        return 'refusal', 0
    require(output.get('initial') == old['body'], 'unexpected starting layout')
    require(canonical(expected) == canonical(output['body']), 'modified partition or identity')
    fields = old['method'].split(';')
    source, level, after, axial, angle, volume = output['method'].split(';')
    require((source, level, axial) == (fields[9], fields[0], fields[3]), 'changed realization')
    require((int(after), int(angle), int(volume)) ==
            (proof['spans'], proof['angle'], proof['volume']), 'edited certificate mismatch')
    require(measure.measure(new, output['body']) == proof, 'unexpected material or chart')
    return level, search.walls(new, output['body'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('base', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--adapter', type=Path, help='build fresh results')
    p.add_argument('--jobs', type=int, default=3)
    args = p.parse_args()
    corpus = build.corpus()
    require({x.stem for x in args.base.glob('*.json')} == set(corpus), 'base set mismatch')
    if args.adapter:
        args.out.mkdir(exist_ok=False)
    else:
        require({x.stem for x in args.out.glob('*.json')} == set(corpus), 'edit set mismatch')

    def run(name):
        job = corpus[name]
        path = args.out / (name+'.json')
        old = json.loads((args.base / path.name).read_bytes())
        try:
            if args.adapter:
                new, _ = raised(job, old['body'])
                data = build.probe(args.adapter, 'P4-height',
                                   dict(old=build.section(job), new=build.section(new)))
                path.write_text(json.dumps(data, separators=(',', ':')))
            return check(job, old, json.loads(path.read_bytes()))
        except Exception as exc:
            raise ValueError(f'{name}: {exc}') from exc

    counts = Counter()
    walls = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for i, (name, (grade, n)) in enumerate(zip(corpus, pool.map(run, corpus), strict=True), 1):
            if name in ('plate', 'offset') or grade == 'refusal':
                print(name, grade, n, flush=True)
            if name not in ('plate', 'offset'):
                counts[grade] += 1
                walls += n
            if i % 50 == 0:
                print(i, 'cases', counts, flush=True)
    print(len(corpus), 'checked; development only:', counts, walls, 'wall pieces')


if __name__ == '__main__':
    main()
