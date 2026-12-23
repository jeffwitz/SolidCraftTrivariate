"""Check the P3 development set under an oblique integer similarity.

The full diagnostic is deliberately stricter than invariance of a selected
body. An altered number of admissible alternatives fails it even if both
winning nets, the grade and all their metadata agree.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

if __package__:
    from . import build, cases, search
    from .measure import require
else:
    import build
    import cases
    import search
    from measure import require


MOTION = 3, 4, -71, 29
FIELDS = ('level', 'before', 'after', 'axial', 'angle', 'volume', 'peak', 'peak_spans',
          'design', 'source', 'variant', 'trials', 'accepted', 'stop', 'strict_level',
          'strict_spans', 'first_spans', 'reserves', 'same_choice')


def same_net(base, moved):
    """Prove equality up to one homogeneous scale per complete parent."""
    def without(d, field):
        return {k: v for k, v in d.items() if k != field}

    if without(base, 'parents') != without(moved, 'parents'):
        return False
    if len(base['parents']) != len(moved['parents']):
        return False
    for left, right in zip(base['parents'], moved['parents']):
        if without(left, 'controls') != without(right, 'controls'):
            return False
        a, b = left['controls'], right['controls']
        if not a or len(a) != len(b):
            return False
        scale, unit = b[0][3], a[0][3]
        if scale <= 0 or unit <= 0:
            return False
        for (x, y, z, w), ctrl in zip(a, b):
            expected = (3*x-4*y-71*w, 4*x+3*y+29*w, 5*z, w)
            if [v*scale for v in expected] != [v*unit for v in ctrl]:
                return False
    return True


def changes(old, new):
    if 'refusal' in old or 'refusal' in new:
        return [] if old == new else ['refusal']
    differences = [k for k in ('initial', 'body') if not same_net(old[k], new[k])]
    for key, a, b in zip(FIELDS, old['method'].split(';'), new['method'].split(';'), strict=True):
        if a != b:
            differences.append(key)
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base', type=Path)
    parser.add_argument('moved', type=Path)
    parser.add_argument('--adapter', type=Path, help='build the transformed inputs in a new directory')
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    corpus = build.corpus()
    for path in (args.base, args.moved):
        if path == args.moved and args.adapter:
            path.mkdir(exist_ok=False)
        else:
            require({p.stem for p in path.glob('*.json')} == corpus.keys(), 'case set mismatch')

    def compare(name):
        moved = cases.transform(corpus[name], *MOTION)
        path = args.moved / (name+'.json')
        if args.adapter:
            out = build.probe(args.adapter, 'P3', build.section(moved))
            with path.open('x') as out_file:
                json.dump(out, out_file, separators=(',', ':'))
        old = json.loads((args.base / path.name).read_bytes())
        new = json.loads(path.read_bytes())
        search.audit(corpus[name], old)
        search.audit(moved, new)
        return changes(old, new), 'body' in old and 'body' in new

    counts = Counter()
    failures = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for name, (diff, bodies) in zip(corpus, pool.map(compare, corpus), strict=True):
            if diff:
                print(name, *diff, flush=True)
                counts.update(diff)
                failures += 1
            if bodies and 'initial' not in diff and 'body' not in diff:
                counts['both networks exact'] += 1
            if not bodies and not diff:
                counts['same refusal'] += 1
    print(len(corpus), 'inputs,', failures, 'differences:', counts)
    return bool(failures)


if __name__ == '__main__':
    sys.exit(main())
