"""Independent P3 oracle: direct products by unordered loop pair (no reserved inputs)."""
import argparse
from collections import Counter
from itertools import combinations, product
from pathlib import Path

if __package__:
    from . import build
    from .measure import require
else:
    import build
    from measure import require


def edges(p):
    return list(zip(p, p[1:]+p[:1]))


def det(a, b, p):
    return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])


def strict(p):
    return all(det(a, b, c) > 0 for (a, b), c in zip(edges(p), p[2:]+p[:2]))


def separated(p, q, *, touching):
    # Separating axis test, not clipping and integration. Both loops convex CCW.
    for a, b in ((p, q), (q, p)):
        for start, end in edges(a):
            high = max(det(start, end, corner) for corner in b)
            if high < 0 or (touching and high == 0):
                return True
    return False


def stock_hit(quad, a, b):
    # A segment against a convex quad. Its normal and the quad side
    # normals exhaust the separating axes, including a concave outline.
    side = [det(a, b, x) for x in quad]
    return (min(side) <= 0 <= max(side) and
            all(max(det(i, j, a), det(i, j, b)) >= 0 for i, j in edges(quad)))


def normalized(loop):
    p = loop['vertices']
    walls = [loop['id']+f'-e{i}' for i in range(len(p))]
    if sum(det((0, 0), a, b) for a, b in edges(p)) < 0:
        p = [p[0], *p[:0:-1]]
        walls.reverse()
    require(strict(p), 'oracle requires convex cuts')
    return p, list(zip(walls, edges(p)))


def inventory(job):
    holes = [normalized(c) for c in job['cuts']]
    require(len(holes) <= 4, 'comparison class')
    outline = edges(job['outer']['vertices'])
    by_pair, quads = [], {}
    for i, j in combinations(range(len(holes)), 2):
        options = [None]
        for (u, (a, b)), (v, (c, d)) in product(holes[i][1], holes[j][1]):
            q = [b, a, d, c]
            if not strict(q) or any(stock_hit(q, x, y) for x, y in outline):
                continue
            if not all(separated(q, p, touching=False) for l, (p, _) in enumerate(holes)
                       if l not in (i, j)):
                continue
            options.append((u, v))
            quads[u, v] = q
        by_pair.append(options)
    results = set()
    for subset in product(*by_pair):
        chosen = tuple(sorted(link for link in subset if link))
        if not chosen or len({w for row in chosen for w in row}) != 2*len(chosen):
            continue
        if all(separated(quads[x], quads[y], touching=True) for x, y in combinations(chosen, 2)):
            results.add(chosen)
    return results


def check(expected, observed):
    require(not observed['limited'], 'unexpected truncation')
    actual = [tuple(sorted(map(tuple, row))) for row in observed['sets']]
    require(len(actual) == len(set(actual)), 'duplicate combination')
    require(set(actual) == expected, 'wrong pair or missing combination')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('adapter', type=Path)
    args = parser.parse_args()
    counts = Counter()
    high = 0
    jobs = build.corpus()
    for name, job in jobs.items():
        plans = inventory(job)
        try:
            check(plans, build.probe(args.adapter, 'bridge-sets', build.section(job)))
        except Exception as exc:
            raise ValueError(f'{name}: {exc}') from exc
        if name in ('plate', 'offset'):
            print(name, sorted(plans))
        else:
            counts.update(map(len, plans))
            high = max(high, len(plans))
    print(len(jobs), 'rechecked, development counts by number of links', counts,
          'maximum subsets', high)


if __name__ == '__main__':
    main()
