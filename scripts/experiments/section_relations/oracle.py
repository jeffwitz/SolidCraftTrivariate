"""Independent integer/Fraction enumeration. Does not read the Rust search output."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product


def edges(p):
    return list(zip(p, p[1:] + p[:1]))


def coords(r):
    return [[(12*x, 12*y) for x, y in loop['vertices']] for loop in [r['outer'], *r['cuts']]]


def cross(p, q, r=(0, 0)):
    return (p[0]-r[0])*(q[1]-r[1]) - (p[1]-r[1])*(q[0]-r[0])


def moments(poly):
    return (
        sum(cross(a, b) for a, b in edges(poly)),
        *(sum(cross(a, b)*(a[k]+b[k]) for a, b in edges(poly)) for k in range(2)))


def material(job):
    a, *b = map(moments, coords(job))
    return tuple(x-sum(p[k] for p in b) for k, x in enumerate(a))


def area(poly):
    return sum(cross(a, b) for a, b in edges(poly))


def distance2(p, segment):
    a, b = segment
    if sum((p[i]-a[i])*(b[i]-a[i]) for i in range(2)) <= 0:
        return sum((p[i]-a[i])**2 for i in range(2))
    if sum((p[i]-b[i])*(a[i]-b[i]) for i in range(2)) <= 0:
        return sum((p[i]-b[i])**2 for i in range(2))
    return F(cross(a, b, p)**2, sum((a[i]-b[i])**2 for i in range(2)))


def separated(p, q):
    # Include the Cartesian axes: line normals alone cannot distinguish
    # disjoint collinear subsegments of the same stock edge.
    for x, y in zip(zip(*p), zip(*q)):
        if max(x) < min(y) or max(y) < min(x):
            return True
    for a, b in edges(p) + edges(q):
        x = [cross(a, b, v) for v in p]
        y = [cross(a, b, v) for v in q]
        if max(x) < min(y) or max(y) < min(x):
            return True
    return False


@lru_cache(maxsize=16384)
def ceiling(q, h):
    """Independent Gram PSD and discriminant test, no floating-point comparison."""
    grams = []
    for i, p in enumerate(q):
        x, y = q[i-1], q[(i+1) % 4]
        if cross(y, x, p) <= 0:
            return None
        def dot(a, b):
            return sum((a[k]-p[k])*(b[k]-p[k]) for k in range(2))
        grams.append((dot(x, x), dot(x, y), dot(y, y)))

    def passes(k):
        t, w = k*k, h*h
        for a, b, d in grams:
            if ((a-d)**2 + 4*b*b)*(t+1)**2 > (a+d)**2*(t-1)**2:
                return False
            for u, v, s in ((w*t-a, w*t-d, -b), (t*a-w, t*d-w, t*b)):
                if min(u, v) < 0 or u*v < s*s:
                    return False
        return True
    # 50 is the explicitly pinned experimental comparison, not imported.
    if passes(50):
        return next(k for k in range(1, 51) if passes(k))
    return None


def bridge(cuts, key):
    i, u, j, v = key
    a, b = edges(cuts[i])[u]
    c, d = edges(cuts[j])[v]
    return b, a, d, c


def local(job):
    outer, *cuts = coords(job)
    results = {}
    for i, j in combinations(range(len(cuts)), 2):
        dist = {}
        for (u, a), (v, b) in product(enumerate(edges(cuts[i])), enumerate(edges(cuts[j]))):
            key = i, u, j, v
            dist[key] = min(distance2(x, seg) for seg, other in [(a, b), (b, a)] for x in other)
        for key, gap in dist.items():
            q = bridge(cuts, key)
            if not all(cross(q[m-2], q[m-1], q[m]) > 0 for m in range(4)):
                reason = 'shape'
            elif any(not separated(q, e) for e in edges(outer)):
                reason = 'stock'
            elif any(not separated(q, loop) for k, loop in enumerate(cuts) if k not in (i, j)):
                reason = 'obstacle'
            else:
                reason = 'eligible' if ceiling(q, 12*job['height_mm']) else 'stretch'
            results[key] = reason, gap == min(dist.values()), gap
    return results


def residual(cuts, bars):
    # Oriented chain cancellation, not rewiring hole successors.
    freq = Counter(edge for loop in cuts + bars for edge in edges(loop))
    rest = [item for item in freq if not freq[item[::-1]]]
    cycles = []
    while rest:
        walk = list(rest.pop())
        while walk[0] != walk[-1]:
            u, = [e for e in rest if e[0] == walk[-1]]
            rest.remove(u)
            walk.append(u[1])
        cycles.append(walk[:-1])
    return sorted(cycles, key=area, reverse=True)


@lru_cache(maxsize=64)
def outlines(outer, n):
    def chain(counts):
        return [tuple((a[k]*(m-s)+b[k]*s)//m for k in range(2))
                for (a, b), m in zip(edges(outer), counts) for s in range(m)]
    return [edges(chain(cc)) for cc in product(range(1, 5), repeat=len(outer)) if sum(cc) == n]


def rings(outer, rim, h, bound):
    # All placements independently of any partial prefix decisions.
    n = len(rim)
    inner = edges(rim)*2
    for wall in outlines(tuple(outer), n):
        for start in range(n):
            worst = bound
            for (p, q), (u, v) in zip(wall, inner[start:]):
                k = ceiling((p, q, v, u), h)
                if k is None:
                    break
                worst = max(worst, k)
            else:
                yield worst


def templates(job, status):
    outer, *cuts = coords(job)
    h, n = 12*job['height_mm'], len(cuts)
    possible = [k for k in status if status[k][0] == 'eligible']
    for size in (n-1, n):
        for keys in combinations(possible, size):
            if len({k[::2] for k in keys}) != size:
                continue
            if len({w for k in keys for w in [k[:2], k[2:]]}) != 2*size:
                continue
            # With n <= 4 a simple graph with >= n-1 edges and no isolated
            # vertex must be connected (two separate pairs have only 2 edges).
            if len({p for k in keys for p in k[::2]}) != n:
                continue
            bars = [bridge(cuts, k) for k in keys]
            rim, *middle = residual(cuts, bars)
            if area(rim) <= 0 or len(middle) != size-n+1:
                continue
            if middle:
                q = tuple(reversed(middle[0]))
                if len(q) != 4 or not ceiling(q, h):
                    continue
                bars.append(q)
            yield frozenset(keys), rim, max(ceiling(q, h) for q in bars), len(bars)+len(rim), bool(middle)


def layouts(job, status, rail=None):
    outer = coords(job)[0]
    h = 12*job['height_mm']
    summary = {}
    for graph, rim, bound, size, middle in templates(job, status):
        if rail:
            scores = movable(outer, rim, h, bound, 4 if rail == '--slide' else 10)
        else:
            scores = Counter(rings(outer, rim, h, bound))
        if scores:
            summary[graph] = sum(scores.values()), min(scores), scores[min(scores)], size, middle
    return summary


def movable(outer, rim, h, bound, max_segments):
    # Independent check: enumerate subsets for one *whole* stock edge,
    # then concatenate edge histograms by maximum score.
    n = len(rim)
    stock = edges(outer)
    inner = edges(rim)*2

    @lru_cache(None)
    def histogram(side, start, count):
        p, q = stock[side]
        points = [tuple((a*(12-i)+b*i)//12 for a, b in zip(p, q)) for i in range(13)]
        freq = Counter()
        for subset in combinations(range(2, 11), count-1):
            prev, k = 0, 0
            for t, (a, b) in zip((*subset, 12), inner[start:]):
                c = ceiling((points[prev], points[t], b, a), h)
                if c is None:
                    break
                k, prev = max(c, k), t
            else:
                freq[k] += 1
        return freq

    @lru_cache(None)
    def join(side, start, left):
        if side == len(stock):
            return {bound: 1} if left == 0 else {}
        after = len(stock)-side-1
        freq = Counter()
        for length in range(max(1, left-max_segments*after), min(left-after, max_segments)+1):
            first = histogram(side, start, length)
            if not first:
                continue
            rest = join(side+1, (start+length) % n, left-length)
            for i, a in first.items():
                for j, b in rest.items():
                    freq[max(i, j)] += a*b
        return freq

    total = Counter()
    for start in range(n):
        total.update(join(0, start, n))
    return total
