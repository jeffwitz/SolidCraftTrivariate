"""Oriented incidence from raw homogeneous nets. Independent of neighbour tables."""

from collections import defaultdict, Counter
from src.exact.box_bounds import same


def canonical(f):
    p, q, r, s = map(tuple, (f[0, 0], f[0, -1], f[-1, 0], f[-1, -1]))
    a = min(p, q, r, s)
    sg = 1
    assert len({p, q, r, s}) == 4
    if a == r or a == s:
        f = f[::-1]
        sg = -sg
    if a == q or a == s:
        f = f[:, ::-1]
        sg = -sg
    if tuple(f[-1, 0]) > tuple(f[0, -1]):
        f = f.swapaxes(0, 1)
        sg = -sg
    return tuple(map(tuple, (f[0, 0], f[0, -1], f[-1, 0], f[-1, -1]))), f, sg


def kind(tag):
    return tag if isinstance(tag, str) else tag[0]


def faces(cell):
    for axis in range(3):
        for hi in (0, 1):
            yield (axis, hi), cell.net.take(-hi, axis=axis)


class Incidence:
    def __init__(self):
        self.seen = {}
        self.paired = set()
        self.external = {}
        self.pairs = 0
        self.links = defaultdict(set)

    def add(self, c):
        for key, f in faces(c):
            k, a, s = canonical(f)
            s *= (-1) ** key[0] * (2 * key[1] - 1)
            if k in self.paired:
                raise ValueError(("multiple face", c.key, key))
            tag = c.boundary.get(key)
            if tag is not None:
                assert k not in self.seen
                self.external[k] = (c.key, tag, a, s)
                self.paired.add(k)
            elif k in self.seen:
                b, lab, t = self.seen.pop(k)
                if lab == c.key or s == t or not same(a, b):
                    raise ValueError(
                        ("face mismatch", c.key, key, lab, a.shape, b.shape, s, t)
                    )
                self.paired.add(k)
                self.pairs += 1
                self.links[c.key].add(lab)
                self.links[lab].add(c.key)
            else:
                self.seen[k] = (a, c.key, s)

    def close(self):
        assert not self.seen, [
            (k, f.shape, p[0]) for p, (f, k, t) in list(self.seen.items())[:4]
        ]
        used = set()
        todo = [next(iter(self.links))]
        while todo:
            v = todo.pop()
            if v not in used:
                used.add(v)
                todo.extend(self.links[v])
        assert len(used) == len(self.links)
        edges = {}
        paired = set()
        bound = Counter()
        rims = defaultdict(list)
        for key, tag, f, s in self.external.values():
            for h in (f[:, 0], f[-1, :], f[::-1, -1], f[0, ::-1]):
                a, b = tuple(h[0]), tuple(h[-1])
                idx = (a, b) if a < b else (b, a)
                assert idx not in paired
                if b < a:
                    h = h[::-1]
                sg = s if a < b else -s
                if idx in edges:
                    p, t, name = edges.pop(idx)
                    assert t == -sg and same(p[:, None], h[:, None]), (key, tag, name)
                    paired.add(idx)
                    if name != kind(tag):
                        rims[tuple(sorted([name, kind(tag)]))].append(idx)
                else:
                    edges[idx] = (h, sg, kind(tag))
            bound[kind(tag)] += 1
        assert not edges
        return bound, rims
