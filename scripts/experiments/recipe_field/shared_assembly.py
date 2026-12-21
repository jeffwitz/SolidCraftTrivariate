"""Reuse a scatter plan, Lamé-independent quadrature or a complete upper matrix."""

from hashlib import sha256
from struct import pack

import numpy as np

from maps import interpolant, transforms


def update(h, a):
    # Include layout: even equal arrays with different strides need not use the
    # same floating-point reduction order. No normalization or fuzzy matching.
    h.update(repr((a.dtype.str, a.shape, a.strides)).encode())
    h.update(a.tobytes())


def identities(s, xy, q, lame, salt):
    graph = sha256(b"scatter" + salt)
    update(graph, s.free)
    matrix = sha256(b"stiffness" + salt + pack("dd", *lame))
    local = []
    total = 0
    for e, net in enumerate(s.mesh.nets):
        n = 2 ** int(s.levels[e])
        cell = sha256(b"span" + salt + pack("qq", n, q))
        update(cell, net)
        update(cell, interpolant(net))
        for sub, ids, t in transforms(s, e):
            update(graph, ids)
            total += len(ids) * (len(ids) + 1) // 2
            h = cell.copy()
            h.update(pack("qqq", *sub))
            # t contains the *numerical* neighbour fit, not just its support.
            # Keep the independent affine test valid even on a quadrature hit.
            update(h, t)
            update(h, xy[ids])
            local.append(h.digest())
            matrix.update(local[-1])
    matrix.update(graph.digest())
    return graph.digest(), matrix.digest(), local, total


def parts(key, a):
    # Keep large arrays out of single SQLite records. Missing chunks (e.g.
    # after eviction) invalidate the whole entry, not just the missing slice.
    for i in range(0, len(a), 1 << 20):
        yield key + pack("q", i), a[i : i + (1 << 20)]


def restore(store, key, a):
    for k, view in parts(key, a):
        data = store.read(k, view.dtype, len(view))
        if data is None:
            return False
        view[:] = data
    return True


def save(store, key, a):
    for k, view in parts(key, a):
        store.write(k, view)


class Plan:
    def __init__(self, store, s, xy, q, lame):
        from elastic import structure

        self.store = store
        graph, self.matrix, self.local, total = identities(s, xy, q, lame, store.salt)
        self.keys = store.read(graph, np.int64)
        self.stats = dict(
            graph=self.keys is not None,
            scatter=False,
            stiffness=False,
            integrated=0,
            products=0,
            loaded=0,
            traces=0,
        )
        if self.keys is None:
            self.keys = structure(s)
            store.write(graph, self.keys)
        if len(self.keys) > np.iinfo(np.int32).max:
            raise ValueError("LP64 block budget")
        self.data = np.empty((len(self.keys), 3, 3))
        self.volume = self.error = 0.0
        self.scatter_key = b"rows" + graph
        self.offset = 0
        diag = store.read(self.matrix, np.float64, 2)
        if diag is not None and restore(store, self.matrix, self.data.ravel()):
            self.volume, self.error = diag
            self.stats["stiffness"] = True
        else:
            self.data.fill(0)
            self.rows = np.empty(total, np.int32)
            self.stats["scatter"] = restore(store, self.scatter_key, self.rows)

    def indices(self, ids, size):
        from elastic import keys

        k = len(ids) * (len(ids) + 1) // 2
        rows = self.rows[self.offset : self.offset + k]
        if not self.stats["scatter"]:
            rows[:] = np.searchsorted(self.keys, keys(ids, size))
        self.offset += k
        return rows

    def product(self, span, count, integrate):
        key = self.local[span]
        record = self.store.read(key, np.float64, 2 + 9 * count)
        if record is None:
            b, volume, err = integrate()
            self.store.write(key, np.r_[volume, err, b.ravel()])
            self.stats["integrated"] += 1
            return b, volume, err
        self.stats["products"] += 1
        return record[2:].reshape(-1, 3, 3), record[0], record[1]

    def surface(self, span, side, count, integrate):
        key = b"end" + self.local[span] + bytes(side)
        record = self.store.read(key, np.float64, count + 1)
        if record is None:
            weights, area = integrate()
            self.store.write(key, np.r_[area, weights])
            self.stats["loaded"] += 1
            return weights, area
        self.stats["traces"] += 1
        return record[1:], record[0]

    def finish(self, volume, err):
        if not self.stats["stiffness"]:
            if self.offset != len(self.rows):
                raise ValueError("Incomplete scatter")
            if not self.stats["scatter"]:
                save(self.store, self.scatter_key, self.rows)
            save(self.store, self.matrix, self.data.ravel())
            self.store.write(self.matrix, np.array([volume, err]))
        return self.stats
