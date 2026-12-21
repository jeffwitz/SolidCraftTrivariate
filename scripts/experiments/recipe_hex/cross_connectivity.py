"""Coordinate-free witnesses for fixed-axis hexahedral incidence and layer edits."""

from collections import Counter, defaultdict
from dataclasses import replace
from operator import eq

import networkx as nx

from cross_incidence import BITS, IDENTITY, inverse
from profiles import require


def parents(cells):
    """One directed edge per contact, with sets of gluing types, not areas."""
    graph = nx.DiGraph()
    for n in {c.parent for c in cells.values()}:
        graph.add_node(n, skin=set())
    for c in cells.values():
        for face, link in enumerate(c.links):
            if link is None:
                graph.nodes[c.parent]["skin"].add((face, c.skin[face]))
            else:
                i, f, p = link
                pair = c.parent, cells[i].parent
                if pair[0] != pair[1]:
                    if not graph.has_edge(*pair):
                        graph.add_edge(*pair, glue=set())
                    graph.edges[pair]["glue"].add((face, f, p))
    return graph


def coarse(a, b):
    g, h = parents(a), parents(b)
    labelled = nx.is_isomorphic(g, h, node_match=eq, edge_match=eq)
    oriented = labelled or nx.is_isomorphic(g, h, edge_match=eq)
    return dict(
        adjacency=oriented or nx.is_isomorphic(g, h), oriented=oriented, owners=labelled
    )


def signature(cell):
    return cell.kind, tuple(None if t is None else t[1:] for t in cell.links)


def propagate(a, b, seed, target):
    """Fixed side labels force every neighbour. Check all cycles and injectivity."""
    mapping = {seed: target}
    image = {target}
    queue = [seed]
    while queue:
        i = queue.pop()
        x, y = a[i], b[mapping[i]]
        if signature(x) != signature(y):
            return None
        for left, right in zip(x.links, y.links, strict=True):
            if left is None:
                continue
            u, v = left[0], right[0]
            if u in mapping:
                if mapping[u] != v:
                    return None
            elif v in image:
                return None
            else:
                mapping[u] = v
                image.add(v)
                queue.append(u)
    require(len(mapping) == len(a) == len(b), "expected connected complexes")
    return mapping


def matches(a, b):
    if len(a) != len(b):
        return
    counts = Counter(map(signature, a.values()))
    if counts != Counter(map(signature, b.values())):
        return
    # An exhaustive but usually tiny candidate set, even for thousands of cells.
    rare = min(counts, key=counts.get)
    seed = next(i for i, c in a.items() if signature(c) == rare)
    for j, c in b.items():
        if signature(c) == rare:
            witness = propagate(a, b, seed, j)
            if witness is not None:
                yield witness


def mismatches(a, b, witness):
    """Measure attributes ONLY after the oriented bijection is known."""
    pairs = set()
    changes = Counter()
    for i, j in witness.items():
        x, y = a[i], b[j]
        pairs.add((x.parent, y.parent))
        for name in ("kind", "degree", "weights", "constructor", "sweep"):
            if getattr(x, name) != getattr(y, name):
                changes[name] += 1
        for u, v in zip(x.skin, y.skin, strict=True):
            if u != v:
                changes["owners"] += 1
                if u is None or v is None or u[0] != v[0]:
                    changes["support"] += 1
    if not (len(pairs) == len({i for i, _ in pairs}) == len({j for _, j in pairs})):
        changes["parent_partition"] = 1
    return dict(changes)


def runs(mapping):
    """Store the checked permutation, never use replay order to infer one."""
    result = []
    for i, j in sorted(mapping.items()):
        if result:
            x, y, n = result[-1]
            if i == x + n and j == y + n:
                result[-1][2] += 1
                continue
        result.append([i, j, 1])
    return result


def witnesses(a, b):
    result = []
    for mapping in matches(a, b):
        changes = mismatches(a, b, mapping)
        rows, cols = sheets(a), sheets(b)
        indexes = dict(zip(rows, cols))
        if len(rows) != len(cols) or any(
            indexes.get(a[i].sheet) != b[j].sheet for i, j in mapping.items()
        ):
            changes["sheet_order"] = 1
        pairs = {(a[i].parent, b[j].parent) for i, j in mapping.items()}
        result.append(
            dict(
                changes=changes,
                cell_runs=runs(mapping),
                parent_runs=None
                if "parent_partition" in changes
                else runs(dict(pairs)),
            )
        )
    return result


def transverse(cells, inside):
    """A whole product layer: each lateral face stays in it or is exterior.

    Transport the longitudinal bit across every glued quadrangle. Rim strips
    need not use the same local sweep axis as the core.
    """

    def bit(axis, side):
        return [d for d in range(3) if d != side // 2].index(axis)

    for i in inside:
        c = cells[i]
        if c.sweep is None:
            return False
        for side, t in enumerate(c.links):
            if side // 2 == c.sweep:
                if t is None or t[0] in inside:
                    return False
            elif t is not None:
                j, f, p = t
                if j not in inside or cells[j].sweep in (None, f // 2):
                    return False
                u, v = bit(c.sweep, side), bit(cells[j].sweep, f)
                if any(BITS[k][u] != BITS[p[k]][v] for k in IDENTITY):
                    return False
    return True


def splice(cells, inside):
    """A discrete quotient, not a NURBS knot removal or an edit to the solid."""
    if not transverse(cells, inside):
        return None
    changed = {}
    for i in inside:
        c = cells[i]
        for side in (2 * c.sweep, 2 * c.sweep + 1):
            j, f, p = c.links[side]
            k, g, q = c.links[side ^ 1]
            if j == k:
                return None
            row = changed.setdefault(j, list(cells[j].links))
            row[f] = (k, g, tuple(q[t] for t in inverse(p)))
    out = {i: c for i, c in cells.items() if i not in inside}
    out.update({i: replace(out[i], links=tuple(row)) for i, row in changed.items()})
    return out


def twin(cells, inside, end):
    """Stronger test: does an entire adjacent sheet copy this one, side by side?"""
    lift = {}
    for i in inside:
        x = cells[i]
        u = 2 * x.sweep + end
        j, side, p = x.links[u]
        if side != u ^ 1 or p != IDENTITY or x.sweep != cells[j].sweep:
            return None
        lift[i] = j
    target = cells[next(iter(lift.values()))].sheet
    if (
        target is None
        or sheets(cells)[target] != set(lift.values())
        or len(lift) != len(set(lift.values()))
    ):
        return None
    for i, j in lift.items():
        x, y = cells[i], cells[j]
        for f, t in enumerate(x.links):
            if f // 2 == x.sweep:
                continue
            if y.links[f] != (None if t is None else (lift[t[0]], *t[1:])):
                return None
    changes = mismatches(cells, cells, lift)
    if any(cells[i].parent != cells[j].parent for i, j in lift.items()):
        changes["different_parents"] = 1
    return dict(sheet=target, changes=changes)


def sheets(cells):
    rows = defaultdict(set)
    for i, c in cells.items():
        if c.sheet is not None:
            rows[c.sheet].add(i)
    return dict(sorted(rows.items()))


def compare(a, b):
    out = dict(parents=coarse(a, b), fine=witnesses(a, b))
    if len(a) == len(b):
        return out
    larger, smaller = (a, b) if len(a) > len(b) else (b, a)
    out.update(contract="first" if larger is a else "second", sheets={})
    out["candidates"] = []
    merges = set()
    for n, ids in sheets(larger).items():
        if len(larger) - len(ids) != len(smaller):
            continue
        out["candidates"].append(n)
        reduced = splice(larger, ids)
        if not reduced:
            continue
        lifts = witnesses(reduced, smaller)
        if lifts:
            twins = [twin(larger, ids, end) for end in (0, 1)]
            if any(not match["changes"] for match in lifts):
                for t in twins:
                    if t and not t["changes"]:
                        merges.add(tuple(sorted((n, t["sheet"]))))
            boundary = sum(
                t is not None and t[0] in ids for i in reduced for t in larger[i].links
            )
            require(boundary == 2 * len(ids), "not two ports per removed cell")
            out["sheets"][n] = dict(
                witnesses=lifts,
                twins=twins,
                parents=len({larger[i].parent for i in ids}),
                spliced=boundary // 2,
                constructors=Counter(larger[i].constructor[0] for i in ids),
            )
    out["same_parent_merges"] = sorted(merges)
    return out


def inventory(cells):
    skin = Counter(t[0] for c in cells.values() for t in c.skin if t is not None)
    inner = sum(
        v is not None and cells[v[0]].parent != c.parent
        for c in cells.values()
        for v in c.links
    )
    graph = parents(cells)
    return dict(
        parents=len(graph),
        neighbours=graph.number_of_edges() // 2,
        interparent=inner // 2,
        elements=Counter(c.kind for c in cells.values()),
        weights=Counter(c.weights for c in cells.values()),
        degrees=Counter("x".join(map(str, c.degree)) for c in cells.values()),
        pairs=(6 * len(cells) - skin.total()) // 2,
        skin=skin,
        sheets=[len(ids) for ids in sheets(cells).values()],
    )


def report(records):
    original, a = next(records)
    out = dict(original=original, inventory=inventory(a), edits=[])
    for sha, b in records:
        out["edits"].append(dict(revision=sha, inventory=inventory(b), **compare(a, b)))
    return out


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path
    from cross_incidence import read

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "native",
        type=Path,
        nargs="+",
        help="audited reference then edited native sidecars",
    )
    args = parser.parse_args()
    print(json.dumps(report(map(read, args.native)), sort_keys=True, indent=2))
