"""Exact first-jet condensation on a single exterior face ring."""

from dataclasses import dataclass
from functools import lru_cache

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

from chart import R, axes, x, y, z
from star import cuts
from star_geometry import original
from chain import powers


def face(net, f):
    _, d, h = f
    return tuple(p.compose(axes[d], h) for p in net)


def plane(net):
    *P, W = net
    if not W:
        raise ValueError("zero face weight")
    planes = [
        u - p.exquo(W) for u, p in zip(axes, P) if not p.rem(W) and p.exquo(W).is_ground
    ]
    if len(planes) > 1:
        raise ValueError("collapsed face")
    return planes[0] if planes else None


def verify(net, a, b, o):
    # Parameter orientation is specified from the first side to the second.
    P = face(net[a[0]], a)
    Q = face(net[b[0]], b)
    uv = [u for i, u in enumerate(axes) if i != a[1]]
    st = [u for i, u in enumerate(axes) if i != b[1]]
    uv = [1 - u if o.get(k) else u for u, k in zip(uv, ("flip_first", "flip_second"))]
    if o.get("swap"):
        uv.reverse()
    Q = [q.compose(list(zip(st, uv))) for q in Q]
    if not Q[-1] or any(p * Q[-1] != q * P[-1] for p, q in zip(P[:3], Q[:3])):
        raise ValueError("nonmatching rational face")
    f = plane(P)
    if f is None:
        raise ValueError("expected axial contact")
    return f


@dataclass
class Ring:
    maps: dict
    attachments: list
    joins: list
    ends: list
    internal: set
    pairs: list


def discover(mesh, body, cells, end_faces=()):
    from native_analysis.traction_jump import face_pairs

    keys = {i: key for key, i in mesh.ids.items()}
    pairs = list(face_pairs(body, cells))
    outside = {
        q[0]
        for a, b, _, _ in pairs
        for p, q in ((a, b), (b, a))
        if p[0] in keys and q[0] not in keys
    }
    maps = original(body, cells, {i: i for i in sorted(outside)}, mesh.turn)
    net = {**maps, **{i: mesh.maps[k] for i, k in keys.items()}}
    expected = {
        (mesh.ids[k], *face): u - h
        for k, face, u, h in cuts(mesh.maps, mesh.turn.curve[0][0])
    }
    ring = Ring(maps, [], [], [], set(), [])
    for a, b, o, _ in pairs:
        if a[0] not in outside and b[0] not in outside:
            continue
        p, q = (a, b) if a[0] in outside else (b, a)
        if q[0] not in net:
            boundary = face(maps[p[0]], p)
            ring.ends.append((p[0], plane(boundary), boundary))
            continue
        ring.internal.update([p, q])
        ring.pairs.append((a, b, o))
        f = verify(net, a, b, o)
        if q[0] in keys:
            if expected.pop(q, None) != f:
                raise ValueError("wrong attachment")
            ring.attachments.append((p[0], keys[q[0]], f))
        else:
            ring.joins.append((p[0], q[0], f))
    if expected:
        raise ValueError("incomplete exterior")
    # Isolated inputs can mark artificial truncations on their shell.
    used = {p for a, b, _, _ in pairs for p in (a, b)}
    for p in end_faces:
        i, d, h = p
        if p in used or i not in outside or d not in range(3) or h not in (0, 1):
            raise ValueError("invalid end designation")
        used.add(p)
        boundary = face(maps[i], p)
        ring.ends.append((i, plane(boundary), boundary))
    return ring


@lru_cache(1024)
def planar(p, f):
    u = next(t for t in axes if f.diff(t))
    h = u - f
    return (p.compose(u, h), p.diff(u).compose(u, h))


def curved(p, net):
    # Curved end cuts are polynomial charts in this profile. Use all three
    # physical derivatives, not a directional derivative of the parametrization.
    if net[-1] != 1:
        raise ValueError("non-polynomial end cut")
    return tuple(
        q.compose(list(zip(axes, net[:3]))) for q in (p, *(p.diff(t) for t in axes))
    )


def equations(columns, f, net=None):
    rows = {}
    for i, p in columns:
        if not p:
            continue
        jet = planar(p, f) if f is not None else curved(p, net)
        for k, r in enumerate(jet):
            for m, c in r.items():
                rows.setdefault((k, m), {})[i] = c
    return list(rows.values())


@dataclass
class Extension:
    allowed: dict
    lifts: dict
    free_exterior: int


def extend(ring, columns, degree, *, closed=False, extra=None):
    # Eliminate exterior coefficients FIRST. Pivots among the trailing
    # star variables describe the exact restrictions on the inner space.
    if degree < 2:
        raise ValueError("P2 required")
    polys = [x**i * y**j * z**k for i, j, k in powers(degree)]
    ids = list(ring.maps)
    bases = {}
    flat = []
    for i in ids:
        functions = polys + list((extra or {}).get(i, ()))
        bases[i] = list(enumerate(functions, len(flat)))
        flat.extend((i, p) for p in functions)
    offset = len(flat)
    rows = []
    for i, key, f in ring.attachments:
        rows += equations(
            bases[i] + [(offset + j, -col[key]) for j, col in enumerate(columns)], f
        )
    for i, j, f in ring.joins:
        rows += equations(bases[i] + [(k, -p) for k, p in bases[j]], f)
    if closed:
        for i, f, net in ring.ends:
            rows += equations(bases[i], f, net)
    matrix = DomainMatrix(dict(enumerate(rows)), (len(rows), offset + len(columns)), QQ)
    reduced, pivots = matrix.rref()
    free = [j for j in range(len(columns)) if offset + j not in pivots]
    allowed = {j: {j: QQ.one} for j in free}
    lifts = {j: dict.fromkeys(ids, R.zero) for j in free}
    for (r, c), v in reduced.to_dok().items():
        j = c - offset
        if j not in allowed:
            continue
        p = pivots[r]
        if p >= offset:
            allowed[j][p - offset] = -v
        else:
            i, shape = flat[p]
            lifts[j][i] -= shape * v
    return Extension(allowed, lifts, offset - sum(p < offset for p in pivots))


def audit_lift(ring, col, lift, closed=False):
    # Independent of the coefficient equations and of the choice of pivots.
    for i, key, f in ring.attachments:
        if (lift[i] - col[key]).rem(f**2):
            raise ValueError("star jet")
    for i, j, f in ring.joins:
        if (lift[i] - lift[j]).rem(f**2):
            raise ValueError("ring jet")
    if closed:
        for i, f, net in ring.ends:
            if lift[i].rem(f**2) if f is not None else any(curved(lift[i], net)):
                raise ValueError("nonzero end jet")


def complete(ring, columns, extra, closed):
    s = extend(ring, columns, 4, closed=closed, extra=extra)
    if len(s.allowed) != len(columns):
        raise ValueError("incompatible exterior trace")
    out = []
    for j, col in enumerate(columns):
        # For a common polynomial choose the reproducing lift, rather than
        # discarding the free exterior coefficients in a pivot-dependent way.
        lift = s.lifts[j]
        if not closed and len(set(col.values())) == 1:
            lift = dict.fromkeys(ring.maps, next(iter(col.values())))
        audit_lift(ring, col, lift, closed)
        out.append({**col, **lift})
    return out


def transmit(mesh, ring):
    from star import certify

    # Add a high-degree shape only where its incident jet is nonzero.
    special = {}
    axial = {}
    for i, key, f in ring.attachments:
        for col in mesh.columns:
            p = col[key]
            if p and max(map(sum, p)) > 4 and p.rem(f**2):
                special.setdefault(i, set()).add(p)
        if f.diff(x) and key[0] != "foot":
            axial[i] = [x**k * y**2 * z**2 for k in range(1, 4)]
    outer = complete(ring, mesh.columns, special, False)
    masked = []
    for k in range(4):
        p = x**k * y**2 * z**2
        col = {key: p if key[0] != "foot" else R.zero for key in mesh.maps}
        certify(col, mesh.alpha)
        masked.append(col)
    local = complete(ring, masked, axial, True)
    return outer + local


def outgoing(ring, columns):
    """Rows of the next trace operator, including the curved cuts."""
    rows = []
    for i, f, net in ring.ends:
        rows += equations(enumerate(col[i] for col in columns), f, net)
    return DomainMatrix(dict(enumerate(rows)), (len(rows), len(columns)), QQ)
