"""Independent exact census of through prisms, from the reopened parent nets.

The closed-domain argument and scope are in docs/capabilities/section-census.md.
No sampling, planner flags, regularity metadata or solver decisions are used.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import sys

if __package__:
    from .build import corpus
else:
    from build import corpus


class Unsupported(Exception):
    """The prism proof cannot decide this map."""


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def intervals(p):
    """Read the degree-one tensor directly, not the kernel's extraction."""
    if p['degrees'] != [1, 1, 1]:
        raise Unsupported('not trilinear')
    for n, vec in zip(p['shape'], p['knots'], strict=True):
        knots = [Q(*q) for q in vec]
        if (len(knots) != n+2 or knots[0] != knots[1] or knots[-1] != knots[-2]
                or sorted(set(knots)) != knots[1:-1]):
            raise Unsupported('not clamped with simple internal knots')
    nx, ny, nz = p['shape']
    ctrl = p['controls']
    require(len(ctrl) == nx*ny*nz and min(nx, ny, nz) >= 2, 'invalid control lattice')
    for i, j, k in product(range(nx-1), range(ny-1), range(nz-1)):
        start = (i*ny+j)*nz+k
        offsets = [start, start+ny*nz, start+(ny+1)*nz, start+nz]
        lo, hi = [[ctrl[m+d] for m in offsets] for d in (0, 1)]
        w, z, t = lo[0][3], lo[0][2], hi[0][2]
        require(w > 0, 'nonpositive weight')
        if any(a[2:] != [z, w] or b != [*a[:2], t, w] for a, b in zip(lo, hi)):
            raise Unsupported('not an equal-weight orthogonal extrusion')
        require(t > z, 'nonpositive height')
        yield [a[:2] for a in lo], w, z, t


def chain(residual, poly, low, high, sign):
    """Oriented edge jumps at each layer change, plus area and first moments."""
    sums = [0, 0, 0]
    for (x, y), (u, v) in zip(poly, poly[1:]+poly[:1]):
        require((x, y) != (u, v), 'zero edge')
        if x == u:
            line, a, b = ('v', x), y, v
        else:
            s = Q(v-y, u-x)
            line, a, b = (s, y-s*x), x, u
        for z, delta in [(low, sign), (high, -sign)]:
            residual[z, line, a] += delta
            residual[z, line, b] -= delta
        cross = x*v-y*u
        sums[0] += cross
        sums[1] += (x+u)*cross
        sums[2] += (y+v)*cross
    for i, value in enumerate(sums):
        residual['moment', i] += sign*(high-low)*value
    require(sums[0] > 0, 'expected a strictly positive oriented polygon')


def gram(quad, height):
    zeros = 0
    for i, (x, y) in enumerate(quad):
        r, s = quad[(i+1) % 4]
        t, u = quad[i-1]
        a, b, c, d = r-x, s-y, t-x, u-y
        det = a*d-b*c
        require(det >= 0, 'inverted prism')
        zeros += det == 0
        require(zeros <= 1, 'not an isolated planar corner zero')
        yield a*a+b*b+c*c+d*d, det, abs(a*c+b*d), height*height


def bounds(g, k):
    # Compare eigenvalues (trace +/- sqrt(discriminant))/2 to the axial
    # squared stretch. Check signs before squaring either inequality.
    tr, det, dot, h = g
    kk = k*k
    disc = tr*tr-4*det*det
    angle = (kk-1)*det >= 2*k*dot
    plane = (kk+1)*det >= k*tr
    upper, lower = 2*kk*h-tr, kk*tr-2*h
    volume = (plane and upper >= 0 and lower >= 0 and upper*upper >= disc
              and lower*lower >= kk*kk*disc)
    return angle, plane, volume


def ceilings(data):
    # Tight integer ceilings, including witnesses above the threshold.
    out = [1, 1, 1]
    for g in data:
        for axis, lower in enumerate(out):
            if bounds(g, lower)[axis]:
                continue
            hi = lower*2
            while not bounds(g, hi)[axis]:
                hi *= 2
            while hi-lower > 1:
                mid = (lower+hi)//2
                if bounds(g, mid)[axis]:
                    hi = mid
                else:
                    lower = mid
            out[axis] = hi
    return out


def measure(job, body):
    residual = Counter()
    chain(residual, job['outer']['vertices'], 0, job['height_mm'], -1)
    for hole in job['cuts']:
        require(hole['z_interval_mm'] == [0, job['height_mm']], 'not a through hole')
        chain(residual, hole['vertices'], 0, job['height_mm'], 1)
    data = []
    for parent in body['parents']:
        for quad, w, z, t in intervals(parent):
            data.extend(gram(quad, t-z))
            chain(residual, [(Q(x, w), Q(y, w)) for x, y in quad], Q(z, w), Q(t, w), 1)
    require(data and not any(residual.values()), 'boundary or moment mismatch')
    if any(det == 0 for _, det, _, _ in data):
        return dict(parents=len(body['parents']), spans=len(data)//4, material='pass',
                    regular='boundary-singular', k50='violation', reason='zero at a planar corner')
    angle, plane, volume = ceilings(data)
    return dict(parents=len(body['parents']), spans=len(data)//4, angle=angle,
                plane=plane, volume=volume, material='pass', regular='pass',
                k50='pass' if volume <= 50 else 'violation')


def census(root, routes):
    jobs = corpus()
    rows = []
    for route in routes:
        folder = root / route
        require({f.stem for f in folder.glob('*.json')} == jobs.keys(), 'missing or unexpected case')
        for name, job in jobs.items():
            result = json.loads((folder / (name+'.json')).read_bytes())
            row = dict(case=name, route=route, analysis='deferred')
            if set(result) == {'refusal'} and result['refusal']:
                row.update(reason=result['refusal'], k50='no_body')
            else:
                row['method'] = result['method']
                try:
                    row.update(measure(job, result['body']))
                except Unsupported as exc:
                    row.update(k50='indeterminate', reason=str(exc))
                except ValueError as exc:
                    raise ValueError(f'{route}/{name}: {exc}') from exc
            rows.append(row)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('bodies', type=Path)
    p.add_argument('routes', nargs='*', default=['legacy', 'rings', 'L1', 'poc'])
    args = p.parse_args()
    rows = census(args.bodies, args.routes)
    writer = csv.DictWriter(sys.stdout, delimiter='\t', lineterminator='\n', fieldnames=(
        'case route method parents spans angle plane volume material regular k50 analysis reason'.split()))
    writer.writeheader()
    writer.writerows(rows)


if __name__ == '__main__':
    main()
