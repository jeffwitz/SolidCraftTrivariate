"""Offline OCCT check of solids actually produced, not of a surrogate."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess

if __package__:
    from . import build
else:
    import build


def moments(job):
    twice = sx = sy = 0
    for idx, loop in enumerate([job['outer'], *job['cuts']]):
        xy = loop['vertices']
        for (x, y), (a, b) in zip(xy, xy[1:]+xy[:1]):
            value = (x*b-y*a)*(-1 if idx else 1)
            twice += value
            sx += (x+a)*value
            sy += (y+b)*value
    height = job['height_mm']
    return Q(twice*height, 2), Q(sx, 3*twice), Q(sy, 3*twice), Q(height, 2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bodies', type=Path)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--export', type=Path, required=True)
    parser.add_argument('--reader', type=Path, required=True)
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=False)
    jobs = build.corpus()
    selected = []
    for family in sorted({s.split('-')[0] for s in jobs if '-' in s}):
        candidates = [s for s in jobs if s.startswith(family+'-')]
        ok = [s for s in sorted(candidates, key=lambda x: int(x.split('-')[1]))
              if 'body' in json.loads((args.bodies/(s+'.json')).read_bytes())]
        if len(ok) < 2:
            raise ValueError(f'not enough successful bodies in {family}')
        selected.extend([ok[0], ok[-1]])
    selected.extend(s for s in ('plate', 'offset') if 'body' in json.loads((args.bodies/(s+'.json')).read_bytes()))
    for name in selected:
        filepath = args.folder/(name+'.step')
        with filepath.open('xb') as f:
            subprocess.run([args.export, args.bodies/(name+'.json')], stdout=f, check=True)
        line = subprocess.check_output([args.reader, filepath], text=True).splitlines()[-1]
        got = tuple(map(float, line.split()))
        expect = list(map(float, moments(jobs[name])))
        errors = [abs(a-b) for a, b in zip(got, expect, strict=True)]
        print(name, *errors, flush=True)
        # Same readback envelope as tests/references/stations/oracle.rs.
        if not all(e <= 2e-7*max(1., abs(b)) for e, b in zip(errors, expect)):
            raise ValueError(f'{name} OCCT {got} vs {expect}')


if __name__ == '__main__':
    main()
