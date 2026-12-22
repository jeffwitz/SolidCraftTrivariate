#!/usr/bin/env python3
"""Engineering parity, not a coverage study. Compare two built Rust CLIs."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def cases(refs):
    for stem in ('circular_polygon', 'counterbores', 'interval_bores'):
        for i, record in enumerate(json.loads((refs / f'{stem}_corpus.json').read_text())):
            recipe = record['recipe']
            yield f'{stem}/{i}', recipe
            if stem == 'counterbores':
                # Same historical dimensions through the tapered constructor.
                value = json.dumps(recipe).replace('polygon_counterbores_v1', 'polygon_countersinks_v1')
                yield f'countersinks/{i}', json.loads(value.replace('counterbore_radius_mm', 'countersink_radius_mm'))
    for n in range(6):
        yield f'sector/{n}', dict(family='rational_sector_prism_v1', half_angle_tangent=[n, 1],
                                 radii_mm=[5, 14], height_mm=10)
    yield 'oblique', json.loads((refs / 'oblique_blind_pockets.recipe.json').read_text())


def build(cli, source, out):
    sentinel = b'previous output\n'
    out.write_bytes(sentinel)
    process = subprocess.run([cli, 'build', source, out], capture_output=True, timeout=180, check=False)
    data = out.read_bytes()
    if process.returncode not in (0, 1):
        raise RuntimeError(f'{cli}: unexpected exit {process.returncode}')
    if process.returncode == 0:
        json.loads(data)
    elif data != sentinel:
        raise RuntimeError(f'{cli}: non-atomic refusal')
    return process.returncode, process.stdout, process.stderr, data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('before', type=Path)
    parser.add_argument('after', type=Path)
    args = parser.parse_args()
    refs = Path(__file__).resolve().parents[3] / 'tests/references'
    totals = [0, 0]
    with tempfile.TemporaryDirectory() as work:
        source, out = Path(work) / 'recipe.json', Path(work) / 'model.json'
        for case, recipe in cases(refs):
            source.write_text(json.dumps(recipe, separators=(',', ':')))
            before = build(args.before.resolve(), source, out)
            after = build(args.after.resolve(), source, out)
            for field, a, b in zip(('status', 'stdout', 'stderr', 'model'), before, after):
                if a != b:
                    raise RuntimeError(f'{case}: changed {field}')
            totals[before[0]] += 1
    if totals != [69, 46]:
        raise RuntimeError(f'Unexpected historical constructor decisions: {totals}')
    print(f'{totals[0]} byte-identical models, {totals[1]} unchanged atomic refusals; reports and streams match')


if __name__ == '__main__':
    main()
