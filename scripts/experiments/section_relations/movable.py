"""Post-hoc sensitivity check. Never overwrite the original census."""
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

import cases
import verify


def main(binary, prior, dest):
    assert __debug__
    dest.mkdir(exist_ok=False)
    counts = defaultdict(Counter)
    for name in ('plate', 'offset'):
        job = json.loads((prior/f'{name}.json').read_bytes())['job']
        for rail in ('--slide', '--redistribute'):
            verify.check(binary, job, dest/(name+rail), rail)
    for family, i, job in cases.generated():
        name = f'{family}-{i}'
        base = json.loads((prior/(name+'.json')).read_bytes())
        assert base['job'] == json.loads(json.dumps(job))
        assert base['data'] == verify.probe(binary, job)
        first = 'uniform'
        stats = base['stats']
        for rail in ('--slide', '--redistribute'):
            if stats['complete']:
                break
            try:
                stats = verify.check(binary, job, dest/(name+rail), rail)
            except Exception:
                print('failed:', name, rail)
                raise
            first = rail[2:] if stats['complete'] else 'none'
        counts[family][first] += 1
        if i % 10 == 9 and family == 'notch':
            print('checked:', (i+1)*len(counts))
    print(dict(counts))
    assert len(counts) == 10 and all(sum(v.values()) == 50 for v in counts.values())
    print('first complete search:', sum(counts.values(), Counter()))
    (dest/'counts.json').write_text(json.dumps(counts, indent=2)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions are required')
    main(*map(Path, sys.argv[1:]))
