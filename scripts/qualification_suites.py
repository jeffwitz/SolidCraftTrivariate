"""One clean revision, independent suite verdicts, a single all-or-nothing T3."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import time

from qualification_rust import SHARDS
from validation_state import file_hash, repo_root, source_state

# Start with routine failures. Keep dependent campaigns together.
# Direct callers of check-cylinder-iga still run its axial prerequisite.
# Here it is included once, via check-published-geometry, as before.
SUITES = (
    'check-edge-generality', 't3-rust', 't3-python',
    't3-vertical', 't3-spline', 't3-generality', 't3-rational', 't3-synchronized',
    'demo', 'check-design-brep',
    'check-embedded-edges', 'check-column-elasticity', 'check-published-geometry', 't3-cylinder',
    'check-crossed-bending', 'check-inherited-corpus', 'check-local-thb',
    'check-continuity-followup', 'check-curved-pocket-fields',
)


def command(suite: str) -> list[str]:
    if suite in SHARDS:
        return [sys.executable, 'scripts/qualification_rust.py', suite]
    return ['make', '--no-print-directory', '-j1', suite]


def execute(root: Path, folder: Path, suite: str) -> int:
    with (folder / f'{suite}.log').open('x', encoding='utf-8') as log:
        with subprocess.Popen(command(suite), cwd=root, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, errors='replace') as p:
            for line in p.stdout:
                log.write(line)
                log.flush()
                print(line, end='', flush=True)
            return p.wait()


def qualify(root: Path, folder: Path, *, part=None) -> int:
    # Only the complete local invocation or the matrix collector can pass T3.
    suites = SUITES if part is None else part['suites']
    start = source_state(root)
    if start['dirty']:
        print('T3 requires a clean checkout', file=sys.stderr)
        return 2
    folder.mkdir(parents=True, exist_ok=False)
    print(f"T3 {start['head_commit']} at {folder}", flush=True)
    results = {}
    verdict = dict(source=start, suites=suites, results=results, status='incomplete')
    if part is not None:
        verdict['part'] = part

    def record():
        temp = folder / 'summary.tmp'
        temp.write_text(json.dumps(verdict, indent=2)+'\n')
        temp.replace(folder / 'summary.json')

    record()
    for name in suites:
        print(f'\n[T3 start] {name}', flush=True)
        begin = time.monotonic()
        code = execute(root, folder, name)
        results[name] = dict(exit=code, seconds=time.monotonic()-begin,
                             log_sha256=file_hash(folder / f'{name}.log'))
        print(f'[T3 exit {code}] {name}', flush=True)
        if source_state(root) != start:
            verdict['status'] = 'source changed'
            record()
            print('Source changed during qualification', file=sys.stderr)
            return 2
        record()
    failed = [name for name, result in results.items() if result['exit'] != 0]
    complete = tuple(results) == tuple(suites) and bool(results)
    passed = complete and not failed
    verdict['status'] = ('part passed' if part else 'pass') if passed else 'fail'
    record()
    print(f"[T3 {verdict['status']}] {len(results)} suites, failed: {failed}; {folder}")
    return 0 if passed else 1


if __name__ == '__main__':
    root = repo_root()
    sys.exit(qualify(root, root / 'build' / 't3' / str(time.time_ns())))
