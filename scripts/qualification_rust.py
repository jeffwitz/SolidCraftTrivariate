"""Split the hosted checked-profile run, never the set of tests inside a target."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys

SHARDS = ('t3-rust-a', 't3-rust-b', 't3-rust-c', 't3-rust-d')
# Hosted run 52372178162, attempt 1. Costs in hundredths of a second.
# Keep the separate Cargo --examples invocation on one runner.
EXAMPLES_COST = 4756
TARGET_OVERHEAD = 100  # spread even the near-zero tests across linkers
LOCK = ('--locked', '--offline')
PROFILE = (*LOCK, '--profile', 'checked')
TEST = ('cargo', 'test', *PROFILE, '--no-fail-fast')


@dataclass(frozen=True)
class Plan:
    commands: tuple
    tests: tuple
    examples: tuple


def timings():
    with Path(__file__).with_name('qualification_rust_times.csv').open() as f:
        return {r['target']: int(r['centiseconds']) for r in csv.DictReader(f)}


def check_coverage(package, plans):
    """Independently enumerate the unfiltered Cargo invocation on the collector."""
    root = Path(package['manifest_path']).parent
    targets = package['targets']
    tests = [str(Path(t['src_path']).relative_to(root)) for t in targets if t['test']]
    tests.extend('Doc-tests ' + t['name'] for t in targets if t['doctest'])
    examples = [t['name'] for t in targets if t['kind'] == ['example']]
    if set(plans) != set(SHARDS):
        raise ValueError('incomplete Rust partition')
    for expected, actual in (
        (tests, [test for p in plans.values() for test in p.tests]),
        (examples, [name for p in plans.values() for name in p.examples]),
    ):
        if len(set(actual)) != len(actual) or Counter(actual) != Counter(expected):
            raise ValueError('missing or repeated Rust target across shards')


def plans(metadata):
    """Only Cargo supplies the workload. History affects ordering and placement."""
    if len(metadata['packages']) != 1:
        raise ValueError('expected one package')
    package, = metadata['packages']
    root = Path(package['manifest_path']).parent
    weights = timings()
    fallback = sum(weights.values()) // len(weights)
    tasks, docs, examples = [], [], []
    for target in package['targets']:
        kind, = target['kind']
        name = target['name']
        if target.get('required-features') or kind not in ('lib', 'bin', 'test', 'example'):
            raise ValueError(f'review Cargo selection for {kind} {name}')
        if kind == 'example':
            examples.append(name)
        if target['doctest']:
            if kind != 'lib':
                raise ValueError(f'unexpected doctest target {name}')
            docs.append('Doc-tests ' + name)
        if target['test']:
            path = str(Path(target['src_path']).relative_to(root))
            selector = ('--lib',) if kind == 'lib' else ('--' + kind, name)
            tasks.append((weights.get(path, fallback), path, selector))

    # Longest first, stable ties across checkouts and Cargo metadata orders.
    loads = dict.fromkeys(SHARDS, 0)
    if examples:
        loads[SHARDS[0]] = EXAMPLES_COST
    if docs:
        loads[SHARDS[1]] = weights.get('doctests', fallback)
    assigned = {s: [] for s in SHARDS}
    for cost, path, selector in sorted(tasks, key=lambda x: (-x[0], x[1])):
        shard = min(SHARDS, key=lambda s: (loads[s], len(assigned[s]), s))
        assigned[shard].append((path, selector))
        loads[shard] += cost + TARGET_OVERHEAD

    result = {}
    for shard, targets in assigned.items():
        if not targets:
            raise ValueError('refuse empty shard: unselected cargo test would repeat all targets')
        tests = [path for path, _ in targets]
        selectors = [arg for _, selector in targets for arg in selector]
        commands = [(*TEST, *selectors)]
        builds = ()
        if shard == SHARDS[1] and docs:
            commands.append((*TEST, '--doc'))
            tests.extend(docs)
        if shard == SHARDS[0] and examples:
            commands.append(('cargo', 'build', *PROFILE, '--examples',
                             '--message-format=json-render-diagnostics'))
            builds = tuple(sorted(examples))
        result[shard] = Plan(tuple(commands), tuple(tests), builds)
    check_coverage(package, result)
    return result


def discover():
    return json.loads(subprocess.check_output(
        ['cargo', 'metadata', '--format-version', '1', '--no-deps', *LOCK]))


def run(shard):
    jobs = plans(discover())[shard]
    env = dict(os.environ, T3_CHECKED_PROFILE='1', CARGO_TERM_COLOR='never')
    failed = False
    for command in jobs.commands:
        print('+', *command, flush=True)
        if subprocess.run(command, env=env).returncode:
            failed = True  # Retain independent failures, including doctests and examples.
    return int(failed)


def verify(jobs, log):
    """Check actual Cargo launches and unfiltered libtest completions on the collector."""
    starts, finishes, examples = [], [], []
    active = None
    for line in log.read_text().splitlines():
        launch = re.fullmatch(r' +Running (?:unittests )?(.+) \(.+\)', line)
        if launch or line.lstrip().startswith('Doc-tests '):
            active = launch[1] if launch else line.strip()
            starts.append(active)
        # A restart probe can print its own, filtered result. Never count that
        # as completion of the enclosing target.
        if line.startswith('test result: ok.') and '; 0 filtered out;' in line:
            finishes.append(active)
            active = None
        if line.startswith('{"reason":"compiler-artifact"'):
            artifact = json.loads(line)
            if artifact['target']['kind'] == ['example'] and not artifact['profile']['test']:
                examples.append(artifact['target']['name'])
    if Counter(starts) != Counter(jobs.tests) or Counter(finishes) != Counter(jobs.tests):
        raise ValueError('missing, repeated or incomplete Rust test target')
    if Counter(examples) != Counter(jobs.examples):
        raise ValueError('missing or repeated Rust example build')
    return dict(tests=len(starts), examples=len(examples))


if __name__ == '__main__':
    raise SystemExit(run(sys.argv[1]))
