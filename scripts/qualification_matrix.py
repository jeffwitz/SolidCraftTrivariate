"""Run independent T3 groups on clean runners; require every result in one attempt."""
from __future__ import annotations

import argparse
from collections import Counter
import json
from math import isfinite
import os
from pathlib import Path

import qualification_rust as rust
from qualification_suites import SUITES, qualify
from validation_state import file_hash, repo_root, source_state

# One private checkout per group. Preserve local ordering within each group.
# Published geometry produces the axial reduction used by the cylinder audit.
GROUPS = {
    'rust': ('check-edge-generality', rust.SHARDS[0]),
    'rust-b': (rust.SHARDS[1],),
    'rust-c': (rust.SHARDS[2],),
    'rust-d': (rust.SHARDS[3],),
    'python': ('t3-python', 'check-design-brep'),
    'edges': ('check-embedded-edges',),
    'columns': ('check-column-elasticity',),
    'vertical': ('t3-vertical', 't3-spline'),
    'generality': ('t3-generality',),
    'rational': ('t3-rational', 't3-synchronized'),
    'geometry': ('demo', 'check-published-geometry', 't3-cylinder'),
    'inherited': ('check-crossed-bending', 'check-inherited-corpus'),
    'fields': ('check-local-thb', 'check-continuity-followup', 'check-curved-pocket-fields'),
}


def check_plan():
    hosted = tuple(part for s in SUITES for part in (rust.SHARDS if s == 't3-rust' else (s,)))
    members = [name for group in GROUPS.values() for name in group]
    if len(set(hosted)) != len(hosted) or Counter(members) != Counter(hosted):
        raise ValueError('each suite must run exactly once')
    for group in GROUPS.values():
        if not group or group != tuple(sorted(group, key=hosted.index)):
            raise ValueError('empty or reordered group')
    if not any({'check-published-geometry', 't3-cylinder'} <= set(group) for group in GROUPS.values()):
        raise ValueError('missing shared axial reduction')


def part(group, attempt, base):
    return dict(group=group, suites=list(GROUPS[group]), attempt=attempt, base=base)


def collect(directory, source, attempt, base):
    if source['dirty']:
        raise ValueError('dirty collector')
    check_plan()
    if {p.name for p in directory.iterdir()} != set(GROUPS):
        raise ValueError('unexpected or missing group')
    results = {}
    partition = rust.plans(rust.discover())
    shards = {}
    for group, names in GROUPS.items():
        folder = directory / group
        report = json.loads((folder / 'summary.json').read_text())
        if report['part'] != part(group, attempt, base):
            raise ValueError(f'{group}: wrong attempt, base or plan')
        if (report['status'] != 'part passed' or report['suites'] != list(names)
                or list(report['results']) != list(names)):
            raise ValueError(f'{group}: incomplete or failed')
        for key in ('head_commit', 'git_tree', 'source_tree_sha256', 'cargo_lockfiles', 'dirty'):
            if report['source'][key] != source[key]:
                raise ValueError(f'{group}: source mismatch ({key})')
        for name, result in report['results'].items():
            log = folder / f'{name}.log'
            seconds = result['seconds']
            if (type(result['exit']) is not int or result['exit'] != 0
                    or type(seconds) not in (int, float) or not isfinite(seconds) or seconds < 0
                    or not result['log_sha256'] or file_hash(log) != result['log_sha256']
                    or not log.stat().st_size):
                raise ValueError(f'{name}: failed or invalid evidence')
            if name in rust.SHARDS:
                coverage = rust.verify(partition[name], log)
                shards[name] = dict(result, **coverage)
            else:
                results[name] = result
    results['t3-rust'] = dict(exit=0, seconds=max(s['seconds'] for s in shards.values()),
                              shards=shards)
    return dict(status='pass', source=source, attempt=attempt, base=base,
                suites=list(SUITES), results={name: results[name] for name in SUITES})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['plan', 'run', 'collect'])
    parser.add_argument('group', nargs='?', choices=GROUPS)
    args = parser.parse_args()
    check_plan()
    if args.mode == 'plan':
        print(json.dumps(list(GROUPS)))
        return 0
    root = repo_root()
    source = source_state(root)
    if source['dirty'] or source['head_commit'] != os.environ['GITHUB_SHA']:
        raise ValueError('runner did not check out the requested revision')
    attempt = f"{os.environ['GITHUB_RUN_ID']}-{os.environ['GITHUB_RUN_ATTEMPT']}"
    base = os.environ['EDGE_GENERALITY_BASE']
    directory = root / 'build' / 'matrix'
    if args.mode == 'run':
        if not args.group:
            parser.error('run requires a group')
        return qualify(root, directory / args.group, part=part(args.group, attempt, base))
    report = collect(directory, source, attempt, base)
    (root / 'build' / 'verdict.json').write_text(json.dumps(report, indent=2)+'\n')
    with open(os.environ['GITHUB_STEP_SUMMARY'], 'a', encoding='utf8') as summary:
        print(f"T3: {len(SUITES)} suites on `{source['head_commit']}`\n", file=summary)
        print('| Suite | Seconds |\n| --- | ---: |', file=summary)
        for name, result in report['results'].items():
            print(f"| {name} | {result['seconds']:.1f} |", file=summary)
        for name, result in report['results']['t3-rust']['shards'].items():
            print(f"| {name} ({result['tests']} test targets, {result['examples']} examples) "
                  f"| {result['seconds']:.1f} |", file=summary)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
