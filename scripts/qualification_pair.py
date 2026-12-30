"""T4 pairs the complete kernel verdict with the fork built on that kernel."""
import json
import os
from pathlib import Path
import subprocess
import sys

from qualification_rust import SHARDS
from qualification_suites import SUITES
from validation_state import file_hash


def pair():
    return dict(kernel=os.environ['GITHUB_SHA'], fieldcraft=os.environ['FIELDCRAFT_SHA'],
                attempt=f"{os.environ['GITHUB_RUN_ID']}-{os.environ['GITHUB_RUN_ATTEMPT']}")


def check_checkout(path, sha):
    def git(*args):
        return subprocess.check_output(['git', *args], cwd=path, text=True).strip()
    if git('rev-parse', 'HEAD') != sha or git('status', '--porcelain'):
        raise ValueError(f'{path}: wrong revision or modified checkout')


def check_dependencies(packages, kernel):
    adapter, = [pkg for pkg in packages if pkg['name'] == 'fieldcraft-iga-step']
    paths = {d['name']: Path(d['path']).resolve() for d in adapter['dependencies'] if d.get('path')}
    for name, root in [('solidcraft-trivariate', kernel),
                       ('column-elasticity', kernel / 'tools/column-elasticity')]:
        if paths.get(name) != root.resolve():
            raise ValueError(f'{name} must use the kernel under test')


def run():
    identity = pair()
    kernel, host = Path('SolidCraftTrivariate'), Path('FieldCraft')

    def check():
        check_checkout(kernel, identity['kernel'])
        check_checkout(host, identity['fieldcraft'])

    check()
    meta = subprocess.check_output(['cargo', 'metadata', '--format-version', '1',
                                    '--no-deps', '--locked'], cwd=host)
    check_dependencies(json.loads(meta)['packages'], kernel)
    # Exercise the original sketch pair directly in the same solver.
    # A test attached only to the dependency is skipped by cargo --workspace.
    subprocess.run(['cargo', 'test', '--locked', '--release', '--target-dir', '../../target',
                    '--test', 'paired_splines'],
                   cwd=kernel / 'tools/column-elasticity', check=True)
    common = ('--locked', '--profile', 'ci')
    # The fork's standalone build helper fetches a previously released kernel.
    # Here Cargo must link its sibling checkout from this very run.
    commands = [
        ('build', *common, '-p', 'fieldcraft', '-p', 'fieldcraft-cli'),
        ('test', *common, '--workspace', '--no-fail-fast'),
        ('test', *common, '-p', 'fieldcraft-engine', '--lib', '--',
         '--ignored', 'iga_native_', 'native_hex_'),
    ]
    for command in commands:
        print('+ cargo', *command, flush=True)
        subprocess.run(['cargo', *command], cwd=host, check=True)
    check()
    print(json.dumps(identity, sort_keys=True))


def collect(verdict, log, identity, base):
    if (verdict['status'] != 'pass' or verdict['source']['dirty']
            or verdict['source']['head_commit'] != identity['kernel']
            or verdict['attempt'] != identity['attempt'] or verdict['base'] != base
            or tuple(verdict['suites']) != SUITES or set(verdict['results']) != set(SUITES)
            or set(verdict['results']['t3-rust']['shards']) != set(SHARDS)
            or any(r['exit'] != 0 for r in verdict['results'].values())):
        raise ValueError('incompatible T3 evidence')
    lines = log.read_text(errors='replace').splitlines()
    if not lines or lines[-1] != json.dumps(identity, sort_keys=True):
        raise ValueError('missing or mismatched FieldCraft completion')
    for family in ('paired_spline_parent_load', 'iga_native_crossing_through_walls',
                   'iga_native_crossing_wall_support', 'iga_native_crossing_blind_floors',
                   'iga_native_oblique_drill', 'iga_native_oblique_pair',
                   'native_hex_'):
        if not any(line.startswith('test ') and family in line and line.endswith(' ... ok')
                   for line in lines):
            raise ValueError(f'no successful {family} test')
    return dict(tier='T4', status='pass', pair=identity, t3=verdict,
                fieldcraft_log_sha256=file_hash(log))


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        run()
    elif sys.argv[1:] == ['collect']:
        report = collect(json.loads(Path('verdict.json').read_text()), Path('fieldcraft.log'),
                         pair(), os.environ['EDGE_GENERALITY_BASE'])
        Path('t4.json').write_text(json.dumps(report, indent=2) + '\n')
        with open(os.environ['GITHUB_STEP_SUMMARY'], 'a') as summary:
            print(f"T4 passed on kernel {pair()['kernel']} and FieldCraft {pair()['fieldcraft']}",
                  file=summary)
    else:
        raise SystemExit('expected run or collect')
