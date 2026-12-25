"""Split the hosted checked-profile run, never the set of tests inside a target."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import json
import os
from pathlib import Path
import re
import subprocess
import sys

SHARDS = ('t3-rust-a', 't3-rust-b')
# Scheduling hints only. Greedy two-way balance by descending target time on
# 46cdcaef. Cargo metadata, NOT this list, determines what has to run. The
# smaller group by target count also builds the ordinary example binaries.
FIRST = frozenset('''
adaptive_partition analysis_annulus analysis_rails automatic_convex_rings
bb_locality_diagnostic boundary_shell box_cylinder_boolean bracket_edge_edit
bracket_mechanics_session cap_edge_constructor cap_plan_t2 circular_bend_audit cli
coaxial_session concentric_fronts counterbores_audit countersinks crescent
crossed_tool_boolean curved_parent_lip curved_skeleton curved_sketch_layers
edge_request_preflight edge_treatment_curved edge_treatment_curved_repeat embedded_edge_census
embedded_edge_multilayer embedded_edge_preparation embedded_edge_terminations
fieldcraft_nurbs_h1 fixed_sections graph_crossings inherited_continuity interval_bores
local_rim local_thb_job mixed_sweep native_blind_pocket_history nurbs_edge_loops
nurbs_profile_lineage_v2 nurbs_volume oblique_pockets orthogonal_audit orthogonal_crossings
pocket_convergence polygon_lofts regular_sections retile row_session ruled_lofts
ruled_side_stock ruled_sweep_audit s3_stock_rim s43_compact_field s4_cut_fallback
s4_isolation_witness s4_nonstar_ring section_patches section_refinement section_search
sketch_blind_pocket_guided sketch_generic_separators sketch_layers_lineage
sketch_layers_patch_lineage solidcraft_boxes solidcraft_circular_polygon solidcraft_preview
spline_stock_edge_sweep station_operator station_recipes station_shells steinmetz_audit
steinmetz_core t_junction thb_strip three_fillet_vertex three_incident_edges
transverse_circle_contact transverse_curved_rails transverse_profile_history
'''.split())
LOCK = ('--locked', '--offline')
PROFILE = (*LOCK, '--profile', 'checked')
TEST = ('cargo', 'test', *PROFILE, '--no-fail-fast')


@dataclass(frozen=True)
class Plan:
    commands: tuple
    tests: tuple
    examples: tuple


def plan(metadata, shard):
    """Reject unfamiliar Cargo selection rules instead of silently omitting targets."""
    if shard not in SHARDS or len(metadata['packages']) != 1:
        raise ValueError('expected one package and a known Rust shard')
    first = shard == SHARDS[0]
    package, = metadata['packages']
    root = Path(package['manifest_path']).parent
    selectors, tests, docs, examples = [], [], [], []
    for target in package['targets']:
        kind, = target['kind']
        name = target['name']
        if target.get('required-features') or kind not in ('lib', 'bin', 'test', 'example'):
            raise ValueError(f'review Cargo selection for {kind} {name}')
        if kind == 'example':
            if first:
                examples.append(name)
        if target['doctest']:
            if kind != 'lib':
                raise ValueError(f'unexpected doctest target {name}')
            if not first:
                docs.append('Doc-tests ' + name)
        if not target['test'] or first != (kind == 'test' and name in FIRST):
            continue
        selectors.append('--' + kind)
        if kind != 'lib':
            selectors.append(name)
        tests.append(str(Path(target['src_path']).relative_to(root)))
    if not selectors:
        raise ValueError('refuse empty shard: unselected cargo test would repeat all targets')
    commands = [(*TEST, *selectors)]
    if docs:
        commands.append((*TEST, '--doc'))
    if examples:
        commands.append(('cargo', 'build', *PROFILE, '--examples',
                         '--message-format=json-render-diagnostics'))
    return Plan(tuple(commands), tuple(tests + docs), tuple(examples))


def discover():
    return json.loads(subprocess.check_output(
        ['cargo', 'metadata', '--format-version', '1', '--no-deps', *LOCK]))


def run(shard):
    jobs = plan(discover(), shard)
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
