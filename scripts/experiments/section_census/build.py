"""Rebuild the V2 development inputs. Never draw or filter a reserved case."""
import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

if __package__:
    from .cases import generated
else:
    from cases import generated

ROOT = Path(__file__).resolve().parents[3]
DIGEST = '4f2e6db6f0a4f6663bd9dc2f7fc86aaf214c9485a5316a1f3d3dfc9294097226'


def corpus():
    jobs = {f'{family}-{i}': job for family, i, job in generated()}
    jobs['plate'] = json.loads((ROOT / 'docs/results/planar-external-review/inputs/two_triangles.recipe.json').read_bytes())
    jobs['offset'] = json.loads((ROOT / 'tests/counterexamples/nearest_wall_ring.recipe.json').read_bytes())
    raw = json.dumps(jobs, sort_keys=True, separators=(',', ':')).encode()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError('development inputs differ from the V2 archive')
    return json.loads(raw)


def section(job):
    """The PoC and legacy route take v1. The native routes need entity IDs."""
    def named(loop):
        edges = [f"{loop['id']}-e{i}" for i in range(len(loop['vertices']))]
        return dict(loop, entity_ids=edges)
    if job['construction'] or job.get('top_shift_mm', [0, 0]) != [0, 0]:
        raise ValueError('only unshifted through sections without authored cuts')
    return dict(family='sketch_layers_v2', base_operation_id='s-op', height_mm=job['height_mm'],
                outer=named(job['outer']), operations=[
                    dict(named(loop), operation_id=loop['id']+'-op', operation='remove')
                    for loop in job['cuts']])


def probe(exe, route, job):
    response = subprocess.run([exe, route], check=True, input=json.dumps(job)+'\n',
                              stdout=subprocess.PIPE, text=True)
    return json.loads(response.stdout)


def experimental(adapter, poc, job):
    # The published PoC stops at the first successful rail class. Failures
    # other than an explicitly empty layout must not count as a search miss.
    for rail in ([], ['--slide'], ['--redistribute']):
        p = subprocess.run([poc, '-', '--native', *rail], input=json.dumps(job),
                           capture_output=True, text=True)
        if p.returncode == 0:
            out = probe(adapter, 'reopen', json.loads(p.stdout))
            out['method'] = rail[0][2:] if rail else 'uniform'
            return out
        if p.returncode != 1 or p.stderr.strip() != 'no complete layout in this search':
            raise RuntimeError(f'PoC failed ({p.returncode}): {p.stderr}')
    return dict(refusal='no complete layout in this search')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--adapter', required=True, type=Path)
    parser.add_argument('--poc', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    jobs = corpus()
    args.output.mkdir(exist_ok=False)

    def run(key):
        name, route = key
        job = jobs[name]
        if route == 'poc':
            out = experimental(args.adapter, args.poc, job)
        else:
            out = probe(args.adapter, route, job if route == 'legacy' else section(job))
        (args.output / route / (name+'.json')).write_text(json.dumps(out, separators=(',', ':')))

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for route in ['legacy', 'L1', 'rings', 'poc']:
            (args.output / route).mkdir()
            list(pool.map(run, [(name, route) for name in jobs]))
            print(route, len(jobs), flush=True)


if __name__ == '__main__':
    main()
