"""Turn the JSON lines of both solvers into results.csv.

usage: python summarise.py RUNDIR   (RUNDIR holds CASE.iga.jsonl and CASE.aster.jsonl)

Every study fixes some faces and applies forces or pressures. Both methods then underestimate the strain
energy, so the best value is the largest one. The last column compares each energy to the largest one
computed for the same part, whichever solver produced it.
"""
import csv, json, sys
from pathlib import Path
HERE = Path(__file__).parent; RUN = Path(sys.argv[1])
def lines(p): return [json.loads(l) for l in p.read_text().splitlines() if l.startswith('{')]
rows = []
for c in sorted(p.stem for p in (HERE/'cases').glob('*.json')):
    if not (RUN/f'{c}.iga.jsonl').exists() or not (RUN/f'{c}.aster.jsonl').exists(): continue
    data = [d for f in ('iga', 'aster') for d in lines(RUN/f'{c}.{f}.jsonl') if 'method' in d]
    for step in [s['name'] for s in json.loads((HERE/'cases'/f'{c}.json').read_text())['steps']]:
        got = [d for d in data if d.get('step') == step and 'energy' in d]; top = max(d['energy'] for d in got)
        for d in sorted(got, key=lambda d: (d['method'], bool(d.get('graded')), d['unknowns'])):
            grid = d['resolve'].replace('native_', '') if d['method'] == 'IGA' else ('graded' if d['graded'] else 'uniform')
            rows.append([c, step, d['method'], grid, d.get('spacing', d.get('size')), d['unknowns'], f"{d['energy']:.8g}", f"{100*(1-d['energy']/top):.4f}", f"{d['umax']:.6g}", ''])
        for d in data:
            if d.get('step') == step and 'refused' in d: rows.append([c, step, 'IGA', d['resolve'].replace('native_', ''), d['spacing'], '', '', '', '', 'refused: '+d['refused']])
with open(HERE/'results.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['case', 'step', 'method', 'grid', 'size_mm', 'unknowns', 'strain_energy_mJ', 'below_largest_percent', 'max_displacement_mm', 'note']); w.writerows(rows)
print(len(rows), 'rows')
