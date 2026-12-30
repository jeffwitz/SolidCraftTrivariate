"""Run both solvers on the public cases, one after the other.

usage: python run_all.py FIELDCRAFT_CASE_BINARY OUTDIR [CASE ...]
Use the Python of an environment that holds code-aster and gmsh (both on conda-forge).
"""
import json, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; tool, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(); out.mkdir(parents=True, exist_ok=True)
for c in sys.argv[3:] or sorted(p.stem for p in (HERE/'cases').glob('*.json')):
    case = HERE/'cases'/f'{c}.json'; step = out/f'{c}.step'
    for name, cmd in (('iga', [tool, case, HERE/'histories'/(json.loads(case.read_text())['history']+'.json'), step]), ('aster', [sys.executable, HERE/'code_aster_case.py', case, step, out/'w'])):
        with open(out/f'{c}.{name}.jsonl', 'w') as f: r = subprocess.run([str(x) for x in cmd], stdout=f, stderr=subprocess.STDOUT)
        print(c, name, r.returncode, flush=True)
