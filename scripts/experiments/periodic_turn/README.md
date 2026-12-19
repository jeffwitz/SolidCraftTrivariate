# Periodic turn THB — claim reproduction

[Report and freezes](../../../docs/results/periodic-turn-thb.md). Experimental
Python only. Use the [prior wall setup](../fitted_wall_thb/README.md) with
`R`, `H` and `PYTHONPATH` as there (including the full-jet paths and
`tests/references`). Use its NumPy/SciPy environment with SymPy and Matplotlib.
No prior displacement or prior solves needed for the ellipse. For the native
check only, `T/feature.json` is the retiled output of the full-jet preparation
and the repository includes the prior station archive. Use a fresh directory.

```bash
set -eu
export I=$R/scripts/experiments/periodic_turn MPLBACKEND=Agg
export PYTHONPATH=$I:$PYTHONPATH
cd "$(mktemp -d)"
python3 "$I/test_ring.py"
python3 "$I/test_native.py"
python3 "$I/experiment.py" 1 2 4
python3 "$I/experiment.py" 8
python3 "$I/matched.py" 1 2 4 8 6
python3 "$I/native_turn.py" "$T/feature.json" >native.json
python3 "$I/native_turn.py" "$T/feature.json" --extend >extended.json
python3 "$I/figures.py" "$T/feature.json"
```

The JSON `gates` are the scores, not the process exit code. The figure
script may also be run in a copy of the archived results folder. Plot arrays
store raw hoop stresses at the 4096 wall angles (uniform chart parameter,
not uniform arc length). Minor-axis gaps mean major tips are refined.
