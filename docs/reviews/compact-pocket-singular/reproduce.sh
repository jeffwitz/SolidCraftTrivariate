#!/bin/sh
# Run from the repository root with a permanent output directory.
set -eu
out=$(mkdir -p "$1" && cd "$1" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
report=docs/reviews/compact-pocket-singular
solver=scripts/experiments/compact_pocket/solve.py
SCT_BLIND_POCKET_IGA_OUT="$out" cargo test --profile iter --locked --offline \
  --test blind_pocket write_owner_iga_comparison_bodies -- --exact --ignored
python3 - "$out/history-body.json" <<'PY'
import json, sys
from pathlib import Path
src=Path('tests/regressions/pocket_source_domain/compact.json')
Path(sys.argv[1]).write_text(json.dumps(json.loads(src.read_bytes())['body']))
PY
for q in 8 12; do
  python3 "$solver" "$out/history-body.json" "$report/history-job.json" "$out/history-q$q" --order "$q"
  for rule in tensor duffy; do
    python3 "$solver" "$out/compact-body.json" "$report/pair-job.json" "$out/compact-1-$rule-$q" \
      --rule "$rule" --order "$q" --save-stiffness
  done
done
for r in 1 2 4; do
  for fill in regular compact; do
    if [ "$r/$fill" != 1/compact ]; then
      python3 "$solver" "$out/$fill-body.json" "$report/pair-job.json" "$out/$fill-$r-duffy-8" --refinement "$r"
    fi
  done
done
# Higher-order stiffness diagnostics, recorded separately from frozen gates.
for q in 16 20; do
  python3 "$solver" "$out/compact-body.json" "$report/pair-job.json" "$out/compact-1-duffy-$q" \
      --rule duffy --order "$q" --save-stiffness
done
