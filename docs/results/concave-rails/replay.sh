#!/usr/bin/env bash
# Run after cad.sh in a checkout, or start with the supplied CAD in the bundle.
set -euo pipefail
cd "$(dirname "$0")"
export P=${P:-python3} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(
 cd controls
 for n in 1 2 4; do
  for r in 2 1 3; do
   modes=(2)
   if [[ "$r" == 2 && "$n" -lt 4 ]]; then modes=(0 1 2); fi
   "$P" ../study.py slot-R$r "$n" 1 "$n" 6 "${modes[@]}"
  done
 done
) | tee controls/replay.log
"$P" -c 'from check import check_slot;check_slot()'
"$P" traces.py | tee trace.log
for c in step pocket; do "$P" fem.py "$c" .05 .025 .0125; done
"$P" fourier.py
for c in step pocket vary; do
 "$P" loaded.py "$c"
 "$P" probe.py "$c" 12-6 12-9 24-6 36-6
 "$P" limits.py "$c-12-6" "$c-24-6" "$c-36-6"
done
"$P" check.py
"$P" plot.py
