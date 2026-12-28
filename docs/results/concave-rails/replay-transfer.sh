#!/usr/bin/env bash
# Run cad.sh first in a checkout, or start with the supplied CAD files.
set -euo pipefail
cd "$(dirname "$0")"
export P=${P:-python3} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$P" transfer.py step boss end | tee transfer.log
"$P" trace_audit.py
"$P" fem.py step .05 .025 .0125
"$P" fourier.py
"$P" side.py
"$P" end_tet.py | tee end-reference.log
"$P" transfer_check.py step boss end | tee transfer-check.log
"$P" end_stability.py | tee end-stability.log
"$P" end_grading.py
"$P" transfer_summary.py
