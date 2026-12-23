#!/usr/bin/env bash
# Independent shape, volume and centroid checks, not construction.
set -euo pipefail
mkdir -p build/step-reader
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp \
    -o build/step-reader/occt -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
reader="$PWD/build/step-reader/occt"
mkdir -p build/step-reader/output
printf 'STATION_OCCT=%s\nSTATION_OUT=%s\nSCT_SWEEP_OCCT=%s\nSCT_CROSS_OCCT=%s\n' \
    "$reader" "$PWD/build/step-reader/output" "$reader" "$reader" >>"${GITHUB_ENV:?}"
