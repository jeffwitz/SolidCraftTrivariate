#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
cd "$root"
version=$(solidcraft-cli --version)
expected_version=${SCT_DIRECT_RECORDS_VERSION:-0.51.2}
case "$version" in *"$expected_version"*) ;; *) echo "expected SolidCraft $expected_version; got $version" >&2; exit 1;; esac

out=${SCT_DIRECT_RECORDS_BUILD:-build/solidcraft-direct-records}
sh tests/solidcraft_direct_records/run_probe.sh
python3 tests/solidcraft_direct_records/generate_shape_probes.py
solidcraft-cli commands model.faces --schemas >"$out/model-faces.schema.json"
solidcraft-cli commands model.edges --schemas >"$out/model-edges.schema.json"
solidcraft-cli commands model.body_features --schemas >"$out/model-body-features.schema.json"
solidcraft-cli commands timeline.inspect --schemas >"$out/timeline-inspect.schema.json"
solidcraft-cli run "$out/cube-measure.json" --results --json-out "$out/cube-measure.out.json" --validation each_feature
solidcraft-cli run "$out/shape-probes.json" --results --json-out "$out/shape-probes.out.json" --validation each_feature
solidcraft-cli run "$out/shape-selection-probes.json" --in "$out/shape-probes.sc" --results --json-out "$out/shape-selection-probes.out.json" --validation each_feature
solidcraft-cli run "$out/shape-reopen.json" --in "$out/shape-probes.sc" --results --json-out "$out/shape-reopen.out.json" --validation each_feature
solidcraft-cli run "$out/face-origin-probes.json" --results --json-out "$out/face-origin-probes.out.json" --validation each_feature
if solidcraft-cli run "$out/face-origin-string-refusal.json" --results --json-out "$out/face-origin-string-refusal.out.json" --validation each_feature >"$out/face-origin-string-refusal.log" 2>&1; then
    echo "face_origin unexpectedly accepted strings" >&2
    exit 1
fi
grep -q 'expected u64' "$out/face-origin-string-refusal.log"
SCT_DIRECT_RECORDS_OUT="$PWD/$out" freecadcmd --console tests/solidcraft_direct_records/read_step_probe.FCMacro >"$out/freecad-step-readback.log" 2>&1
python3 tests/solidcraft_direct_records/verify_shape_probes.py
