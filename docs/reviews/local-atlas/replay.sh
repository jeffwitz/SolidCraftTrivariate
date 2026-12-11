#!/bin/sh
# Run from the repository root with a saved native feature and its mechanical job.
set -eu
if [ "$#" != 4 ]; then
    echo "usage: $0 FEATURE CONTOUR JOB NEW_DIRECTORY" >&2
    exit 2
fi
model=$1
contour=$2
job=$3
out=$4
mkdir "$out"
sha256sum "$model" "$job" > "$out/inputs.sha256"
cargo build --locked --offline --profile iter --example replay_crossing_atlas --example solve_polynomial_native
bin=${CARGO_TARGET_DIR:-target}/iter/examples
"$bin/replay_crossing_atlas" "$model" "$contour" 4096 "$out/compact.json" > "$out/partition.txt"
for path in original compact; do
    operand=$model
    if [ "$path" = compact ]; then operand=$out/compact.json; fi
    python3 scripts/solve_native.py --model "$operand" --job "$job" --engine rust \
        --field certified-polynomial-q2-c0 --rust-polynomial "$bin/solve_polynomial_native" \
        --output "$out/$path"
done
sha256sum -c "$out/inputs.sha256"
