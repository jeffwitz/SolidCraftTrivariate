#!/usr/bin/env bash
# Build and run the D10 host sequence in an isolated SolidCraft profile.
# Usage: s4_step_acceptance.sh EMPTY_WORKSPACE [WASM_TOOLS]
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
if [[ $# -lt 1 ]]; then
  echo "usage: $0 EMPTY_WORKSPACE [WASM_TOOLS]" >&2
  exit 2
fi
WORKSPACE=$(realpath -m "$1")
WASM_TOOLS=${2:-${WASM_TOOLS:-}}
KERNEL_CLI="$ROOT/target/release/solidcraft-trivariate"
CLI_TIMEOUT=${SOLIDCRAFT_RUNOP_TIMEOUT_SECONDS:-120}
TEST_TIMEOUT=${S4_ACCEPTANCE_TIMEOUT_SECONDS:-2400}
unset RUNOP_LIMITS

if [[ -e "$WORKSPACE" && -n "$(ls -A "$WORKSPACE")" ]]; then
  echo "acceptance workspace must be empty: $WORKSPACE" >&2
  exit 2
fi
mkdir -p "$WORKSPACE"
LOG="$WORKSPACE/acceptance.log"
exec > >(tee -a "$LOG") 2>&1

status=0
write_receipt() {
  local result=$?
  trap - EXIT
  python3 "$ROOT/scripts/headless_plugin/step_receipt.py" "$WORKSPACE" "$result" "$WASM_TOOLS" || true
  exit "$result"
}
trap write_receipt EXIT

for tool in cargo python3 solidcraft-cli timeout; do
  command -v "$tool" >/dev/null || { echo "required tool missing: $tool"; exit 2; }
done
[[ -x "$WASM_TOOLS" ]] || { echo "pass a usable wasm-tools path"; exit 2; }

echo "source $(git -C "$ROOT" rev-parse HEAD)"
echo "solidcraft $(solidcraft-cli --version)"
echo "wasm-tools $("$WASM_TOOLS" --version)"
echo "host command wall limit ${CLI_TIMEOUT}s; scenario wall limit ${TEST_TIMEOUT}s"

timeout --signal=TERM --kill-after=10s 600s cargo build --locked --offline --release \
  --manifest-path "$ROOT/Cargo.toml" --bin solidcraft-trivariate
timeout --signal=TERM --kill-after=10s 1200s env WASM_TOOLS="$WASM_TOOLS" \
  "$ROOT/scripts/headless_plugin/build.sh" "$WORKSPACE"
python3 "$ROOT/scripts/headless_plugin/empty_document.py" "$WORKSPACE/empty.sc"
timeout --signal=TERM --kill-after=10s "${TEST_TIMEOUT}s" env \
  SOLIDCRAFT_RUNOP_TIMEOUT_SECONDS="$CLI_TIMEOUT" \
  python3 "$ROOT/scripts/headless_plugin/s4_d10.py" "$WORKSPACE" "$KERNEL_CLI"
