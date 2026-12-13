#!/usr/bin/env bash
# Build and stage the plugin of this checkout for headless acceptance runs,
# with the shipped limits (no fuel or deadline override).
# Usage: scripts/headless_plugin/build.sh WORKSPACE
# Produces WORKSPACE/stage/solidcraft-trivariate, WORKSPACE/dist/*.zip and
# WORKSPACE/dry.out.json (install approval of the package).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
NW=$(cd "$1" && pwd)
if [[ -n "${WASM_TOOLS:-}" ]]; then
  WT=$WASM_TOOLS
else
  shopt -s nullglob
  candidates=("$ROOT"/build/tools/wasm-tools-*/wasm-tools)
  WT=${candidates[0]:-}
fi
if [[ -z "$WT" || ! -x "$WT" ]]; then
  echo "wasm-tools executable not found; set WASM_TOOLS or install it under $ROOT/build/tools/wasm-tools-*/" >&2
  exit 2
fi
plugin="$ROOT/plugins/solidcraft-trivariate"
if [[ ${2:-} == --english-ribbon ]]; then
  # The host compares UI declarations with the embedded manifest at runtime.
  localized=$(mktemp -d "$ROOT/plugins/.english-XXXXXXXX")
  trap 'rm -rf "$localized"' EXIT
  cp -R "$plugin"/{Cargo.toml,Cargo.lock,build.rs,src,wit,icons,examples} "$localized/"
  PYTHONPATH="$ROOT/scripts" python3 - "$plugin/plugin.json" "$localized/plugin.json" <<'PYTHON'
import json, sys
from pathlib import Path
from package_solidcraft_plugin import design_ribbon, english_labels
manifest = json.loads(Path(sys.argv[1]).read_text())
design_ribbon(manifest)
english_labels(manifest)
Path(sys.argv[2]).write_text(json.dumps(manifest, indent=2) + "\n")
PYTHON
  plugin="$localized"
fi
CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target-wasm}" \
  cargo build --locked --offline --release --target wasm32-unknown-unknown \
  --manifest-path "$plugin/Cargo.toml"
STAGE="$NW/stage/solidcraft-trivariate"
rm -rf "$NW/stage" "$NW/dist"
mkdir -p "$STAGE" "$NW/companion"
"$WT" component new "${CARGO_TARGET_DIR:-$ROOT/target-wasm}/wasm32-unknown-unknown/release/solidcraft_trivariate_plugin.wasm" \
  -o "$STAGE/solidcraft-trivariate.wasm"
cp "$plugin/plugin.json" "$STAGE/"
cp -R "$plugin/icons" "$STAGE/"
solidcraft-cli plugin check "$STAGE" >/dev/null
python3 "$ROOT/scripts/package_solidcraft_plugin.py" "$STAGE" "$NW/dist" >/dev/null
ZIP=$(ls "$NW"/dist/solidcraft-trivariate-*.zip | head -n 1)
printf '[{"command":"plugin.install","params":{"path":"%s","dry_run":true,"replace":true}}]' "$ZIP" > "$NW/dry.json"
XDG_DATA_HOME="$NW/xdg" SOLIDCRAFT_SETTINGS_DIR="$NW/settings" \
  solidcraft-cli run "$NW/dry.json" --results --quiet --json-out "$NW/dry.out.json"
sha256sum "$STAGE/solidcraft-trivariate.wasm" "$ZIP"
