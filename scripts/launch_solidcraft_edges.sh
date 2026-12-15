#!/usr/bin/env bash
# Build the SolidCraft Trivariate plugin and the kernel CLI from the current
# checkout, install the plugin in an isolated SolidCraft profile, seed test
# recipes in its companion folder and open SolidCraft for manual testing.
#
# Usage: scripts/launch_solidcraft_edges.sh [--no-build] [--fresh] [DOCUMENT.sc]
#
#   --no-build  reuse the last package (build/solidcraft-edge-test/dist)
#   --fresh     delete the isolated profile first (documents saved elsewhere
#               are kept)
#   DOCUMENT    document to open; default: an empty document
#
# The app listens on a localhost control port (CONTROL_PORT, default 47021)
# and publishes it in the standard control folder
# (~/.local/share/solidcraft/control, or SOLIDCRAFT_CONTROL_DIR), so that
# `solidcraft-cli mcp` (the SolidCraft MCP server of an AI client) drives
# this window. The plugin and its approvals stay in the isolated profile.
#
# In SolidCraft: Model ribbon > Build Recipe, field "recipe", for example
# `gen03-l-profile.recipe.json` (planner "rings": ring-planned body with a
# section history; "legacy": embedded operand with cap treatments and
# cuts); then select a vertical edge and use Chamfer or Fillet. Select a
# contact edge of a treatment to replace it.
#
# Environment: WASM_TOOLS (path to wasm-tools; otherwise PATH, otherwise the
# pinned release is downloaded into build/tools with its checksum),
# GUEST_MS (guest time ceiling requested by the package and allowed by the
# profile, default 30000; rebuild when changing it).
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
WORK="$ROOT/build/solidcraft-edge-test"
PROFILE="$WORK/profile"
DIST="$WORK/dist"
STAGE="$WORK/stage/solidcraft-trivariate"
BUILD=1
FRESH=0
DOCUMENT=""
for arg in "$@"; do
  case "$arg" in
    --no-build) BUILD=0 ;;
    --fresh) FRESH=1 ;;
    -h|--help) sed -n '2,20p' "$0"; exit 0 ;;
    *) DOCUMENT="$arg" ;;
  esac
done

find_wasm_tools() {
  if [[ -n "${WASM_TOOLS:-}" ]]; then echo "$WASM_TOOLS"; return; fi
  if command -v wasm-tools >/dev/null; then command -v wasm-tools; return; fi
  local version=1.262.0
  local dir="$ROOT/build/tools"
  local bin="$dir/wasm-tools-$version-x86_64-linux/wasm-tools"
  if [[ ! -x "$bin" ]]; then
    mkdir -p "$dir"
    local archive="wasm-tools-$version-x86_64-linux.tar.gz"
    curl -fsSL "https://github.com/bytecodealliance/wasm-tools/releases/download/v$version/$archive" \
      -o "$dir/$archive"
    echo "655b8df67d54c3ef9b52fc237c4e94bbfbb5f5f43825245cb0940a7002a9ed65  $dir/$archive" \
      | sha256sum -c - >&2
    tar -xzf "$dir/$archive" -C "$dir"
  fi
  echo "$bin"
}

if [[ $BUILD == 1 ]]; then
  echo "== building kernel CLI and plugin from $(git -C "$ROOT" rev-parse --short HEAD)"
  CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target}" \
    cargo build --locked --offline --release --bin solidcraft-trivariate --example solve_polynomial_native --example physical-grid-cells --example prepare_regular_parents \
    --manifest-path "$ROOT/Cargo.toml"
  CARGO_TARGET_DIR="$ROOT/target-wasm" \
    cargo build --locked --offline --release --target wasm32-unknown-unknown \
    --manifest-path "$ROOT/plugins/solidcraft-trivariate/Cargo.toml"
  WT=$(find_wasm_tools)
  rm -rf "$WORK/stage" "$DIST"
  mkdir -p "$STAGE"
  "$WT" component new "$ROOT/target-wasm/wasm32-unknown-unknown/release/solidcraft_trivariate_plugin.wasm" \
    -o "$STAGE/solidcraft-trivariate.wasm"
  cp "$ROOT/plugins/solidcraft-trivariate/plugin.json" "$STAGE/"
  cp -R "$ROOT/plugins/solidcraft-trivariate/icons" "$STAGE/"
  solidcraft-cli plugin check "$STAGE" >/dev/null
  GUEST_FLAGS=()
  [[ -n "${GUEST_MS:-}" ]] && GUEST_FLAGS=(--guest-ms "$GUEST_MS")
  python3 "$ROOT/scripts/package_solidcraft_plugin.py" "$STAGE" "$DIST" "${GUEST_FLAGS[@]}" >/dev/null
fi
PACKAGE=$(ls "$DIST"/solidcraft-trivariate-*.zip | head -n 1)

[[ $FRESH == 1 ]] && rm -rf "$PROFILE"
mkdir -p "$PROFILE/companion"
# Test recipes: a plain plate, the L profile and corpus bodies within the
# host's size limits (gen20 and larger bodies exceed them, see
# docs/blockers/2026-12-05-host-presentation-size.md).
python3 - "$ROOT" "$PROFILE/companion" <<'EOF'
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]) / "scripts"))
from check_solidcraft_embedded_edges import plate
companion = Path(sys.argv[2])
refs = Path(sys.argv[1]) / "tests/references/solidcraft-recipes"
(companion / "plate.recipe.json").write_text(json.dumps(plate(False)))
(companion / "plate-bore.recipe.json").write_text(json.dumps(plate(True)))
for name, target in (("gen03", "gen03-l-profile"), ("gen20", "gen20-acute-hexagon-too-large")):
    (companion / f"{target}.recipe.json").write_text((refs / f"{name}.recipe.json").read_text())
EOF

if [[ -z "$DOCUMENT" ]]; then
  DOCUMENT="$WORK/empty.sc"
  [[ -f "$DOCUMENT" ]] || echo '{"commands":[]}' | solidcraft-cli run - --save "$DOCUMENT" --quiet
fi

LIMITS=()
if [[ -n "${GUEST_MS:-}" ]]; then
  echo "{\"max_deadline_ms\": $GUEST_MS}" > "$WORK/plugin-limits.json"
  LIMITS=(--plugin-limits "$WORK/plugin-limits.json")
fi
export SOLIDCRAFT_CONTROL_DIR="${SOLIDCRAFT_CONTROL_DIR:-${XDG_DATA_HOME:-$HOME/.local/share}/solidcraft/control}"
echo "== control: port ${CONTROL_PORT:-47021}, folder $SOLIDCRAFT_CONTROL_DIR"
echo "== package: $PACKAGE"
echo "== profile: $PROFILE (recipes in $PROFILE/companion)"
exec python3 "$ROOT/scripts/solidcraft_compact_desktop.py" "$PACKAGE" "$DOCUMENT" \
  --profile "$PROFILE" --trivariate-cli "${CARGO_TARGET_DIR:-$ROOT/target}/release/solidcraft-trivariate" \
  --control "${CONTROL_PORT:-47021}" "${LIMITS[@]}"
