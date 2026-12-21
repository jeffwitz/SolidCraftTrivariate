#!/usr/bin/env bash
# Build the optional desktop separately from the native solver and stock kit.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
rev=6058f82af98fbfb8524fbd74a55926a6787956b5
base="$HOME/.cache/solidcraft-trivariate"
dest="$HOME/.local/share/solidcraft-trivariate/fieldcraft-post"
mkdir -p "$base" "$dest/bin"
src=$(mktemp -d "$base/fieldcraft-source.XXXXXXXX")
git init -q "$src"
cd "$src"
git fetch --depth 1 https://github.com/tangency-labs/fieldcraft "$rev"
git checkout -q --detach "$rev"
patch="$root/tools/fieldcraft/interactive-external.patch"
git apply --check "$patch"
git apply "$patch"
study="$root/tools/fieldcraft/iga-study.patch"
git apply --check "$study"
git apply "$study"
display="$root/tools/fieldcraft/result-display.patch"
git apply --check "$display"
git apply "$display"
indicator="$root/tools/fieldcraft/stress-indicator.patch"
git apply --check "$indicator"
git apply "$indicator"
fitted="$root/tools/fieldcraft/fitted-thb.patch"
git apply --check "$fitted"
git apply "$fitted"
cargo build --release --locked --target-dir "$root/target" --manifest-path "$root/Cargo.toml" --bin solidcraft-trivariate --example solve_polynomial_native --example physical-grid-cells --example fieldcraft_variant
export CARGO_TARGET_DIR="$base/fieldcraft-build" CARGO_PROFILE_DEV_DEBUG=0
cargo build --locked --bin fieldcraft --bin fieldcraft-cli
cargo test --locked -p fieldcraft-engine --lib external_view
cargo test --locked -p fieldcraft-render --lib section
cargo test --locked -p fieldcraft-ui-egui --lib toolbar
cargo test --locked -p fieldcraft-ui-egui --lib external_results
install -m644 NOTICE LICENSE-MIT LICENSE-APACHE "$dest/"
for bin in fieldcraft fieldcraft-cli; do
    install -m755 "$CARGO_TARGET_DIR/debug/$bin" "$dest/bin/$bin.new"
    mv "$dest/bin/$bin.new" "$dest/bin/$bin"
done
echo "$rev" > "$dest/revision"
sha256sum "$patch" "$study" "$display" "$indicator" "$fitted" >> "$dest/revision"
echo "Installed $dest/bin from $src"
mkdir -p "$dest/scripts/native_analysis" "$dest/target/release/examples"
install -m755 "$root/target/release/solidcraft-trivariate" "$dest/target/release/"
install -m755 "$root"/target/release/examples/{fieldcraft_variant,solve_polynomial_native,physical-grid-cells} "$dest/target/release/examples/"
install -m644 "$root"/scripts/{physical_desktop,native_fieldcraft_archive,fieldcraft_iga_bridge,native_simulation_bridge,native_result_view,solve_native,solidcraft_dimensions,fieldcraft_study}.py "$dest/scripts/"
install -m644 "$root"/scripts/native_analysis/*.py "$dest/scripts/native_analysis/"
mkdir -p "$dest/scripts/experiments"
install -m644 "$root"/scripts/experiments/{physical_grid,physical_thb,physical_hierarchy,physical_adapt,physical_indicator,physical_thb_integration,physical_thb_space,physical_action,physical_prisms,physical_multigrid,sparse_spd,affine_space,trace_kernel,trace_lift,trace_jets,network_field}.py "$dest/scripts/experiments/"
# Fitted workers use only the replayed inputs, not the research data directory.
install -m644 "$root"/scripts/{fitted_study,solidcraft_compact_desktop,solidcraft_compact_profile}.py "$dest/scripts/"
mkdir -p "$dest"/scripts/experiments/{recipe_field,recipe_hex} "$dest/src/exact" "$dest/src/nurbs_body"
install -m755 "$root/scripts/canonical_crossing.py" "$dest/scripts/"
install -m644 "$root"/src/nurbs_body/{compiled,patch_step}.py "$dest/src/nurbs_body/"
install -m644 "$root"/src/exact/{bernstein,box_bounds,clamped,support}.py "$dest/src/exact/"
install -m644 "$root"/scripts/experiments/recipe_hex/{annulus,bevel,cross_archive,cross_native,crossing,crossing_readback,envelope,facecheck,layout,oracle,profiles,rails,rim,shell}.py "$dest/scripts/experiments/recipe_hex/"
install -m644 "$root"/scripts/experiments/recipe_field/{assembly_store,shared_assembly,compare,elastic,fitted_rebuild,fitted_solve,fitted_view,graded,jumps,live_thb,maps,nesting,readout,space}.py "$dest/scripts/experiments/recipe_field/"
