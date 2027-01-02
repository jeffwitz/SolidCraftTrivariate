.PHONY: bootstrap refs test demo demo-native check check-strict check-dev check-fast check-integration check-integration-plugin check-full check-full-run profile-tests check-published-geometry check-edge-generality check-design-brep
# Treat empty overrides as unset so Cargo never receives an empty --target-dir.
ifeq ($(strip $(CARGO_DEV_TARGET_DIR)),)
override CARGO_DEV_TARGET_DIR := $(if $(strip $(CARGO_TARGET_DIR)),$(CARGO_TARGET_DIR),$(CURDIR)/target)
endif
VALIDATION_RECEIPT = python3 scripts/validation_receipt.py
VALIDATION_NO_CACHE ?= 0
VALIDATION_FLAGS = $(if $(filter 1,$(VALIDATION_NO_CACHE)),--no-cache,)
CHECK_PLUGIN ?= 0
CHECK_DEV_FILTER ?= edge_ops::local_edge_span

bootstrap:
	bash scripts/references.sh clone
refs:
	bash scripts/references.sh check
test:
	cargo test --locked --offline
	python3 -m unittest discover -s tests -v
demo-native:
	mkdir -p build
	cargo run --quiet --locked --offline -- plan-sketch tests/references/g2_cross_sketches.recipe.json > build/g2_cross_sketch_plan.json
	cargo run --quiet --locked --offline -- import-solidcraft-sketch tests/references/solidcraft_sketch_bracket.timeline.json build/solidcraft_sketch_bracket.json
	cargo run --quiet --locked --offline -- audit build/solidcraft_sketch_bracket.json
	cargo run --quiet --locked --offline -- export-step build/solidcraft_sketch_bracket.json build/solidcraft_sketch_bracket.step
	cargo run --quiet --locked --offline -- build tests/references/sketch_boolean_blind_pocket.recipe.json build/sketch_boolean_blind_pocket.json
	cargo run --quiet --locked --offline -- audit build/sketch_boolean_blind_pocket.json
	cargo run --quiet --locked --offline -- export-step build/sketch_boolean_blind_pocket.json build/sketch_boolean_blind_pocket.step
demo:
	cargo run --quiet --locked --offline -- build tests/references/affine_pair.json build/affine_pair.json
	python3 -m trivariate audit build/affine_pair.json
	cargo run --quiet --locked --offline -- build tests/references/annular_pair.json build/annular_pair.json
	python3 -m trivariate audit build/annular_pair.json
demo: demo-native
.PHONY: check-axial-knot-reduction
check-axial-knot-reduction:
	cargo build --locked --offline --release
	python3 scripts/check_axial_knot_reduction.py

check-published-geometry: check-axial-knot-reduction
	cargo build --locked --offline --release --example layered_section
	cargo build --locked --offline --release --example annulus_four_block_chamfer --example annulus_original_edges --example annulus_prepared_volumes --example cylinder_tensor_covers
	python3 scripts/check_operation_geometry.py
	python3 scripts/build_box_cylinder_tall_patches.py --check
	python3 scripts/check_tall_booleans.py
	python3 scripts/check_gallery_geometry.py
	python3 scripts/check_reference_geometry.py --cli target/release/solidcraft-trivariate
	python3 tests/references/replay_geometry_recipes.py --cli target/release/solidcraft-trivariate --work build/reference-recipe-replay --output build/reference-recipe-replay.json
check-edge-generality:
	python3 scripts/check_edge_generality.py --self-test
	python3 scripts/check_edge_generality.py --base-ref "$${EDGE_GENERALITY_BASE:-origin/main}"

check-design-brep:
	python3 -m unittest discover -s tests/solidcraft_direct_records -p 'test_*.py' -v

.PHONY: check-embedded-edges
check-embedded-edges:
	cargo test --locked --offline --release --lib --test nurbs_volume --test nurbs_parent_interfaces --test native_nurbs_body_views --test embedded_edge_templates --test nurbs_fold_edit --test embedded_edge_preparation --test embedded_edge_multilayer --test embedded_edge_operations

.PHONY: check-column-elasticity
check-column-elasticity:
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-column-elasticity -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --manifest-path tools/column-elasticity/Cargo.toml --lib

# The replay is explicit. The fast checks need neither Code_Aster nor a GUI.
.PHONY: check-fem-reference-parts replay-fem-reference-parts
check-fem-reference-parts:
	python3 -m unittest discover -s tests -p test_fem_reference_parts.py

FEM_PYTHON ?= python3
FEM_RESERVE_GIB ?= 100
.PHONY: replay-saved-studies
replay-saved-studies: check-fem-reference-parts
	@test -n "$(FIELDCRAFT_CLI)" -a -n "$(FEM_WORK)" || { echo "Set FIELDCRAFT_CLI and FEM_WORK" >&2; exit 2; }
	"$(FEM_PYTHON)" benchmarks/fem-reference-parts/saved_studies.py --cli "$(FIELDCRAFT_CLI)" \
	  docs/results/public-fem-replay/drawings.zip "$(FEM_WORK)" --reserve-gib "$(FEM_RESERVE_GIB)"

replay-fem-reference-parts: check-fem-reference-parts
	@test -n "$(FIELDCRAFT_REPO)" -a -n "$(FEM_WORK)" || { echo "Set FIELDCRAFT_REPO and FEM_WORK" >&2; exit 2; }
	"$(FEM_PYTHON)" benchmarks/fem-reference-parts/replay.py "$(FIELDCRAFT_REPO)" "$(FEM_WORK)" --reserve-gib "$(FEM_RESERVE_GIB)"

# Routine development checks are intentionally small. Budgets assume a warm
# worktree Cargo target; a cold build is compilation setup, not test runtime.
check-dev: check-native-plugin-policy
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-dev-format -- cargo fmt --all -- --check
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-dev-library -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --lib "$(CHECK_DEV_FILTER)"

check-fast: check-dev
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-fast-native-plugin-boundary -- cargo test --locked --offline --target-dir "$(CARGO_DEV_TARGET_DIR)" --manifest-path plugins/solidcraft-trivariate/Cargo.toml commands::tests
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-fast-rust-subset -- python3 scripts/run_test_subset.py --target-dir "$(CARGO_DEV_TARGET_DIR)" --manifest tests/validation/fast-rust.json

check-integration: check-fast check-fem-reference-parts check-column-elasticity
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-sketch-contacts -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test solidcraft_columns tangencies::
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-tool-intake -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test tool_intake --test spatial_tools public_
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-vertical-edge-sweep -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test embedded_edge_operations vertical_edge_operation_sweep_t2 -- --exact
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-edge-generality-sweep -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test edge_generality_sweep edge_generality_sweep_t2 -- --exact
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-cap-plan -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test cap_plan_t2 cap_plan_t2 -- --exact
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-cap-repartition -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test cap_plan_t2 certified_repartition_after_fixed_plan_refusal -- --exact
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-oblique-cap -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test section_patches oblique_cap::
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-curved-cap -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test section_patches curve_cap:: -- --include-ignored
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-spline-stock-edge-sweep -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test spline_stock_edge_sweep spline_stock_edge_sweep_t2 -- --exact
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-replacement -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test embedded_edge_operations asymmetric_chamfer_uses_the_requested_face_order -- --exact
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-atomicity -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test embedded_edge_operations altered_parent_controls_knots_history_and_invalid_requests_refuse_atomically -- --exact
	T3_CHECKED_PROFILE=1 $(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-section-history -- cargo test --locked --offline --release --target-dir "$(CARGO_DEV_TARGET_DIR)" --test plane_history --test section_history_certificate --test rounded_planar_layered_body
ifeq ($(CHECK_PLUGIN),1)
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-plugin -- cargo test --locked --offline --target-dir "$(CARGO_DEV_TARGET_DIR)" --manifest-path plugins/solidcraft-trivariate/Cargo.toml
endif

# Compatibility alias: ordinary `make check` is now the targeted integration
# tier. Exhaustive campaigns are deliberately opt-in through `check-full`.
check: check-integration

# Keep the prior exhaustive geometry/replay suites and scientific campaigns as
# an explicit manual qualification bundle. Run serially because some targets
# share generated files under build/ and target/.
check-full:
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-full -- make --no-print-directory -j1 check-full-run

check-full-run:
	python3 scripts/qualification_suites.py

.PHONY: t3-vertical t3-spline t3-generality t3-rational t3-synchronized t3-rust t3-python t3-cylinder
t3-vertical:
	cargo test --locked --offline --release --test embedded_edge_operations vertical_edge_operation_sweep_full -- --exact --ignored
t3-spline:
	cargo test --locked --offline --release --test spline_stock_edge_sweep spline_stock_edge_sweep_ -- --ignored --test-threads=1
t3-generality:
	cargo test --locked --offline --release --test edge_generality_sweep edge_generality_sweep_full -- --exact --ignored --nocapture
t3-rational:
	cargo test --locked --offline --release --test rational_through_stock variable_weight_apertures_cover_fifty_generated_profiles -- --exact --ignored
t3-synchronized:
	cargo test --locked --offline --release --test perforated_section seeded_synchronized_sweeps -- --exact --ignored
t3-rust:
	T3_CHECKED_PROFILE=1 cargo test --locked --offline --profile checked --no-fail-fast
# Resolve helpers before importing test modules; several classes are gated
# on the presence of these executables in the worktree's release directory.
.PHONY: t3-python-tools
t3-python-tools:
	cargo build --locked --offline --release --target-dir target --bins --example compiled_sweep --example physical-grid-cells --example solve_polynomial_native --example native_mechanics_witness --example fieldcraft_variant --example mixed_moments

# The protected crossing imports the linked assembly only after building
# both revisions. Check it before that work, not after a full replay.
.PHONY: t3-python-imports
T3_SCRIPT_DIR := $(CURDIR)/scripts
T3_EXPERIMENTS := $(T3_SCRIPT_DIR)/experiments
T3_PYTHON_DIRS := $(T3_EXPERIMENTS)/recipe_field:$(T3_EXPERIMENTS)/recipe_hex:$(T3_SCRIPT_DIR):$(T3_SCRIPT_DIR)/headless_plugin:$(T3_EXPERIMENTS):$(CURDIR)/tests:$(CURDIR)
t3-python t3-python-imports: private export PYTHONPATH := $(T3_PYTHON_DIRS)$(if $(PYTHONPATH),:$(PYTHONPATH))
t3-python-imports:
	python3 -c 'from assembly_store import store; from elastic import assemble; from maps import affine_control, transforms; from space import Mesh, Space; from cross_connectivity import compare'

t3-python: t3-python-tools
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 tests/references/verify_crossing_replay.py target/release/examples/mixed_moments
	python3 -m unittest discover -s tests -v

check-integration-plugin: check-native-plugin-policy
	$(VALIDATION_RECEIPT) $(VALIDATION_FLAGS) --label check-integration-plugin -- cargo test --locked --offline --target-dir "$(CARGO_DEV_TARGET_DIR)" --manifest-path plugins/solidcraft-trivariate/Cargo.toml

check-strict: refs check-full

# Optional individual-test timing report. Install cargo-nextest separately;
# this target never runs as part of the routine tiers.
profile-tests:
	@command -v cargo-nextest >/dev/null 2>&1 || { echo "cargo-nextest is required; see docs/validation.md" >&2; exit 2; }
	mkdir -p build/test-profile
	cargo nextest run --locked --offline --junit build/test-profile/junit.xml
	python3 scripts/summarize_test_profile.py --junit build/test-profile/junit.xml --output build/test-profile/top20.md

.PHONY: check-cylinder-iga
check-cylinder-iga: check-axial-knot-reduction
	$(MAKE) --no-print-directory -j1 t3-cylinder

t3-cylinder:
	python3 tests/references/cylinder_torsion.py
	python3 tests/references/tall_cylinder_iga.py --check
	python3 tests/references/axial_knot_torsion.py --check

.PHONY: check-crossed-bending
check-crossed-bending:
	cargo test --locked --offline --release --test crossed_bending --test conforming_bending
	cargo build --locked --offline --release
	python3 scripts/check_native_crossed_bending.py target/release/solidcraft-trivariate
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 docs/results/crossed-interface-iga/check_bending.py target/release/solidcraft-trivariate

.PHONY: check-inherited-space check-inherited-corpus
check-inherited-space:
	cargo build --release --locked --offline
	python3 scripts/check_spline_parent.py --cli target/release/solidcraft-trivariate
	python3 scripts/check_spline_parent.py --cli target/release/solidcraft-trivariate --nonuniform-source
	python3 scripts/check_spline_parent.py --cli target/release/solidcraft-trivariate --reverse-source
	python3 scripts/check_spline_eligibility.py --cli target/release/solidcraft-trivariate --check-native-report
	python3 scripts/check_parent_field.py
	python3 scripts/check_parent_spectrum.py
	python3 scripts/check_inherited_joins.py
	python3 scripts/measure_inherited_fields.py

check-inherited-corpus: check-inherited-space
	python3 scripts/check_support_rebuild.py
	python3 scripts/check_named_supports.py
	cmp build/pair-parent-expanded/summary.json docs/results/support-census/pair-parent-expanded.json
	python3 scripts/check_curved_supports.py
	python3 scripts/check_s3_spline_job.py
	python3 scripts/audit_fieldcraft_parent_support.py --cli target/release/solidcraft-trivariate --output build/support-census/fieldcraft-parent-support.json
	python3 scripts/check_pair_parent_corpus.py --cli target/release/solidcraft-trivariate
	cmp build/support-census/role-index.json docs/results/support-census/role-index.json
	python3 scripts/check_polygon_join_mechanics.py

.PHONY: check-local-thb
check-local-thb:
	cargo build --release --locked --offline
	cargo test --release --locked --offline --test thb_strip --test fieldcraft_nurbs_h1
	cargo test --release --locked --offline --test cube_convergence cube_convergence_replay -- --ignored
	python3 scripts/check_thb_mechanics.py
	target/release/solidcraft-trivariate export-thb-extraction build/thb-mechanics/package.json build/thb-mechanics/extraction.json
	python3 scripts/check_thb_function_values.py build/thb-mechanics/extraction.json --model build/thb-mechanics/model.json > build/thb-mechanics/function-values.json
	python3 scripts/check_thb_traction.py

.PHONY: docs docs-inputs docs-html docs-figures check-docs-figures docs-preview check-docs-status
SPHINXBUILD ?= sphinx-build
docs-figures:
	python3 scripts/generate_kernel_figures.py
	python3 scripts/manual_atlas/plates.py
check-docs-figures:
	python3 scripts/generate_kernel_figures.py --check
	python3 scripts/manual_atlas/plates.py --check
	python3 scripts/manual_atlas/check_traces.py
check-docs-status:
	python3 scripts/sync_public_overview.py
docs-inputs: docs-figures
	cargo fetch --locked
	cargo build --locked --offline --bin solidcraft-trivariate
	RUSTDOCFLAGS="-D rustdoc::broken_intra_doc_links" cargo doc --locked --offline --no-deps --lib --target-dir build/docs-cargo
	python3 scripts/prepare_manual.py
docs: docs-inputs
	$(MAKE) docs-html SPHINXBUILD="$(SPHINXBUILD)"
docs-html: check-docs-figures
	python3 scripts/check_mathjax_asset.py
	rm -rf build/manual
	$(SPHINXBUILD) -E -a -W --keep-going -b html docs/rtd build/manual
	python3 scripts/postprocess_manual.py
	python3 scripts/check_manual.py

docs-preview: check-docs-status docs
	python3 scripts/package_public_docs.py
	python3 scripts/check_public_docs.py --site build/public-html/SolidCraftTrivariate-Site --write-receipt

.PHONY: check-continuity-followup
check-continuity-followup:
	cargo test --release --locked --offline --test transverse_transitions
	python3 -m unittest discover -s tests/references -p test_pocket_lateral_c1_sweep.py
	cargo test --release --locked --offline --test cube_convergence matched_dimension_gaussian -- --ignored --exact
	cargo test --release --locked --offline --test pocket_convergence -- --include-ignored
	python3 scripts/check_continuity_followup.py
	cargo test --release --locked --offline --test thb_reentrant_edge -- --include-ignored
	cargo test --release --locked --offline --test reentrant_ritz -- --ignored
	OPENBLAS_NUM_THREADS=1 python3 scripts/check_reentrant_thb.py

.PHONY: check-curved-pocket-fields
check-curved-pocket-fields:
	cargo build --release --locked --offline --bin solidcraft-trivariate --example curved_pocket_field
	mkdir -p build/curved-pocket-fields
	target/release/solidcraft-trivariate build docs/site/data/plate_blind_pocket/plate_blind_pocket.recipe.json build/curved-pocket-fields/model.json
	cmp build/curved-pocket-fields/model.json docs/site/data/plate_blind_pocket/plate_blind_pocket.model.json
	target/release/solidcraft-trivariate audit build/curved-pocket-fields/model.json
	target/release/solidcraft-trivariate classify-transverse-transitions build/curved-pocket-fields/model.json build/curved-pocket-fields/native-gluing.json
	python3 tests/references/curved_section_gluing.py --native build/curved-pocket-fields/native-gluing.json --output build/curved-pocket-fields/symbolic-gluing.json
	cmp build/curved-pocket-fields/symbolic-gluing.json docs/results/curved-pocket-fields/symbolic-gluing.json
	python3 -c 'import json; from pathlib import Path; assert json.loads(Path("build/curved-pocket-fields/native-gluing.json").read_text()) == json.loads(Path("docs/results/curved-pocket-fields/native-gluing.json").read_text())'
	python3 scripts/check_curved_pocket_work.py --output build/curved-pocket-fields/continuum.json
	cmp build/curved-pocket-fields/continuum.json docs/results/curved-pocket-fields/continuum.json
	python3 scripts/check_curved_pocket_traces.py --output build/curved-pocket-fields/traces.json
	cmp build/curved-pocket-fields/traces.json tests/references/curved_pocket_trace_richness.json
	cargo test --release --locked --offline --test pocket_convergence published_ -- --include-ignored
	python3 scripts/check_curved_pocket_results.py
	python3 scripts/check_curved_pocket_fields.py --compare docs/results/curved-pocket-fields/historical.json
	python3 scripts/compare_curved_seam_selection.py --compare docs/results/curved-pocket-fields/seam-selection.json

.PHONY: check-native-plugin-policy
check-native-plugin-policy:
	python3 scripts/check_native_plugin_policy.py

.PHONY: check-cap-history
check-cap-history:
	cargo test --locked --offline --profile iter --test cap_history_t3 -- --ignored --nocapture --test-threads=1

# Maintainers only, after editing equations. Requires Playwright and Chrome.
.PHONY: docs-equations
docs-equations:
	python3 scripts/check_mathjax_asset.py
	UPDATE_MATH=1 $(SPHINXBUILD) -E -a -W -b html docs/rtd build/equation-source
