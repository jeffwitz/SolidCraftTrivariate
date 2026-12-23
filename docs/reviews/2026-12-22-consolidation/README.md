# Capability: consolidation regression gates

These are engineering regressions, **not** a qualification receipt. The
[interface comparison](../../results/local-interface-cost.md) is a separate
claim on its own two trees. Do not re-draw its held-out cases. No migration,
solver admission, change to D4 or override of the [retirement gates](../../decisions/2026-12-20-single-compiled-volume.md).

## Review order

Use `12040f93` as the strict ancestor for the complete production review.
Each row names the tip containing the tested code; the directed runs used
its source and tests before the accompanying notes were committed. Each
capability can be reviewed as the diff from the preceding row. The timing
branch forks after interface reuse, with only a protocol, report, data and
status. Keep it separate from production changes.

| Tip | Scope | Directed controls |
|---|---|---|
| `1ac06e8c` | [Inventory](../2026-12-22-construction-routes/README.md) | Historical T3 failure `bcfce3e6`; do not overwrite it. |
| `4b5ab790` | [PH collar](../../capabilities/compact-ruled-collars.md) | Original `edge_treatment_curved::noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature`, both treatments; six curved-band tests. A full run on this tip cannot qualify later code. |
| `b0fca154` | [Local extraction](../../capabilities/local-interface-extraction.md) | Native views and parent interfaces; changed controls under identical IDs. |
| `f3b382ab` | [Transport grid](../../capabilities/path-sweeps.md) | `path_sweeps`, `station_operator`, `station_recipes` and both lattice tests. Original short control unchanged; wide bend also checked by native replay and OCCT. |
| `2fb4ab7d` | [STEP affine identity](../../capabilities/native-nurbs-volumes.md) | 11 straight-edge tests, including a true reversal and a cubic gauge; also exercised with the next row. |
| `04877ce5` | [Moving openings](../../capabilities/ruled-lofts.md) | Nine perforated tests including two sets of 50; polygon, polygon-round and ruled regressions also exercised during development. |
| `5684c49a` | [Zero-corner rim](../../capabilities/regular-sections.md) | 16 active regular section and station tests. Check oriented coverage per source span, not the number of derived pieces. |
| `751f10e4` | [Whole-net storage](../../capabilities/whole-net-storage.md) | 39 family integration and 11 targeted library checks, historical model and diagnostic parity. |
| `a4f5dfb7` | [One guarded-sector generator](../../capabilities/guarded-bore-sectors.md) | 39 family integration and 14 targeted library checks including polynomial identities, layer refusals and commutation. |

## Reproduction

Use a private Cargo target for each checkout, `--locked --offline`, and
keep the checkout fixed during each command. `7ee4b3b8` added eight
named cases: one true reversal, two moving-opening checks (including an
affine-gauge STEP export), two smooth rims, the radial seam, damaged
shoulder controls and extreme square guards. The later STEP gauge added a separate ninth case on the original block route.
Large generators, the 12-hole
sweep and PH history remain outside the fast manifest. For an independent
STEP readback also set `STATION_OCCT` and use a private `STATION_OUT`.

```sh
export EDGE_GENERALITY_BASE=$(git rev-parse 12040f93)
make check-edge-generality
make check VALIDATION_NO_CACHE=1
cargo test --profile iter --locked --offline --lib -- curved_band:: path::rounded:: \
  exact::tests triangle_quads:: circular_polygon::sector rational_sector::
cargo test --profile iter --locked --offline --test edge_treatment_curved \
  noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature -- --exact
cargo test --profile iter --locked --offline --test native_nurbs_body_views \
  --test nurbs_parent_interfaces --test step_rational_straight --test regular_sections \
  --test station_operator --test station_recipes --test path_sweeps --test perforated_lofts \
  --test polygon_lofts --test polygon_round_lofts --test ruled_lofts
cargo test --profile iter --locked --offline --test circular_polygon \
  --test circular_polygon_audit --test counterbores --test counterbores_audit \
  --test countersinks --test interval_bores --test interval_bores_session \
  --test rational_sector --test face_profile_extrusion --test sketch_bore_chart \
  --test oblique_pockets
```

Compare two CLIs built by `cargo build --release --locked --offline` from
separate clean worktrees, e.g. `5684c49a` and the candidate. The [helper](bore_parity.py)
uses 26 circular-polygon, 26 counterbore and 30 interval inputs, 26 tapered
counterparts, six angular sectors and the historical oblique example. It
compares the output model, audit, diagnostic streams and exit code and
requires any refusal to preserve a pre-existing output. These 115 historical
and derived inputs are regression cases, not a held-out sample. Pair equality
does not substitute for the independent geometric tests.

```sh
python3 docs/reviews/2026-12-22-consolidation/bore_parity.py "$BEFORE_CLI" "$AFTER_CLI"
make check-published-geometry
make check-full VALIDATION_NO_CACHE=1
```

**Hold integration until a complete T3 succeeds on the actual intended
revision.** A passing T2, publication, partial T3 or a run on an ancestor is
not enough. Review the [oblique decision](../../blockers/2026-12-22-oblique-pocket-admission.md)
before changing the historical admission rule. No historical family has
been removed. Remaining migration work includes host identity and undo,
material and mechanical parity and a prospective resource protocol.

## Through-section recovery check

Engineering controls on the eleven historical `sketch_layers_v2` inputs
from the [inventory](../2026-12-22-construction-routes/README.md), **not**
a new draw, timing claim or U0 retirement qualification. Invoke the offline
[probe](../2026-12-22-construction-routes/through_sections.py) with the
unchanged OCCT single-solid/single-shell reader, Python, NumPy and SciPy.
The CLI must be built from the revision being checked. The original source
numbers are passed to both Rust routes. Never load a volume through a
substitute constructor.

```sh
mkdir -p build
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp \
  -o build/sweep-occt -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
cargo build --locked --offline --release --bin solidcraft-trivariate
python3 -B docs/reviews/2026-12-22-construction-routes/through_sections.py \
  target/release/solidcraft-trivariate build/sweep-occt
```

The `6d5a5a5a` development binary (the production and test tree also used
for its pre-commit directed run) produced ten audited block complexes and
ten station features. `audit-native-feature` reproduced the ten station
bodies from the unchanged definitions. OCCT accepted all twenty STEP solids
without repair. Compare volume and centroid with numerical Green integrals
of the authored loops: Gauss–Legendre order 40 per nonempty knot interval,
the existing station test criterion, **not** a certificate of material
coverage. The blind negative preserved an existing output on both routes;
`curved_skeleton_two_sided_curved_loop_unsupported` and `station sections
require through removals` are different diagnostics.

The [independent wall oracle](../2026-12-22-construction-routes/wall_oracle.py)
checks the stored lateral pieces, not pasted labels on STEP faces:

* For each fixed parent side, check every homogeneous column along the
  linear height axis. Compare its planar trace with the signed restriction
  of the authored NURBS. Under the affine parameter correspondence the
  cross product has degree at most the sum of the two degrees, so one more
  distinct **rational** argument per nonempty span determines the identity.
* For straight pieces of degree one or two, check collinearity and order of
  the projected Bernstein controls on each clipped interval. Require the
  whole line or each original knot span to be covered once, without gaps,
  under the correct operation, role and entity. Reversals of local clocks
  are allowed, but not a reversed interval on an unchanged map.
* 208 NURBS and 80 straight pieces on blocks, 72 NURBS and 49 straight
  pieces on stations. These are counts of derived pieces, not design walls.
  The oracle also rejected 54 deliberate mutations: a removed identity and
  repeated face in each model, plus a reversed interval where present.

The old block-route nonuniform disk failed OCCT validity with STEP data
reproduced on `4b5ab790`. A surface-only change still failed integration
on two enlarged copies. [The combined fix](../../capabilities/ruled-step-gauge.md)
passed four disk controls, 28 active integration and two directed library
tests (one reserved test excluded). Against the pre-change binary with the
production sources of `e796ab1c`, models, streams and 19 STEP DATA sections
were identical. Only 16 surface and 16 curve weight lists changed on the
remaining block-route disk. The station disk is not the reference for the
block disk. Mechanical qualification, host selection through edits,
undo/redo and a prospective resource protocol are still required.

## Approved integration

The owner approved both decisions after the initial preflight. Compare
against `12040f93`. The engineering changes remain separate from the
frozen interface cost study. No fresh draw, combined performance claim,
route removal or solver promotion. The review spans the individual
capability commits, but only the aggregate PR head is to enter `main`.

- `4d10de7f`: [straight-line replay](../../capabilities/station-recipes.md#retained-axial-spans).
  Keep the original refusal control separate. Use `height_edits.py --retained`
  with the current editor probe and independent STEP reader. Ten accepted
  edits, 121 exact wall checks; the disk and plate keep 6 and 2 axial
  spans, respectively. Their new automatic choices would have been 10 and 3.
- `9829f3d6`: [oblique construction and certification](../../capabilities/oblique-pockets.md).
  The initial 7 mm output matched byte for byte and independent readback
  measured the predicted additional removal of 16 mm³ at 8 mm. The
  earlier refusal applies only to the old contract.

Reproduce the combined qualification in clean isolated worktrees, with
`EDGE_GENERALITY_BASE` set to the full base SHA. Enable `STATION_OCCT`
and a private `STATION_OUT` per worktree. Run `make check VALIDATION_NO_CACHE=1`,
`make check-published-geometry`, the directed controls above, and
`cargo test --release --locked --offline --test station_recipes --test oblique_pockets`.
Run `make check-full VALIDATION_NO_CACHE=1` from the start with no sweep
filters or resume. For its non-release Cargo steps, use opt-level 3 with
debug assertions and overflow checks enabled and debug symbols off.
Release steps use the repository profile. Record the SHA, Git tree, full
receipt and outcome on the PR instead of modifying the candidate after
qualification. A failed or partial run is never integration evidence.

## Multiblock audit

The full uncached run on `b4dca836` exited 2 after the four named sweeps,
PH and repeated curved cuts, in `edge_treatment_multiblock`. The generated
plate and second nonadjacent treatment both require a geometric certificate
for every block. The structure recognizer had a ruled-strip proof and
correctly skipped seeking a strictly positive closed-cube determinant on
a known boundary zero, but also suppressed the separate incidence-based
quotient certificate. Do not reuse the preflight or partial T3 as a pass.

Keep the closed-cube result indeterminate, and compute the independent
collapsed-face certificate whenever incidence declares exactly one such
face. No change to constructors, generated data, mechanical admission or
the two failing tests. A new analytic control has determinant
`s^3 a b h (1-v)` for 50 triangular extrusions and their scaled, cyclically
rotated and translated copies. It checks the vanishing order, quotient
bound, strip proof and rejection by the analysis gate together.

Before restarting the full gate, `cargo test --locked --offline --lib
--test edge_treatment_multiblock --test point_collapsed_face --test
edge_request_preflight --no-fail-fast` (test profile settings above) passed
526 active library cases, 10 multiblock cases, one point collapse and 21
preflight cases. The final gate remains the complete run on the new head.

## Parallel STEP readback

The earlier PH-only T3 on `4b5ab790` also failed the two multiblock tests
at the same assertion. On `c6083157` the complete multiblock target passed,
but T3 stopped in `regular_sections` at `disk_step_from_the_original_block_route`
(OCCT exit 2). The block and station tests shared a process-only STEP
filename. Both passed serially with that same executable. Delaying the
first external reader until a second write reproduced a moment mismatch:
the input of volume 6.28318530718 mm³ was replaced by a translated solid
of volume 56.54866776462 mm³. Neither run counts as qualification.

Use a new exclusive file per reader invocation, not serialization, retries
of geometry failures or a change to the comparison. The concurrent regression
waits for both writes before reading either payload. The same overlap with
the actual OCCT executable gives six distinct inputs and six correct sets of
moments. Reproduce in a fresh `STATION_OUT` with `STATION_OCCT` set and
`cargo test --locked --offline --test regular_sections -- --test-threads=2
smooth_section::`. The full gate still requires the unfiltered command above.

## Design regions and mechanical replay

`24595ecf` passed the earlier multiblock and concurrent disk controls,
then failed `host_faces_are_design_regions_under_knot_refinement`. The
ordinary region list was already shortened *before* inserting the new
knots. A partial interface plus polynomial multispan geometry can be a
layered section rather than a fitted crossing. `47c3b924` requires [crossed
wall lineage](../../capabilities/transverse-profile-cut.md#selection-across-fitting-knots)
for the latter presentation. The unmodified regression, 50 seeded
refinements and transformed copies, two cap export controls, two directed
cut checks and 50 synchronized transverse cuts passed in the focused run
on this change. T3 now includes the last generator explicitly. To check
it separately, run:
`cargo test --locked --offline --release --test perforated_section seeded_synchronized_sweeps -- --exact --ignored`.
No change to the volume, solver selection or STEP comparison tolerances.

Separate diagnostics beyond the stopped T3 exposed two independent test
prerequisites. `554664fb` makes the repository's experiment imports
explicit for the physical-solver test in a fresh interpreter. No solver or
threshold change. For the polygon support study, face ordinals identify
faces only in **one fingerprinted model**. Comparing a regenerated role
index with the published one silently assumed an unchanged partition.
The original constructor (`9942367e`) reproduced all 68 published model
hashes. The integration base (`12040f93`) reproduced all 68 models from
the stopped candidate, not all the published partitions. In particular:

| Recipe | Published blocks / interfaces | Base blocks / interfaces |
| --- | ---: | ---: |
| `seeded_convex_20` | 27 / 34 | 201 / 349 |
| `two_triangles` | 8 / 10 | 96 / 170 |

Simply feeding the two old models to the new CLI failed native audit
with `sketch_partition_replay_mismatch` on both the base and candidate.
Keep this refusal. Do not weaken the audit, supply prebuilt models or
silently route a current construction to the historical compiler.

Use `make check-inherited-corpus` (`958551a9`) for the [two mandatory
passes](../../../tests/references/support-census/README.md). Check all
68 new constructions against `12040f93`, **then** rebuild the study
compiler from Git and independently reconstruct all 68 historical models.
The original published role and pair comparisons remain mandatory.
No change to the published result, historical denominator, solver permission
or production constructor. No new sample or performance claim. The earlier
T3 remains a failure. Only the complete rerun at the final PR head can
qualify integration.
