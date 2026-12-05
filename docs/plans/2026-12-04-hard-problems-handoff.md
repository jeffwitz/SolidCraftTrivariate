# General edge path: resumption guide

Kind: Capability (planning). **Single entry point** for resuming the mission
"general path for fillets and chamfers" (owner brief of 2026-12-04, lots
G0-G4, then P3). Read this file after `docs/STATUS.md`, then only the
documents named here for the task at hand. Rewritten on 2026-12-05 so that
a session with no prior context can resume.

## 0. Where things are

- P3 was integrated in `main` through `8d1e0bf`: the planner corner
  supports (`0a3f30c`) and the reception fixes of the second review (exact
  capacity predicate, extended public regression, documentation, harness
  files), integrated by fast-forward on 2026-12-05.
- Commits carry `[skip ci]`; CI is manual. The owner integrates by
  fast-forward of `origin/main` on request.
- Owner rules that change how to work (both in `docs/decisions/`):
  - **No backward compatibility during development**
    (`2026-12-05-no-backward-compatibility.md`): change formats and
    algorithms directly; regenerate fixtures; no version keys or legacy
    paths.
  - **Treatment supports are planned before the partition**
    (`2026-12-05-planner-treatment-supports.md`): automatic construction
    lines may be reorganised, auxiliary rational points are allowed,
    treatment capacity comes before the block count.
- External reviews: [generality audit](../reviews/2026-12-04-generality-audit/README.md)
  (witnesses rerun, pass). Later reviews were received as messages; their
  findings are integrated in the notes listed below.

## 1. State of the lots

| Lot | State | Document |
|---|---|---|
| G0 map of constructions | done | [edge construction map](2026-12-04-edge-construction-map.md) |
| G1 generality corpus and sweep | done; strengthened obligations (section 4); parallel and resumable with a fingerprint | `tests/edge_generality_sweep.rs`, `tests/references/edge_generality_corpus.rs` |
| Collar for wide reentrant fans | done: new dividing ray, then free-connectivity collar; 24/24 corpus bodies prepare | [collar note](../blockers/2026-12-04-collar-wide-reentrant-fans.md) |
| Fillet on unbalanced reentrant folds | done (contact-fraction knots fallback, exact C1) | section 3 |
| Chamfer-knot arithmetic | done (simplest admissible rationals fallback) | section 3 |
| P3 fold allocation | done for convex outline corners: planner corner supports; fold prolongation kept as fallback | [P3 note](2026-12-05-p3-fold-allocation.md), [capability](../capabilities/planner-corner-supports.md) |
| G2 straight cap (top/bottom) edges | design note only; blocked on vertex decisions O2-O4 | [G2 note](2026-12-04-top-bottom-edges-design.md), [blocker](../blockers/2026-12-04-top-edge-corner-cell.md) |
| G3 vertex junctions | design note only; awaiting O2-O5 | [G3 note](2026-12-04-vertex-junctions-design.md) |
| G4 routing and retirement | not started | G0 map, "Summary by lot" |

## 2. Decisions

Closed: O1 (wide-fan collar admitted, contract test rewritten), O6
(allocation: superseded by the planner-supports decision), O7 (parents
outside prepared columns are byte-identical or exact basis enrichments,
checked by an independent interpolation oracle in
`tests/embedded_edge_preparation.rs`), backward compatibility (none).

Pending from the owner, all in the [G3 note](2026-12-04-vertex-junctions-design.md):

| ID | Decision |
|---|---|
| O2 | Vertex structure: A (regular 2×2 corner fold, recommended, map proved) or B (collapsed mitre) |
| O3 | Coupled reconstruction of parents shared by several folds |
| O4 | Target geometry at reentrant vertices (added meets removed fillet; TT strips past the vertex) |
| O5 | Unequal fillet radii at a junction: refuse in a first lot, or study |

## 3. Verified facts and fixes (with the regressions that hold them)

- **Classes.** Only census class `V` (vertical edges) is prepared and
  admitted. Cap (top/bottom) edges, curved hole rims, pocket-floor edges
  and pocket vertical edges are refused on prepared operands
  (`LineageUnavailable` or `InteractionWithFeature`).
- **Collar.** Wide reentrant fans with no existing dividing ray get a new
  ray, then the free collar (parallelogram folds and a convex
  quadrangulation of the rest without new points)
  (`src/embedded_edge_templates/collar.rs`, `free_collar.rs`; tests
  `wide_reentrant_fans_get_a_new_dividing_ray`,
  `nearly_flat_corner_cell_uses_the_free_collar`,
  `an_unrepresented_dividing_ray_is_not_silently_admitted`). The free
  collar respects `collar_clearance_fraction` and reports `fold_scale`.
- **Fillet fallback.** A fillet whose certificate fails is rebuilt with
  contact-fraction knots and homogeneous middle tail controls (exact C1)
  (`src/nurbs_fold_edit/profile.rs`;
  `unbalanced_concave_fold_accepts_small_fillets`).
- **Chamfer fallback.** A chamfer whose knots overflow i64 storage is
  rebuilt with the simplest admissible rationals
  (`exact::simplest_rational_between`;
  `chamfer_knots_with_overflowing_denominators_use_simplest_rationals`).
- **Fold prolongation.** A corner fan's boundary ray is prolonged across
  planner junctions on a straight outline while it is shorter than a
  quarter of the other ray (`src/embedded_edge_prepare/extension.rs`,
  `prepare_extended_collar`). Now a fallback: gen20 no longer exercises it
  and it has no dedicated regression.
- **Planner corner supports.** Triangular supports at convex outline
  corners and no redundant automatic bridges; capacity replaces a starved
  candidate when the supported one is admissible (improvement with
  fallback, not a guarantee) (`src/sketch_corner_supports.rs`,
  `src/sketch_layers.rs`; unit tests in `sketch_corner_supports`,
  `acute_vertices_accept_usual_sizes_through_the_public_entry`). Limits:
  grid representability for scale invariance, full-width bridges of nearby
  contours, convex outline corners only.
- **Speed.** Lossless: boundary-lineage prefilter, clonable
  `AuthenticatedEdgeSession::construct`, `[profile.iter]`, parallel sweep.
  A test rebuild takes about 11 s with `--profile iter`.
- **Host projection budget.** `AuthenticatedEdgeSession::apply` (SolidCraft
  path) projects through a temporary conforming view limited to 4096 cells;
  it refuses on bodies of about 200 parents although the native edit
  succeeds. Needed before host integration of large bodies.

## 4. G1 sweep obligations

For every admitted edge (vertical classes): q = 2 after preparation; every
operation (fillet, chamfers (s,s), (s,2s), (2s,s)) accepted at the smallest
size `unit/64`; no certificate refusal; admission consistent with monotonicity
at the discrete tested sizes; mandatory
replacement equal to the direct construction; exact replay; atomic refusal
of an oversized request; session result equal to the public entry. Every
corpus body must build and prepare. Violations are collected; the sweep
fails at the end if any. Each body appends to
`build/edge-generality/<label>.log`, which starts with a fingerprint of the
sources and configuration; `EDGE_SWEEP_RESUME=1` resumes only with the
same fingerprint. These sampled sizes do not prove an admissible interval
or monotonicity between the tested points.

## 5. Next steps

1. P3 remaining limits, only on concrete counterexamples: reentrant corner
   supports (hole corners, inner outline corners); one-sided or chosen
   bridges when a nearby contour's bridge crosses a support.
2. Host: direct multispan projection (lift the 4096-cell view budget),
   then the SolidCraft path for the new geometries.
3. G2/G3 after the owner's decisions O2-O5 (vertex structure A, coupled
   reconstruction), starting with convex equal-radius junctions.
4. Pocket vertical edges and other floor terminations: separate class.

## 6. Validation record

| Revision | What | Result |
|---|---|---|
| `4c37dd3` | release: `exact::` 31, `embedded_edge` 16, fold 7, operations 13, check-integration; full sweep | pass; sweep: 6 obligations on gen20 |
| `37d91d8` | fold prolongation, full sweep (iter) | 1 obligation (gen20 1 mm fillet) |
| intermediate supports (lattice multiples) | full sweep (iter) and module files | no violation; 78.5 / 55.3 / 61.2 % |
| `0a3f30c` | `sketch` 38, `embedded_edge` 16, preparation 8, fold 7, templates 5, operations 13, T2 | pass; full sweep: see below |
| `f0c45e5` | support unit tests 6; public regression at 1/2, 1, 2 mm (204 s) | pass |
| Housekeeping worktree, based on `da8cf7a` | Active notes, diagnostic-test names and worktree-private Cargo target selection; geometric construction unchanged | Focused harness and source-comparison checks below; no Rust campaign rerun |

Full sweep of `0a3f30c` (fingerprint `146f3a4665d5e5e1`, iter profile,
25 min): **no violation**; acceptance vertical convex outline 78.4 %
(124 edges), reentrant hole 55.7 % (68), reentrant outline 61.2 % (20);
refusals are size limits except one `InteractionWithFeature`. T2 on
`f0c45e5` passes.

Housekeeping checks on the worktree based on `da8cf7a`: `git diff --check`,
the generality policy self-test (14 cases), the ratchet against `da8cf7a`,
and the nine build commands printed by `make -n check-integration
CHECK_PLUGIN=1` in two temporary-worktree configurations pass their path
checks. These cover paths containing spaces and target-directory overrides;
they do not execute Cargo. The manual-CI base guard passes four cases.
The local script still detects an uncommitted forbidden addition when the
base equals HEAD.
A comparison of production Rust finds only comments, a private-helper
rename and removal of an unused binding; geometric construction is
unchanged. Regression-test names are clarified with their thresholds and
assertions preserved. Rust and Cargo are unavailable in this environment,
so this lot has no new Rust compilation, T2 or full-sweep result. The
geometry evidence above remains attached to its original revisions.

Rust reception of `615660e` (Claude, iter profile unless stated):
`cargo fmt --check`, library `sketch` 39,
`acute_outline_vertices_keep_nontrivial_prepared_rails`, T2 sweep, and
`make check-integration` (release, 7 min 24 s) pass; `make -n check-dev`
resolves `--target-dir` to the worktree's own `target/`. No full sweep was
rerun: the production diff changes no computation.

## 7. Commands

```sh
# Development loop (about 11 s per rebuild)
cargo test --profile iter --test edge_generality_sweep edge_generality_sweep_t2 -- --exact
EDGE_SWEEP_CASES=20 cargo test --profile iter --test edge_generality_sweep edge_generality_sweep_full -- --exact --ignored --nocapture
# Diagnostics (ignored tests in tests/edge_generality_sweep.rs)
EDGE_FILTER=outline EDGE_TIMING_CASE=20 cargo test --profile iter --test edge_generality_sweep print_vertical_edge_outcomes -- --ignored --nocapture
EDGE_TIMING_CASE=20 cargo test --profile iter --test edge_generality_sweep print_exact_fold_sections -- --ignored --nocapture
EDGE_VERTEX=0,12 EDGE_TIMING_CASE=20 cargo test --profile iter --test edge_generality_sweep print_source_fan_at_vertex -- --ignored --nocapture
cargo test --profile iter --test edge_generality_sweep edge_transaction_timing -- --ignored --nocapture
# Full sweep (about 21 min on 8 cores; report build/edge-generality/full.txt)
cargo test --release --test edge_generality_sweep edge_generality_sweep_full -- --exact --ignored --nocapture
# Touched module files and tier T2
cargo test --profile iter --lib sketch
cargo test --profile iter --lib embedded_edge
cargo test --profile iter --test embedded_edge_preparation
cargo test --profile iter --test nurbs_fold_edit
cargo test --profile iter --test embedded_edge_templates
cargo test --profile iter --test embedded_edge_operations   # about 11 min
make check-integration
```

Use a Cargo target directory private to each worktree, and never edit
sources while a test command of the same worktree is running: shared
targets and concurrent edits produced mixed or stale results in this mission.
The routine Make targets use an explicit `CARGO_DEV_TARGET_DIR` first,
otherwise `CARGO_TARGET_DIR` when set, otherwise the worktree's `target/`.
An explicit override must also remain private to that worktree. Validation
receipts stay under the common Git directory; their source and command
fingerprints govern reuse. See [validation cadence](../validation.md).

## 8. Corrections recorded during the mission

- "No local collar with fixed outer edges exists" for the nearly flat fan:
  refuted by the audit witness; the free collar now finds one.
- G3 junction table: TK mitres are not conics at reentrant vertices;
  unequal radii were wrongly declared non-rational.
- G2 lemma: the overlap argument holds at convex vertices only.
- The sliver cells of gen20 come from two nearly coincident automatic
  bridges (12 mm and 12.109 mm), not from a guide through the hole centres.
- The corner capacity test first squared i128 products and could overflow;
  it is now linear and exact.
- A full sweep was first reported for the supports before its final
  version; results are now tied to revisions (section 6).
