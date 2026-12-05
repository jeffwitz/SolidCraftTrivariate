# General edge path: resumption guide

Kind: Capability (planning). Single entry point for resuming the mission
"general path for fillets and chamfers" (owner brief of 2026-12-04, lots
G0-G4). Read this file first, then only the documents it names for the task.

State of `main`: the work up to `20ab20a` (G0, G1, the wide-fan collar, the
fillet fix and the speedups) was integrated by the owner on 2026-12-04 by
fast-forward from `claude/edge-generality-sweep`. The stabilization lot
(section 4, item 1) is on `claude/stabilize-generality`. All commits carry
`[skip ci]`.

## 1. State of the lots

| Lot | State | Document |
|---|---|---|
| G0 map of constructions | done | [edge construction map](2026-12-04-edge-construction-map.md) |
| G1 generality corpus and sweep | in `main`; obligations strengthened (section 5); fingerprinted resume; T2 about 11 s; full T3 about 20 min with 6 obligations still failing, all on gen20 (P3, section 5c) | `tests/edge_generality_sweep.rs`, `tests/references/edge_generality_corpus.rs` |
| G1 follow-up: collar for wide reentrant fans | in `main`: new dividing ray plus free-connectivity fallback; 24/24 corpus bodies prepare; contract test rewritten and clearance fraction respected on the stabilization branch | [collar blocker](../blockers/2026-12-04-collar-wide-reentrant-fans.md) |
| G2 straight cap edges | design note; blocked on vertex decisions | [G2 note](2026-12-04-top-bottom-edges-design.md), [blocker](../blockers/2026-12-04-top-edge-corner-cell.md) |
| G3 vertex junctions | design note; awaiting owner decisions; no code | [G3 note](2026-12-04-vertex-junctions-design.md) |
| G4 routing and retirement | not started (no class newly covered yet) | G0 map, "Summary by lot" |

External review: [generality audit](../reviews/2026-12-04-generality-audit/README.md).
Its witnesses were rerun and pass.

## 2. Established facts (verified)

- Preparation folds only census class `V`; cap edges are never prepared and
  are refused on prepared operands with `LineageUnavailable`
  (`src/embedded_edge_edit/mod.rs:229`).
- Corpus bodies that prepare: 15/24 at `1b1c5f9` (`NoExistingDividingRay`),
  20/24 after `cee5cce`, 24/24 since the free collar (in `main`).
- At a **convex** vertex, a cap-edge treatment and a vertical-edge treatment
  remove material with a common interior near the vertex (lemma, G2 note
  section 3): their folds must share a parent. At a **reentrant** vertex the
  changed volumes have disjoint interiors; a coupling through the boundary
  is plausible but not proved.
- A regular prepared corner map with q = 2 on the three creases exists
  (audit section 3; G3 note, structure A).
- The nearly flat corner fan admits a local collar with fixed outer edges;
  the free collar finds one (`nearly_flat_corner_cell_uses_the_free_collar`).
- Admissible treatment sizes depend on the planner partition: on gen07, a
  reentrant edge of a 12 mm hole refuses a 1/4 mm fillet
  (`SizeExceedsLocalLimit`, monotone).

## 3. Decisions pending from the owner

| ID | Decision | Where |
|---|---|---|
| O1 | Closed: the owner integrated the wide-fan collar into `main`; the contract test now requires an explicit, certified admission | collar note |
| O2 | Vertex structure: A (regular corner fold, recommended) or B (collapsed mitre) | G3 note |
| O3 | Coupled reconstruction of shared parents (changes the vertical-edge transaction) | G3 note, "Shared parent" |
| O4 | Target geometry at reentrant vertices (TK added/removed fillets; TT extended past the vertex) | G3 note, table |
| O5 | Unequal fillet radii at a junction: refused in the first lot as a scope choice, or studied | G3 note |
| O6 | Fold allocation `size = η × certified clearance` instead of fractions of the local cell | section 4, P3 |
| O7 | Implemented as recommended by the second review, to be confirmed by integration: parents outside the prepared columns are byte-identical or exact basis enrichments (same id, refined basis, same map by an independent interpolation oracle) | `tests/embedded_edge_preparation.rs` |

## 4. Work items, in order

Follows the audit plan (its section 8). Items 1 and 2 need no owner
decision; 3 and 4 need O2-O4.

1. **Contracts and test loop.**
   - Fix the pre-existing red test: `floor_basis` (`77e99f9`) degree-elevates
     and refines pocket supports with an exact identity of the map; the test
     (`45673c7`) still demands byte identity for them. Separate "explicitly
     enriched supports" (same map and identity) from untouched parents (same
     bytes). Needs O7.
   - Strengthen the sweep: done (section 5).
2. **Collar with free residual connectivity** (P2): done
   (`src/embedded_edge_templates/free_collar.rs`). Open: report the fold
   size actually allocated, which item 6 needs.
3. **Vertex structure A** (P1). Fit the audit map to the neighbourhood;
   write control updates for K alone, T alone, two chamfers, convex
   equal-radius TT; certificates. Code: `src/embedded_edge_prepare/`,
   `src/nurbs_fold_edit/`.
4. **Coupled transaction** for the first proved class, as described in the
   G3 note ("Shared parent"). Code: `src/embedded_edge_edit/`.
5. **G2 routine parts**: oblique-end fold layers and chain section template
   (G2 note sections 1-2, independent of O2).
6. **Allocation (P3)**: `h = η · d` with `d` a certified clearance, chain
   minimum, separate reporting of physical, support, certificate and
   arithmetic limits. A monotone guarantee for all `0 < r ≤ R` needs a
   proof; a size sweep only detects regressions.
7. **Qualification**: full T3 sweep in resumable batches, then SolidCraft.

## 5. G1 sweep obligations

Strengthened after the audit (item 1, done):

- `q` is reported before preparation (per segment, from the source census)
  and after preparation (per edge: `q2` when every fold segment has its
  crease at an interior knot of an existing parent, else `unprepared`).
  Every edge of an admitted class in a prepared body must be `q2`.
- Every operation (fillet, chamfers (s,s), (s,2s), (2s,s)) must be accepted
  at the smallest size of the sweep on every admitted edge.
- Replacement at the smallest size is mandatory: chamfer then fillet equals
  the direct fillet on every parent, with unchanged identities, degrees and
  lattice sizes.
- Also asserted: no certificate refusal, size-monotone admission, exact
  replay, atomic refusal of an oversized request.
- Each body appends its per-class records to
  `build/edge-generality/<label>.log`; `EDGE_SWEEP_RESUME=1` skips the
  completed bodies and reproduces the same report.

Checked: the T2 report is identical after a resumed run, and declaring a
cap class admitted makes the sweep fail on the q = 2 obligation.

Not asserted: a body whose preparation is refused is counted, with its
code, as refusals of all its edges (`Preparation::...`); it does not fail
the sweep. With the free collar no corpus body is refused.

## 5b. Development speed

Measured on gen07 (80 prepared parents), release build:

| Step | Before | After |
|---|---|---|
| Preparation of the body | 4.15 s | 1.54 s |
| of which boundary-lineage inheritance | 3.14 s | (bounding-box prefilter) |
| Edit with all exact certificates (`construct`) | 0.21 s | 0.21 s |
| One public `treat_edges` transaction (replays the preparation) | 4.0 s | 1.6 s |
| T2 generality sweep | 43 s | 16 s |

Exact certificates were never the bottleneck. The time went into replaying
the preparation on every transaction, and inside it into comparing every
new boundary face with every coplanar source face. Two lossless changes:

- `nurbs_body::lineage::inherit_planar` skips source faces whose exact
  corner boxes are strictly disjoint from the new face (their intersection
  area is exactly zero). The prepared envelopes of seven corpus bodies are
  byte-identical before and after (`dump_prepared_operands`).
- `AuthenticatedEdgeSession` is clonable and has `construct`, the same
  construction, certificates and envelope as `treat_edges` without a second
  replay and without the host projection of `apply`. The sweep
  authenticates once per body. On every edge it also sends one request
  through `treat_edges` and requires the same envelope or code; the replay
  audit, replacement and atomic refusal still use the public entry.

Build and run, measured on 8 cores:

| Item | Before | After |
|---|---|---|
| Rebuild of a test after editing one source file, `release` | about 2 min 30 s | unchanged (tiers T2/T3) |
| Same with `--profile iter` (incremental, 256 codegen units) | | about 11 s |
| T2 sweep runtime, `release` vs `iter` | 15.1 s | 14.8 s |
| T2 sweep with parallel bodies | 15 s | 11 s |

`[profile.iter]` in `Cargo.toml` keeps the release optimization level and
only changes incremental compilation and codegen units; use it for the
development loop (`cargo test --profile iter ...`). The generality sweep
runs bodies on parallel workers (`EDGE_SWEEP_THREADS`, default: available
parallelism); the report is sorted and identical to the sequential one.

Rules for fast iteration (no check removed):

1. Profile before optimizing: `edge_transaction_timing` prints the split.
2. Explore geometry in exact or floating Python scripts first (as the audit
   did); implement in Rust only what survives.
3. Iterate with `--profile iter` on one case (`EDGE_SWEEP_CASES=6` with the
   full sweep), then the T2 sweep, then the touched test files; run the
   complete files and `make check-integration` once, at the end of a lot.
5. Do not run long campaigns while iterating; they take the cores.
4. Use a target directory private to the worktree, and never run a test
   while another command rebuilds the same target with modified sources.

## 5c. Findings of the strengthened sweep (open)

- **Fillet certificate on unbalanced reentrant folds (fixed on the branch).**
  The interrupted full sweep before the fix (19/24 bodies; log kept as
  `build/edge-generality/full-before-fillet-fix.log`) found one pattern
  only: fillets refused with `CertificateNegative` on reentrant vertical
  edges (hole or outline) of gen06, gen14, gen15, gen16 and gen17, while
  chamfers passed. Cause on gen06: the fillet contact knots came only from
  the one-sided derivative ratio (here `u = 1/2`), so the inner point of a
  contact at 1/32 mm lay about 3.4 mm from the corner and the span next to
  the crease had a reflex corner. The chamfer already guards this case.
  `nurbs_fold_edit` now retries a fillet whose certificate fails with
  contact-fraction knots and homogeneous middle tail controls that keep the
  contact derivatives exactly continuous (C1 in homogeneous coordinates).
  Fillets accepted before are unchanged. Regression:
  `tests/nurbs_fold_edit.rs::unbalanced_concave_fold_accepts_small_fillets`
  (fails on the previous revision). The full rerun confirmed that gen14,
  gen15, gen16 and gen17 are fixed as well.
- **Full sweep after the fillet fix** (24 bodies, parallel, 22 min, release):
  no certificate refusal remains. Acceptance over sizes 1/64 to 4 units:
  vertical convex outline 76.9 % (124 edges), reentrant hole 54.0 % (68),
  reentrant outline 57.2 % (20); refusals are size limits except 10
  `ArithmeticOverflow` (gen11, gen15, gen18, gen19) and one
  `InteractionWithFeature`. Every admitted edge has q = 2 after preparation.
  Seven obligations still fail:
  - gen20, two convex outline edges of the hexagon: fillet and one chamfer
    refused with `SizeExceedsLocalLimit` at 1/64 mm; the prepared fold is
    smaller than that. Allocation problem P3 (owner decision O6).
  - gen19, one reentrant hole edge: chamfer (s, 2s) refused with
    `ArithmeticOverflow` at 1/64 mm (i64 storage). Fixed, see below.
  Pocket vertical edges are prepared with q = 2 but refused
  (`InteractionWithFeature`, `LineageUnavailable`): the floor termination is
  qualified only for a simple rectangular pocket; separate class.
- **Exact arithmetic of chamfer knots (fixed on `claude/exact-arithmetic-robustness`).**
  All ten `ArithmeticOverflow` refusals of the full sweep (gen11, gen15,
  gen18, gen19) were chamfers refused with `Parent(CoefficientOverflow)` in
  `nurbs_fold_edit`. Diagnosis on gen19 (chamfer (s, 2s) at 1/64 mm): the
  stored source net needs 38 bits; `chamfer_partition` produced the contact
  knot 15161506067/15272357046 (34-bit numerator and denominator); its
  insertion produced 70-bit normalized controls, beyond i64. The existing
  global LCM/GCD normalization was not the issue, and no intermediate store
  overflowed while the final net would fit: the knot value itself carried the
  denominators. The chamfer knots are constrained only by inequalities
  (material-side widths, split in `(lo, hi)`), so the fallback replaces the
  split and the total width by the simplest rationals of closed
  subintervals strictly inside those constraints
  (`exact::simplest_rational_between`, Stern-Brocot). It runs only after a
  `CoefficientOverflow`; other chamfers keep their output. The four bodies
  then pass every obligation (no violation; only size limits). Regression:
  `tests/nurbs_fold_edit.rs::chamfer_knots_with_overflowing_denominators_use_simplest_rationals`
  (exact gen19 fold section; fails on the previous revision).
- **Full sweep after the chamfer-knot fix** (`4c37dd3`, 24 bodies, release,
  20 min): no certificate refusal and no `ArithmeticOverflow` remain.
  Acceptance: vertical convex outline 77.0 %, reentrant hole 54.6 %,
  reentrant outline 57.2 %; refusals are size limits except one
  `InteractionWithFeature`. Six obligations still fail, all on the two
  convex hexagon edges of gen20 (fold capacity below 1/64 mm, problem P3).
  Release checks at `4c37dd3`: library `exact::` 31 and `embedded_edge` 16
  pass, `tests/nurbs_fold_edit.rs` 7, `embedded_edge_operations` 13 (1
  ignored), `make check-integration` passes.
- **P3 fold allocation (branch `claude/p3-fold-allocation`).** Folds are
  prolonged along straight boundary rays across planner junctions. gen20
  goes from six violations to one; acceptance rises in the three admitted
  classes. Remaining: sliver cells on the bisector of gen20's acute
  vertices (planner) limit one vertex to 1/16 mm and force an asymmetric
  fold at the other, where a 1 mm fillet fails its certificate. See
  [P3 note](2026-12-05-p3-fold-allocation.md), section 6.
- **P3 planner corner supports (branch `claude/p3-fold-allocation`).** The
  planner reserves a triangular support at convex outline corners and drops
  redundant automatic bridges; capacity at corners is an admissibility
  condition (an improvement with fallback, not yet a guarantee). gen20
  acute vertices accept every operation from 1/64 to 2 mm (public entry at
  1/2, 1, 2 mm). Full sweep of the final code in progress; limits in the
  P3 note, section 7.
- **Host projection budget.** `AuthenticatedEdgeSession::apply` projects
  the result for SolidCraft through a temporary conforming view limited to
  4096 cells; on gen06 (216 parents) it refuses with `LineageUnavailable`
  although the native edit succeeds. Larger bodies will need a direct
  multispan projection before host integration.

## 6. Commands

```sh
# T2 sweep (about 43 s) and corpus inventory (about 4 min)
cargo test --release --test edge_generality_sweep edge_generality_sweep_t2 -- --exact --nocapture
cargo test --release --test edge_generality_sweep edge_generality_corpus_inventory -- --exact --nocapture
# Full sweep (T3, hours; report build/edge-generality/full.txt,
# incremental log build/edge-generality/full.log)
cargo test --release --test edge_generality_sweep edge_generality_sweep_full -- --exact --ignored --nocapture
# Resume an interrupted full sweep
EDGE_SWEEP_RESUME=1 cargo test --release --test edge_generality_sweep edge_generality_sweep_full -- --exact --ignored --nocapture
# Collar unit tests, template and preparation files
cargo test --release --lib embedded_edge_templates
cargo test --release --test embedded_edge_templates
cargo test --release --test embedded_edge_preparation
# Audit witnesses
python3 -I docs/reviews/2026-12-04-generality-audit/collar_counterexample.py
python3 -I docs/reviews/2026-12-04-generality-audit/verify_corner_map.py
make check-integration
```

Use a target directory private to the worktree when another worktree builds
a different revision (`CARGO_TARGET_DIR=<worktree>/target`); a shared one
produced a stale-library run (collar blocker, "Build hygiene").

Expected red test: `edge_generality_sweep_full` (T3) while the six gen20
obligations of section 5c remain. On the stabilization branch the collar
contract test and the named-source preparation test are green.

## 7. Corrections made after the audit

Earlier versions of these notes (at `bad7788`) stated three things that
were wrong or unproved; they are corrected in place:

1. "No local collar with fixed outer edges exists" for the nearly flat
   fan: refuted by the audit witness.
2. G3 junction table: conic mitres were claimed for TK at every vertex
   (false at reentrant vertices), and unequal radii were declared not
   rational (unfounded: the intersection is singular).
3. Structure A was presented as a hypothesis; its prepared map is proved.

A planner minimum-angle contract, proposed earlier as a fix for P2, is
withdrawn (audit section 5).
