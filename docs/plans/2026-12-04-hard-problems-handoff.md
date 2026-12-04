# General edge path: resumption guide

Kind: Capability (planning). Single entry point for resuming the mission
"general path for fillets and chamfers" (owner brief of 2026-12-04, lots
G0-G4). Read this file first, then only the documents it names for the task.

Branch: `claude/edge-generality-sweep`, based on `origin/main` `1b1c5f9`.
Nothing is merged into `main`. All commits carry `[skip ci]`.

## 1. State of the lots

| Lot | State | Document |
|---|---|---|
| G0 map of constructions | done | [edge construction map](2026-12-04-edge-construction-map.md) |
| G1 generality corpus and sweep | done for T2; full T3 run never completed; sweep has known weaknesses (section 5) | `tests/edge_generality_sweep.rs`, `tests/references/edge_generality_corpus.rs` |
| G1 follow-up: collar for wide reentrant fans | partial fix committed; one contract test pending owner approval; 4 bodies still refused | [collar blocker](../blockers/2026-12-04-collar-wide-reentrant-fans.md) |
| G2 straight cap edges | design note; blocked on vertex decisions | [G2 note](2026-12-04-top-bottom-edges-design.md), [blocker](../blockers/2026-12-04-top-edge-corner-cell.md) |
| G3 vertex junctions | design note; awaiting owner decisions; no code | [G3 note](2026-12-04-vertex-junctions-design.md) |
| G4 routing and retirement | not started (no class newly covered yet) | G0 map, "Summary by lot" |

External review: [generality audit](../reviews/2026-12-04-generality-audit/README.md).
Its witnesses were rerun and pass.

## 2. Established facts (verified)

- Preparation folds only census class `V`; cap edges are never prepared and
  are refused on prepared operands with `LineageUnavailable`
  (`src/embedded_edge_edit/mod.rs:229`).
- Before `cee5cce`, 9/24 corpus bodies refused preparation
  (`NoExistingDividingRay`); after, 20/24 prepare; gen13, gen14, gen16,
  gen19 refuse with `BudgetExceeded`.
- A cap-edge treatment and a vertical-edge treatment always share material
  near their common vertex (lemma, G2 note section 3). A shared parent at
  the vertex is therefore required.
- A regular prepared corner map with q = 2 on the three creases exists
  (audit section 3; G3 note, structure A).
- The fan of `nearly_flat_corner_cell_refuses` admits a local collar with
  fixed outer edges (audit witness); the current refusal is a limit of the
  search connectivity.
- Admissible treatment sizes depend on the planner partition: on gen07, a
  reentrant edge of a 12 mm hole refuses a 1/4 mm fillet
  (`SizeExceedsLocalLimit`, monotone).

## 3. Decisions pending from the owner

| ID | Decision | Where |
|---|---|---|
| O1 | Collar contract test: approve admission with a certified new dividing ray, or revert `cee5cce` | collar blocker |
| O2 | Vertex structure: A (regular corner fold, recommended) or B (collapsed mitre) | G3 note |
| O3 | Coupled reconstruction of shared parents (changes the vertical-edge transaction) | G3 note, "Shared parent" |
| O4 | Target geometry at reentrant vertices (TK added/removed fillets; TT extended past the vertex) | G3 note, table |
| O5 | Unequal fillet radii at a junction: refused in the first lot as a scope choice, or studied | G3 note |
| O6 | Fold allocation `size = η × certified clearance` instead of fractions of the local cell | section 4, P3 |
| O7 | `all_thirty_named_sources_prepare_without_refusals` (red on `main`): which supports count as "unaffected" | section 4, item 1 |

## 4. Work items, in order

Follows the audit plan (its section 8). Items 1 and 2 need no owner
decision; 3 and 4 need O2-O4.

1. **Contracts and test loop.**
   - Fix the pre-existing red test: `floor_basis` (`77e99f9`) degree-elevates
     and refines pocket supports with an exact identity of the map; the test
     (`45673c7`) still demands byte identity for them. Separate "explicitly
     enriched supports" (same map and identity) from untouched parents (same
     bytes). Needs O7.
   - Strengthen the sweep (section 5).
2. **Collar with free residual connectivity** (P2). Choose the two folded
   cells from geometry, then quadrangulate the transition between their
   inner polyline and the fixed outer chain by predicates. Acceptance in the
   collar blocker. Code: `src/embedded_edge_templates/collar.rs`.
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

## 5. Known weaknesses of the G1 sweep (to fix in item 1)

- `q` is read from the source census, before preparation; it must also be
  measured after preparation (target: q = 2 for every prepared edge).
- An admitted edge passes if any operation at any size is accepted; require
  an acceptance per operation at the smallest size.
- Replacement is skipped silently when either initial operation is refused;
  make it mandatory on edges where both are expected.
- The full run is not resumable and takes hours on 200-parent bodies; write
  an incremental log per body.

## 6. Commands

```sh
# T2 sweep (about 41 s) and corpus inventory (about 4 min)
cargo test --release --test edge_generality_sweep edge_generality_sweep_t2 -- --exact --nocapture
cargo test --release --test edge_generality_sweep edge_generality_corpus_inventory -- --exact --nocapture
# Full sweep (T3, hours; output in build/edge-generality/full.txt)
cargo test --release --test edge_generality_sweep edge_generality_sweep_full -- --exact --ignored --nocapture
# Collar unit tests, template and preparation files
cargo test --release --lib embedded_edge_templates
cargo test --release --test embedded_edge_templates
cargo test --release --test embedded_edge_preparation
# Audit witnesses
python3 -I docs/reviews/2026-12-04-generality-audit/collar_counterexample.py
python3 -I docs/reviews/2026-12-04-generality-audit/verify_corner_map.py
make check-integration
```

Expected red tests on this branch: the collar contract test (O1) and the
named-source preparation test (pre-existing on `main`, O7).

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
