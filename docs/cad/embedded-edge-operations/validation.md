# Native NURBS embedded-edge integration

Kind: Capability. Work authorized on `codex/nurbs-curved-edge-treatments`,
continuing published `1139d70`; no merge into `main` and no automatic CI run.
This report distinguishes native preparation, admitted edge treatments and
the still-unqualified three-dimensional termination/host work.

## What is now authoritative

The editable volume is a `NurbsVolume` parent with three exact knot vectors,
degrees and positive homogeneous controls. A `NurbsBody` stores those parents,
oriented partial interfaces, design-boundary regions and embedded design edges.
Bezier cells are derived for proof and interchange. They are never substituted
for the persistent parent list by an accepted native treatment.

Preparation is an explicit, material-preserving topology operation. It uses
the complete incident material fan, prepares folded pairs and assembles their
exact tensor parents. Subsequent fillets/chamfers edit only the selected
prepared parents. Parent identity and count remain unchanged throughout every
accepted sequence and replacement. Other parents remain byte-identical.

The public entry remains `edge_ops::treat_edges`. The native operand envelope
records its immutable source, preparation policy, canonical body and edit
history. Audit rebuilds that complete body. Replacing a prior chamfer starts
from that edge's prepared source and preserves edits on the other edges;
its reported volume change is relative to the preceding edited state.

Both profiles use degree two and the same contact-knot multiplicities.
Replacement changes controls and weights, not the degree, knots, shape or
parent identity. Circular contacts also satisfy exact homogeneous derivative
identities. This effective geometric smoothness does not qualify an IGA field
space. The internal crease is removed only when exact whole-parent knot
removal succeeds; the retained-crease variant remains necessary otherwise.

## Observed geometry and size

The census contains 80 sources: 50 generated perforated plates and 30 named
sources. The material valence reaches five; counting only exposed faces would
miss the intermediate sectors. T1, T2 and the complete-fan collar address
those configurations under explicit planar predicates.

The named plate is 40 x 40 x 12 mm with a radius-5 circular bore. The actual
stored-map sequence is retained in [named-sequence.json](named-sequence.json).
The first request is an asymmetric chamfer with setbacks 1/64 and 1/128 mm,
the next two are radius-1/4 fillets on distinct edges, and the final request
replaces the first chamfer with a radius-1/64 fillet.

| State | Persistent parents | Extracted spans | Controls | Canonical envelope bytes |
| --- | ---: | ---: | ---: | ---: |
| Prepared | 44 | 48 | 408 | 95,636 |
| First chamfer | 44 | 50 | 432 | 96,890 |
| Second edge, fillet | 44 | 52 | 456 | 97,939 |
| Third edge, fillet | 44 | 54 | 480 | 99,088 |
| Replace first chamfer with fillet | 44 | 54 | 480 | 99,418 |

The source has 38 Bezier cells before preparation. The 44 prepared NURBS
parents are a deliberate initial layout; they do not grow with the edits.
The bytes include the immutable source and complete operation history, not
just the current controls. Final growth is 3,782 bytes (about 4%). The old
34 -> 181 -> 428 kB sequence motivated the work but is not a controlled
like-for-like benchmark: representation, operations and allocation differ.

A single rectangular section uses five prepared parents; treating all four
corners and replacing an edit preserves those same five parents under six
rigid/scaled placements. Initial compaction is not optimal on all sources:
the named blind pocket goes from 9 source cells to 65 prepared parents, and
the two-hole pocket from 62 to 190. Those larger counts belong to preparation,
not to a hidden split during treatment, and remain an explicit optimization
opportunity. Temporary conforming STEP views may have still more cells.

## Qualification evidence

| Layer | Witness and result |
| --- | --- |
| N1 | 8 tests; 60 generated parents; exact insertion, elevation, evaluation and extraction; invalid/storage refusals |
| N2 | 8 tests; 50 generated interfaces, all eight orientations and partial regions; unilateral insertion leaves the neighbor unchanged |
| N3 compatibility view | 9 tests; 50 bodies; exact parent-domain provenance, unchanged canonical body and independent final-cell gauges |
| Folded-parent edit | 5 tests; 200 local edits, common-basis replacement and complete contact-derivative identities |
| Generated preparation | 50/50 perforated source plates |
| Named preparation | 30/30, including all 12 pocket sources previously refused |
| Axial preparation | 50 generated pocket columns in six proper placements; exact independent rational volumes, fixed floor parents and source layer planes; two atomic refusals and three unit tests |
| Public repeated edits | 50/50 sources, 200 accepted transactions: three distinct edges and replacement, unchanged unselected parents, actual-map volume checks and exact replay |
| Other public witnesses | Five-parent rectangle, concave material addition, nonorthogonal rational metric, asymmetric face order, altered controls/knots/history and invalid requests |
| Public multilayer witness | 12/12 outer through-layer fillets accepted with fixed parents; locally valid pocket fillets refused on exactly two changed floor traces, without changing the preceding envelope |
| Independent STEP preparation | Source and prepared states, three rereads each: 6/6 valid closed solids |
| Independent STEP operations | Five states, three rereads each: 15/15 valid closed solids |

The 50 complete workflows are in [multiblock-50.json](multiblock-50.json).
Their prepared-parent counts range from 12 to 88, unchanged within each
sequence. The largest independently integrated volume discrepancy is
`1.1059455573558807e-8 mm^3`, within the existing scale-aware test bound.
No requested radius is searched or reduced after a refusal to make a case
pass: witness sizes are fixed from the prepared geometry before the call.
The [size histogram](witness-sizes.json) records all 150 initial edge
selections: 1/512 to 2 mm, with median 1/4 mm. These are conservative witness
radii or first chamfer setbacks, not measured maximum admissible sizes.
In particular, the smallest allocations show why L8 remains necessary.

The [strict named preparation report](../embedded-edge-preparation/named-axial-30-of-30.json)
has maximum independent before/after volume difference
`1.8917489796876907e-10 mm^3`. The failed intermediate 41/50 storage campaign
and historical 18/30 named inventory remain separately archived. Neither
failed gate has been relabeled as a pass.

The [STEP operation report](../embedded-edge-preparation/public-operations-step-oracle.json)
checks the actual imported surfaces, bounds, signed volume, oriented edge
uses and analytic material probes near both caps. Its largest analytic volume
error is `2.9103830456733704e-11 mm^3`, below the unchanged `1e-6 mm^3` bound.
Gauss orders 24/40 on the imported surfaces agree with each other and OCCT's
Gauss-Kronrod integral within `2e-8 mm^3`. The independent checker first
verifies that imported trims cover the full tensor rectangles. OCCT's other
adaptive Gauss routine is inaccurate for several filleted states; all its
diagnostic values remain in the report. They are not used to relax a gate.
No explicit healing or sewing is performed. STEP readback is a floating
independent oracle; it is not the native exact construction certificate.

## Reproduce the native workflow

From a checkout with the repository's Rust toolchain and dependencies:

```sh
make check-embedded-edges
cargo run --release --locked --offline --example embedded_edges -- build \
  tests/references/embedded_perforated_plate.recipe.json build/embedded-demo/prepared.json
cargo run --release --locked --offline --example embedded_edges -- inspect \
  build/embedded-demo/prepared.json
cargo run --release --locked --offline --example embedded_edges -- chamfer \
  build/embedded-demo/prepared.json 0 1 64 1 128 build/embedded-demo/state-0.json
cargo run --release --locked --offline --example embedded_edges -- fillet \
  build/embedded-demo/state-0.json 1 1 4 build/embedded-demo/state-1.json
cargo run --release --locked --offline --example embedded_edges -- fillet \
  build/embedded-demo/state-1.json 2 1 4 build/embedded-demo/state-2.json
cargo run --release --locked --offline --example embedded_edges -- fillet \
  build/embedded-demo/state-2.json 0 1 64 build/embedded-demo/final.native.json
cargo run --release --locked --offline --example embedded_edges -- export-step \
  build/embedded-demo/final.native.json build/embedded-demo/final.step
```

The example's displayed index is resolved to the audited semantic face-pair
and piece identity before calling the public API; persistence uses that
semantic identity. A native refusal writes no output file.

The final [native operand](final.native.json) and [STEP boundary](final.step)
are committed alongside this report. The final integrated CLI reproduces all
five independently verified native envelopes byte-for-byte. Its final STEP
differs only in the header timestamp; the complete geometric data section is
identical. [CLI hashes and sizes](cli-verification.json) record the comparison.
The retained STEP is the exact file hashed by the external oracle.

The named public Rust test writes all five envelopes, STEP files and temporary
views under `build/embedded-edge-operations/named-perforated-plate`.
With optional `cadquery-ocp` and NumPy installed, reproduce its external audit:

```sh
python3 tests/references/embedded_operations_step.py \
  build/embedded-edge-operations/named-perforated-plate --repeats 3
```

## Terminations and remaining scope

Preparing the layers of a pocket does not solve the end of its fillet. The
actual design edge still starts at the floor; preparation does not extend its
selection into solid material below that floor. A valid local concave profile
can change the internal axial cap trace. The public transaction then refuses
`InteractionWithFeature` before committing a mismatched body. A strict local
Jacobian is insufficient to pass this global interface obligation.

See the [L6 design note](../../plans/2026-12-01-embedded-edge-terminations.md).
The supplied specification requires owner review of Q12 before implementing
the corner/termination layout. Top/bottom edges, arbitrary curved NURBS edge
chains, three-edge vertex blends and host UI replacement are not qualified
by this first native-parent path. The current kernel example is usable without
changing the plugin; existing legacy operands keep their previous route.

This first capability therefore completes L1/L2 and the admitted L3--L5
extrusion-edge route, together with the L6 design note. It does not declare
L6, L7 or L8 complete. The corresponding open gates are explicit in STATUS.

The [12 multilayer results](multilayer-12.json) preserve all source floor
parents. Their largest independent volume discrepancy after the accepted
outer edit is `1.7462298274040222e-10 mm^3`. The refusal is exercised after
that accepted edit, so it also protects an existing history. The global
added-material clearance check requires strict separation even at an axial
endpoint: touching an unrelated parent there cannot bypass N2 incidence.

The permitted physical radius is still bounded by the prepared fold and the
source cell depths. This work does not claim to solve the thin-triangle
planner issue or the proposed 25%-thickness/95%-coverage L8 target. Arithmetic
and extraction budgets remain finite and can produce explicit refusals.

## Repository-wide checks

The integration runs `make check`, `make check-published-geometry` and the
focused native gate. Full CI and desktop/plugin tests are not run here.
`make check-published-geometry` passes all seven stages, including 68 freshly
built/audited/exported gallery models, 301 checked downloads, 38 reference
parity checks and 240/240 recipe replays. `make check` reaches the old
`audited_native_operand_replays_two_independent_treatments`
failure at `tests/edge_treatment_complex.rs:354`: `selected crease requires a
curved rail constructor`. The identical isolated failure is reproduced on
clean tracked `main` at `300e68466ef76283363688890370446d31a38464`;
see [the baseline reproduction](legacy-main-two-treatment.json).
It remains a failed repository gate; the native-parent tests do not hide or
reinterpret it.

The final native verification covers **407 unit tests and 54 integration
tests**, all passing in their latest executions. The combined
`make check-embedded-edges` run passed the library, multilayer, 200 public
transactions and complete preparation suites, then stopped on an old
template assertion requiring every residual to have exactly one source.
That requirement predates the documented movement of free internal collar
junctions across old source-cell boundaries.

The correction replaces that structural assumption with independent exact
convex-polygon clipping: source interiors are disjoint, declared owner sets
are valid, and their intersections cover each candidate's complete area.
It checks all folded and residual cells in all 50 generated fans and their
poses, and requires an incomplete owner set to fail for actual crossing
residuals. Exterior design lineage remains independently checked by the
native body assembler. The obsolete source-field comment was corrected;
no construction algorithm or tolerance changed.

The corrected template suite and all remaining NURBS suites pass in a
35-test follow-up. The complete make target was not rerun after this test-only
correction. The original failed invocation, successful follow-up, latest
per-suite counts, format/generality checks and log hashes are preserved in
[integration-results.json](integration-results.json), with all four complete
run logs alongside it. This distinguishes a corrected test-contract failure
from the unresolved legacy `main` failure.
