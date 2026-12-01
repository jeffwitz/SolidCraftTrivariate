# Curved-edge experimental checkpoint before native-parent migration

Kind: Capability.
Date: 2026-12-01.
Base: `main`, `300e68466ef76283363688890370446d31a38464`.
Branch: `codex/nurbs-curved-edge-treatments`.

## Status

This is a recoverable engineering checkpoint, **not an integration-ready
curved-NURBS release**. The owner redirected the work to persistent NURBS
parents and preservation of the knot-placement strategy. Further extension
of persistent Bezier-partition growth is suspended. See the
[D6 decision](../../decisions/2026-12-01-native-nurbs-parents.md) and
[migration contract](../../capabilities/native-nurbs-volumes.md).

The current public experimental constructor supports closed extrusion collars
by rebuilding ruled/normal-chart cells and proving their physical partition.
Its geometry, certificates, exact projective trace comparisons and independent
oracles are reusable. Its persisted cell topology is not the target parent
representation. No result here establishes N1–N5 of the migration contract.

## Results actually observed

| Check | Observed result |
|---|---|
| Library suite after shared arithmetic, audit and public-path changes | 397 passed, 0 failed, release; before the final repeated-operation integration |
| Exact rational-map projective trace tests | 3 passed; same-map gauge changes accepted, changed geometry and different parameter maps rejected |
| Final checkpoint build and focused rerun | `cargo test --offline --locked --release --test projective_trace --test edge_profile_preflight`: 4 passed, 0 failed, after repeated-operation integration |
| Named circular bore, both caps and both operators | Four accepted operations; independent stored-net volumes, boundary equations, exact replay, STEP serialization and tamper rejection passed |
| Seeded circular corpus | 50 cases passed with dimensions, placements, rotations and scales varied; generator test took 175.88 s |
| Rational spatial pose | Fillet and chamfer passed geometry and replay; 8.77 s |
| Repeated opposite-rim treatments | Fillet/fillet, fillet/chamfer and chamfer/fillet passed independent volume, replay, shell, STEP and oversized-second-request refusal; 73.15 s |
| Seeded repeated normal cuts | 50 cases passed, 0 failed; 472.25 s |
| Genuine noncircular PH source | Source area/perimeter oracle and primitive offsets/tiles pass; complete body still refused for primitive residual coefficient overflow |
| Outer circular source volume oracle | Unresolved raw volume quadrature; see below. This test remains failing rather than being relabeled as passed. |
| Full CI and full integration gates | Not run for this checkpoint; no merge into `main` |

The old quantized-profile test advances from a missing-constructor refusal to
the measured `ArithmeticOverflow` refusal, with its input and radius unchanged.
Its floating sqrt(1/2) controls are quantized by the source builder; they are
not an exact rational-normal circular parameterization.

The known legacy test
`edge_treatment_complex::audited_native_operand_replays_two_independent_treatments`
was independently reproduced failing on untouched `300e684` with the curved
rail-constructor refusal. It is not repaired or hidden by this checkpoint.

## Unfinished work preserved explicitly

### Noncircular PH residual representation

The named PH bore at setback/radius 1/8 reaches exact offsets, normal strips
and normal tiles. Three Euclidean residual nets exceed `i64` after exact
reduction. An independent Fraction-based diagnostic found that a common
positive projective radial gauge, lambda=3/4, makes all 16 residual nets fit
without changing the ruled physical sets. This value is diagnostic evidence,
not an allowed fixture-specific production choice.

[projective-residual-unqualified.patch](projective-residual-unqualified.patch)
preserves an unfinished alternative constructor and local monotone-parameter
certificate. It is not compiled or qualified, is not wired into the public
operation, and must not be treated as a completed fix. A production selection
would require a generic common-gauge rule, complete seam/coverage checks and
the unchanged whole-body PH oracle.

### Source parameter-domain transfer

The active experimental path preserves semantic operation/entity owners.
Source NURBS `oriented_subinterval` metadata additionally needs exact
composition through descendant intervals and curve-axis reversals.
[source-parameter-lineage-unqualified.patch](source-parameter-lineage-unqualified.patch)
preserves that unfinished work: exact child parameter domains and explicit
candidate-to-source maps. It is not integrated or qualified. The NURBS-parent
migration must solve this directly in parent-domain provenance; copying the
old source-domain record unchanged is not sufficient qualification.

### Outer-circle numerical oracle

The rebuilt treated body matches the analytic absolute volume, but subtracting
the source's unresolved raw tensor quadrature produces a wrong change. In the
source representation, radial weights vary from approximately 132–144 to
24,000,000,000. Gauss orders 24/32/64/128 give approximately
100.0021/100.0037/100.0146/100.0578 mm3, whereas the analytic source volume is
628.3185307 mm3. This is a demonstrated failure of the raw numerical reference
to resolve that parameterization. No tolerance was relaxed and no oracle
correction is claimed. An independently derived boundary/Green integral or
an adequately resolved integration strategy is needed.

No independent OCP readback of the new curved STEP outputs is claimed. A script
was started, but not run to qualification before the architecture correction.

## Reuse in the migration

Keep the physical source recipes, analytic formulas, normal/offset primitives,
exact interface algebra and refusal counterexamples. Retarget the contact
plan to parent knot insertion and control edits. Replace assertions about
persistent child counts by separate parent/span/control counts. Keep geometric
coverage and replay gates; do not lower them because the storage is now NURBS.

The two patches in this directory are archived drafts, not automatically
applied source code. Their presence does not alter the compiled kernel.
