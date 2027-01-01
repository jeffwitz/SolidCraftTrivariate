# Layered body source-history correspondence

**Closed on 1 January 2027** by the
[section/history certificate](../capabilities/section-history-certificate.md).
It compares the section with the history itself. The sampled 0.0996 mm gap on
`lever_tangent_top` does not come from the blocks: that section is certified.
The STEP export stays unqualified.

**Stopped at the section-to-body boundary on 1 January 2027.** The library can
assemble and certify a body from a rounded planar block complex and ordered
material intervals. It cannot yet prove those inputs are the shape described
by a SolidCraft history, and it must not mark the result as a reconstructed
design or pass it to the host as verified geometry.

## Work that is complete

- `nurbs_body::layered_section::build` derives all parent interfaces from the
  supplied blocks, certifies each planar block and the whole section, lifts
  occupied block-height intervals, and refuses disconnected material.
- The six public sections build as 37–307 trivariate cells. Their independent
  moment volumes agree with the published SolidCore values within 1e-6.
- Fifty seeded generated cases pass. All six named fixtures also pass a
  translated copy, a quarter-turn copy, and uniform scales of 1e-6 and 1e6.
- The native body JSON round-trips. The audit example deliberately writes only
  that JSON; it does not claim that a STEP file or the SolidCraft host path is
  qualified.

These are assembly and structural results only. They do not prove source
curve coverage, source material ownership, or host face lineage.

## Attempts and obstruction

1. **Reuse the current history-driven column builders.** They can read some
   SolidCraft operations but refuse representative public histories for
   unrelated global-layout limits, including irrational intersections,
   rational-net storage width, and curve-span budgets. This does not give a
   reliable generic source oracle for the supplied cell complex.
2. **Lift the supplied cells and compare their STEP with a replayed SolidCraft
   history.** `solidcraft-cli` successfully replayed and exported all six
   histories. The body STEP for `rod_tangent` and `rod_three_eyes` is rejected
   by SolidCraft with `invalid B-rep record: a surface its analytic form does
   not match`. Four other body STEPs import, but the diagnostic comparison on
   `lever_tangent_top` reports a sampled reverse boundary deviation of
   0.0995838 mm over 0.2504 mm². Its exact difference Boolean failed, so the
   small estimated region volume (0.03189 mm³) is not a proof. The total volume
   differs by only 0.000333 mm³, which shows why a volume-only check is
   insufficient.

The host comparison is diagnostic, not a certificate. Under the repository
rule that incomplete proofs are indeterminate, the source-history equivalence
gate remains open. The cell complex may also be wrong locally; the current
evidence cannot distinguish that from an export or comparison defect.

## Options

1. **Preferred host route:** add or use a SolidCraft host operation that
   resolves persistent source feature/entity lineage and exposes the native
   B-rep faces to the trivariate adapter. Verify each resolved face against its
   source sketch/profile within the host match envelope, then use an exact or
   certified section-level coverage test to bind every material-changing
   curve and every occupied cell. Do not infer identity from proximity alone.
2. **Exchange route:** repair the general NURBS-to-STEP path, add SolidCraft
   import regressions for rational boundary patches, and make the bidirectional
   geometric comparison return a complete difference result rather than a
   sampled estimate. Keep this as an adapter capability separate from section
   construction.
3. **History-evaluation route:** build a general evaluator for the admitted
   additive/subtractive history class and derive its planar arrangements and
   height occupancy independently. Refuse histories outside that class; do not
   add one recipe-specific evaluator per fixture.

## Required acceptance before host integration

- Compare the generated body to the replayed source in both directions with a
  certified maximum deviation no larger than the relative `APPROX` budget.
- Prove that every source boundary where material changes is covered over its
  full domain, and every exposed generated boundary is covered by the source.
- Prove material occupancy for every generated block-height cell; reject an
  omitted hole, an omitted interior cell, a displaced hole and an unrelated
  history.
- Preserve persistent SolidCraft face/entity identity through recompute and
  supported edits, then map it to body boundary regions and analysis patches.
- Re-run the six public histories plus seeded generated cases, pose/scale
  variants and near-miss refusals through the same command path.

Until these gates pass, do not connect this assembler to the SolidCraft
default, call its output history-equivalent, or auto-admit it to FieldCraft
analysis.
