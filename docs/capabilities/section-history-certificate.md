# Capability · Certify a layered section against a SolidCraft history

**Status: blocked.** No production entry point is admitted. See
[`2027-01-01-exact-section-history-certificate.md`](../blockers/2027-01-01-exact-section-history-certificate.md)
for the counterexample and the unresolved global-coverage proof.

## Admitted class

The operator accepts a rounded planar block complex, ordered material
intervals, and a SolidCraft `timeline.add` history. The history contains one
initial `new_body`, then `join` and `cut` operations. Its source regions are
formed from axis-aligned boxes, positive-Z cylinders, or positive-Z extrusions
of XY sketches. A sketch profile is a union of closed simple line polygons and
full circles. Every operation height is an exact layer limit. Unsupported
commands, oblique axes, partial sketch arcs, free NURBS curves, ambiguous
profiles, and unproved source-loop topology are refused.

The operation does not choose or rebuild the block partition. Recipe readers
are input builders; the certificate acts on the supplied block complex.

## Contract

One entry point accepts the block, layer, and history documents, certifies
their material correspondence, then builds a `native_nurbs_body_v1` body with
`nurbs_body::layered_section::build`. It returns one of:

- `certified`, with the maximum proven source-curve deviation bound;
- `refused`, with the first contradictory feature, layer, or region;
- `indeterminate`, when exact subdivision or root isolation reaches its
  declared budget.

No body is returned on refusal or indeterminate status. The checker performs
no STEP conversion, Boolean comparison, floating-point sampling, or geometry
repair.

## Proof obligations

1. Parse the supported timeline and prove every operation start/end equals a
   supplied layer limit. Evaluate ordered add/cut semantics in exact rational
   three-valued logic.
2. For every block-height cell, use homogeneous Bernstein bounds to prove that
   no source boundary enters its interior beyond the source curve's relative
   allowance. Classify a point only after that proof. Subdivide unknown cells;
   an exhausted budget is indeterminate.
3. Derive the free sides of every occupied layer from block incidence. Prove
   the history contains no material just outside them, while allowing only the
   same certified source-curve boundary envelope.
4. Prove that every source material component is represented by the section;
   a whole source component outside the block complex is a refusal. A single
   sample per source loop is not a coverage proof.
5. Build the body only after all layer and coverage obligations pass, then
   retain its existing exact interface and structural checks.

## Tolerance and regularity

The source boundary allowance is the existing owner-approved rounded-planar
relative limit, `ROUNDED_PLANAR_RELATIVE = 10^-6`, applied separately to each
line length or circle radius. Predicates compare squared quantities or exact
Bernstein coefficient bounds; no floating-point tolerance is used. Report the
largest conservative millimetre bound and its source curve.

This certificate does not promote geometric approximation to exact input
geometry. The output is exact for its rational block controls and heights;
its relation to the quantized SolidCraft history is bounded by the reported
curve allowance. Block Jacobian, section topology, body interface, and material
coverage certificates remain distinct and visible.

## Refusals and qualification

Refuse malformed/open loops, unsupported history features, height mismatch,
material disagreement, missing holes or blocks, displaced source curves above
the allowance, and source material outside the section. Return indeterminate
for unresolved exact predicates or exhausted proof budgets.

Qualification includes all six public histories and their named section
documents, at least 50 seeded admitted instances, translated/rotated/rescaled
copies, and near-miss damaged inputs: a removed block, inverted layer,
omitted/moved hole, omitted operation, missing separate additive component,
and malformed/open source loops. Every refusal must leave the input and any
previous body byte-identical. These are engineering capability tests, not a
scientific claim or a host-face lineage qualification.
