# S4: features after treatments (specification)

Kind: Capability (plan). Status: corrected 2026-12-07 after the owner's S4
brief (S3 integrated in `main` at `9ce6c21`); branch `claude/s4-through-cut`.
First milestone: **a through hole cut after an existing native fillet,
without losing it**, then a chamfer of the new hole and the replacement of
the first fillet.

## Goal

Edge treatments need not come last. After a native fillet or chamfer, the
designer adds a through hole (later a blind hole, a fill, a boss), treats
it, saves, reopens and edits an earlier operation, without losing the
earlier treatments. The order of operations stays explicit. Parents away
from the new feature keep their data byte-identical. No general 3D Boolean
engine; the reference test never builds the "native" body with a SolidCraft
Boolean.

## Owner decisions (2026-12-07, D10 in STATUS)

- **Fallback.** When the cut cannot be built locally, a section rebuild is
  allowed, reported `section_rebuild` (never `native_parent_edit`), only if
  every earlier operation is kept and replayed, the final geometry follows
  the requested parametric order, semantic selections and design identities
  stay coherent, the result is certified, and a failed replay refuses the
  transaction atomically. Rebuilding "hole first, treatments after" is not
  a proof of equivalence when the hole meets a treated surface, so for the
  first milestone the fallback is reserved to configurations whose
  geometric independence is proven; cuts meeting a fillet surface are
  excluded.
- **Clearance.** No fixed width (no fillet radius, no multiple of
  `APPROX`). The condition is a certified positive separation between the
  new operation's volume, with its quantization and approximation
  uncertainty, and the regions that must be preserved.

## Four supports that must not be confused

1. **Physical support of a treatment**: the material removed or reshaped,
   a band of the treated contour of width the setback (plus `APPROX` for a
   certified spline offset).
2. **Parametric support of the parent edit**: the parents and parameter
   boxes whose map `edit_cap` changed. It is much larger (below).
3. **Volume swept by the new extrusion**: the cylinder of the cut, exact
   for a circle with rational centre and radius (quantized host input).
4. **Uncertainty zone**: zero for exact constructions; the `APPROX` band of
   a certified approximation (spline offsets of earlier treatments).

A physical separation (1 vs 3, with 4) does not prove that a sub-region of
a parent still carries the original extrusion map (2).

## Isolation by knot insertion: answered, negative

The earlier draft proposed to separate the hole from a fillet by inserting
a knot line in the shared parent. Checked on the real parents
(`tests/s4_isolation_witness.rs`, plate with a spline hole and a square
hole, native fillet of the spline hole's top edge, radius 1 and 2): every
Bézier cell of the treatment span of every edited parent has its centre
moved (exact evaluation of edited and original maps; up to 0.43 mm,
including a parent that touches the treated contour only at a corner
node); cells below the treatment span keep the original map; the other
contour's parents are byte-identical. On a cell the difference of the two
rational maps is non-zero at a point, so it vanishes on no open set: **no
knot insertion can isolate a sub-box with the undeformed extrusion inside
an edited parent's treatment span**. Reason: `edit_cap` extends the contour
displacement over the whole section of each support parent by Coons
interpolation (linear blending to the opposite side), so the parametric
support (2) is the whole section of every support parent in the treatment
span, while the physical support (1) is a band. A through hole crosses the
treatment span.

## Options for a cut inside a treated parent (to be compared next)

- **A. Compact parametric support.** Build the cap edit's displacement and
  localization fields with a knot line inside each support parent beyond
  which they vanish exactly (C0 joint; Coons extension on the band only).
  Then a later cut beyond that line finds an exact plain sub-box (knot
  insertion is an identity) and the S4.1 operator applies to it. Cost: the
  S3 editor changes (new edits only; stored revisions keep their maps, D7),
  a steeper field may fold where the global one does not (certificate), and
  the band width must be chosen from data (the clearance needed by the
  treatment's own certificate, not a fixed width). Simplest witness: one
  straight treated side, compare the certificate pass rate of the band
  field with the global field on the existing corpora.
- **B. New partition inside the deformed map.** Ring patches built in the
  parameter domain of the edited parent and composed with its map. The
  hole wall must be the exact circle in space; its preimage under a
  rational map of high degree is not rational in general, so the wall would
  become a certified approximation, and composition multiplies degrees.
  Only exact where the map is the original extrusion (spans below the
  treatment), which a through hole does not satisfy.
- Recommendation: A, starting with the simplest witness; meanwhile the
  reported fallback of D10 for cuts proven independent of the treated
  surfaces. After two general approaches fail, write the blocker note
  (AGENTS §7) and continue with the qualified fallback.

## S4.1, implemented: through hole in an untreated parent

Specification: [through-cut-untreated-parent](../capabilities/through-cut-untreated-parent.md).
`section_patches::through_cut`: exact containment proof (interior point in
the open disk, every side piece strictly outside the closed disk), the
parent replaced by four ruled patches between its own sides (unchanged
parametrization and controls) and the exact circle (rational quadratic
arcs with rational weights), planar Jacobian certificate of every new
cell, interfaces and regions moved, new wall region `feature/<id>/wall`
treatable by `edit_cap`. Tests: chamfer of the new hole after a fillet
(only the new parents change, Pappus oracle), near misses, 72 generated
cuts (T3) and 24 (T2), invariance, STEP export, replay with a replaced
fillet (cut and chamfer byte-identical across the replacement).

Scope of the witness: the cut parent was not moved by the fillet. On the
spline-hole plate this is the square hole's ring (the spline hole's ring
parents are all moved: each runs from the hole to the outline). Extending
to the spline-hole region needs option A or the fallback.

## Next steps (in order)

1. **Typed history.** `NativeHistory` requests become a typed list (cap
   edit, through cut); replay re-resolves the cut on the new state (the
   parent containing the circle is found again; if it was moved by a
   replaced edit, the cut is refused or falls back, reported). The sidecar
   schema `native_feature_v1` changes (a new request kind): decision record
   for the owner before implementation (AGENTS §3.2).
2. **Plugin route.** The face-profile cut (`face_extrude.rs`) on a
   `section_import` calls `through_cut` on the stored native state; headless
   acceptance script and GUI reception as in S3.
3. **Fallback of D10** for cuts proven independent of the treated surfaces:
   the independence proof is the exact clearance of the cut circle from the
   treatment's physical support (offset band of each treated contour,
   including the `APPROX` band of spline offsets).
4. **Option A witness** (above), then cuts in the spline-hole region.
5. After S4.1: blind holes, material addition, filling a hole.

## Reusable code

`section_patches::edit_cap`, `native_cap::contour::Extrusion` (plain span
reading), `through_cut` (`ring.rs`: exact circle pieces, ruled patches),
`jacobian::{certify, circle_clearance}`, `NativeHistory`, `NativeFeature`
and the sidecar revisions (S3), `exact::simplest_rational_between`.
