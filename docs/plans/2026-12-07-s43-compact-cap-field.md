# S4.3 pilot: cap treatments with a compact-support field (experimental)

Kind: Capability (experimental pilot, option A of the S4 plan). Branch
`claude/s43-compact-field`, based on S4.1 (`a1f9262`). Owner brief of
2026-12-07, section 4. **Not a replacement of the qualified S3 editor**:
`edit_cap` is unchanged; the pilot is the opt-in entry point
`section_patches::edit_cap_compact(body, selection, operation, band)`.

## Construction

The S3 editor extends the contour displacement `W D` and the localization
`W sigma` over each support parent by a bilinearly blended Coons
interpolation of the side data (blending `1 - s`, `s`). The S4 isolation
witness showed that this moves every cell of the treatment span of every
support parent.

The compact variant changes only the field:

1. **Band knots.** Along each parameter axis of a support parent that no
   treated side runs along, the parent is refined exactly (knot insertion
   to C0 multiplicity at `band` and `1 - band`, `0 < band < 1/2`). Treated
   sides are never split, so the treated surfaces keep the qualified
   parametrization (splitting them changes the tangential speed of the
   offset; the surface would be the same set but not the same map).
2. **Banded side data.** The side data of the S3 editor are linear between
   the node values of each side span and zero at points off the contour;
   after the refinement, every side span that does not end on the contour
   carries zero data. No change of the side-data code is needed.
3. **Hat blending.** Along a banded axis the Coons blending functions are
   the hats `max(0, 1 - s / band)` and `max(0, 1 - (1 - s) / band)`. They
   keep the cardinal conditions (the patch still interpolates its four
   sides exactly) and are piecewise linear with breaks at the band knots,
   so their products with the side rows are exact on the control nets
   (linear precision on each C0 span). Along an axis carrying a treated
   side the blending stays `1 - s`, `s`.

Result: the fields vanish exactly outside the bands of the sides that carry
contour data; there the treatment-span map is the original extrusion
multiplied by the common height gauge `q(w)` of the profile (the same
rational map). The localization is a property of the field; the knots only
represent the band limit.

The band is an input of the pilot; it is not a constant of the editor. The
data-driven choice is a search over dyadic bands from the largest, keeping
the smallest whose certificate passes; folds are proven (exact negative
Jacobian point), distinguished from inconclusive certificates.

## Proofs in the tests (`tests/s43_compact_field.rs`)

For every accepted compact edit:

- **Physical boundary preserved.** Every side face carrying a design
  region (treated walls, outline, other contours) of every edited parent is
  the same rational map as with the qualified global edit (exact identity
  of the cross-multiplied homogeneous polynomials on a unisolvent grid of
  each Bézier cell); the cap faces stay in their planes (all controls at
  the cap height). With certified positive Jacobians and the same boundary,
  each parent covers the same material.
- **Exact interfaces**: `validate_structure` inside the editor.
- **Certificates**: `jacobian3` on every produced cell of the treatment
  span (as in S3).
- **Isolation**: on every cell outside the bands (all `w`), the edited map
  equals the original extrusion as a rational map (same exact identity),
  although the gauge `q(w)` remains in the controls.

## Results (radius or setback in mm; plate 50 x 20 x 8)

Straight sides (square hole, ring parents about 6-7 mm wide):

| Operation | band 3/8 | 1/4 | 1/8 | 1/16 |
|---|---|---|---|---|
| fillet 1/2 | ok | ok | ok | fold |
| fillet 1 | ok | ok | fold | fold |
| fillet 2 | ok | fold | fold | fold |
| chamfer 1/2 | ok | ok | ok | fold |
| chamfer 1 | ok | ok | fold | fold |
| chamfer 2 | ok | fold | fold | fold |

Every accepted case: 15 cells certified, 10 cells proven to carry the
original extrusion. Exact circular arcs (corpus circle hole, radius 3):

| Operation | 3/8 | 1/4 | 1/8 | 1/16 |
|---|---|---|---|---|
| fillet 1/2 | ok | ok | fold | fold |
| fillet 1 | ok | fold | fold | fold |
| chamfer 1/2 | ok | ok | fold | fold |
| chamfer 1 | ok | fold | fold | fold |

30 cells certified, 12 isolated. Certified spline contours (spline hole):

| Operation | 3/8 | 1/4 | 1/8 | 1/16 |
|---|---|---|---|---|
| fillet 1/2 | ok | ok | inconclusive | fold |
| fillet 1 | ok | inconclusive | fold | fold |
| chamfer 1/2 | ok | ok | inconclusive | fold |
| chamfer 1 | ok | inconclusive | fold | fold |

21 cells certified, 10 isolated. In every accepted case the global field
also passes, and the compact field keeps the physical boundary exactly.
The admissible band scales with the treatment size: the physical band
width must be about twice the setback (a steeper decay folds the map, with
an exact witness).

## Cut in a treated parent (decisive criterion)

`through_cut` now tries, when the circle lies in a parent moved by a
treatment, to isolate a **slab** of that parent: a run of Bézier cells from
one end of `u` or `v` (all `w`) on which the map is proven, intrinsically
from the parent alone, to equal the extrusion of the section read on a
plain span (exact identity on each cell). The slab must contain the circle
with exact clearance from its sides. The parent is then split at the C0
knot line (persistent split, recorded as `ThroughCutEdit::split`:
the deleted parent, the exact restriction `<id>.rest` of the edited map,
and the slab `<id>.slab` stored as a plain extrusion), its regions and
interfaces are cut at the corresponding parameter, and the slab is replaced
by the ring of the hole as in S4.1. A body treated with the global field
has no such slab and keeps the refusal `through_cut_parent_treated`.

Result (`through_cut_after_a_compact_fillet_isolates_a_plain_slab`, compact
fillet 1/2 mm with band 1/4 on the square hole of the 50 x 20 x 8 plate):
the four parents of the square ring are all moved by the fillet; on the
globally filleted body every circle placed in them is refused
(`through_cut_parent_treated`); on the compact body **all four take a local
cut**: split at the band knot (`v = 3/4` or `1/4`), slab proven to be the
original extrusion, ring of 8 certified cells, every other parent
byte-identical, removed volume `pi r^2 h` (quadrature, relative 1e-5),
closed split-edge STEP. The chamfer (1/16 mm) of the new hole is native on
two of them; on the other two the editor refuses by integer capacity
(`native_cap_elevation`, the i64 storage of the elevated controls), a
capacity refusal reported apart from geometric ones.

On the spline hole's ring the slabs are isolated too, but the S4.1 ring
construction refuses (`through_cut_side_not_visible`): these parents (from
the curved hole to the outline) are not star-shaped from interior points,
and the S4.1 ring needs each side seen in one monotone sweep from the
centre. Untreated parents of that ring refuse in the same way
(`print_cuts_in_untreated_spline_ring`): it is a limit of the ring
construction, not of the compact field.

Changes to S4.1 made by the pilot (`ring.rs`): joint directions unwrapped
next to the previous joint (robust for uneven sweeps), and an exact
adaptive halving of a span whose ring cell fails its certificate (budget of
32 halvings, then `through_cut_cell_not_certified`).

## Open

- Choice of the band from data in the editor (today an input); history
  and persistence of the band (a new edit parameter, decision record).
- Bodies already stored with the global field (S3 revisions are immutable):
  a cut there needs a replay of the history with the compact field (a new
  revision with the same physical geometry, certified) or the D10 fallback.
- Parents carrying treated sides in both directions get no band (no
  isolation).
- The global field certifies narrower geometry than the compact field
  (no band): the compact field is an option for parents that will be cut,
  not a general replacement.
