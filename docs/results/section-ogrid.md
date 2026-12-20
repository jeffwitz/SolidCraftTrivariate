# Building rather than locating: planar O-grids on three native boundaries

[Protocol `2c154a3f`](section-ogrid-protocol.md) · [code `4f846d13` and replay](../../scripts/experiments/section_ogrid/README.md).
**Overall gate fails.** The reserved lateral opening passes the planar comparison;
the two Z cases fail the cell fraction gain. This is a new arrangement, not a
correlation with defects or a 3D solve. No native parent edits.

![Physical partitions, same scale within each row](section-ogrid/ogrids.png)

| Plane | Layout | Cells | κ₂ ≤ 50 proved | Fraction | Area covered | Worst sampled κ₂ |
|---|---|---:|---:|---:|---:|---:|
|[Z min](section-ogrid/bottom-section.json)|Native|230|179|77.83%|96.43%|8.50e7|
||Ring|132|104|78.79%|98.16%|1.32e8|
|[Z max](section-ogrid/top-section.json)|Native|230|179|77.83%|96.10%|8.50e7|
||Ring|132|107|81.06%|98.53%|1.24e8|
|[Y min](section-ogrid/front-section.json)|Native|138|100|72.46%|95.16%|1.72e8|
||Ring|144|127|88.19%|98.34%|1.06e7|

* Every old and new **planar** patch has proven positive orientation on the
  closed square. No degenerate patches and no extraordinary **interior**
  vertices in either layout. This is not a reduction of 3D singularities.
  Boundary vertices including four rectangle corners: Z 168 → 132 on each
  plane, front 170 → 144. Distinct from a qualified 3D closure: adjacent
  surfaces would need new interface subdivisions and provenance transport.
* The two end planes save 98 cells each (42.61%) but gain only 0.96 and 3.24
  percentage points of proved cells vs 10 required. The front gains 15.73
  points for six additional cells. Every new area fraction exceeds 95% and
  the respective old value. Absolute area differences ≤1e−12 mm²; areas are
  3564.947842, 3066.947842 and 3497.878367 mm² respectively. Mesh size and
  station placement differ. Do not rank accuracy, interpolation cost or 3D
  mechanical quality from these numbers.
* Uncapped is not automatically bad, but **28/28**, **24/25** and **17/17**
  uncapped new patches have a sampled condition above 50, respectively.
  The remaining top case stays unproved. Worst sampled conditions are lower
  witnesses, not upper bounds. The measured frontier advantage is real for
  this layout metric, but millions in local κ rule out solver promotion.

## Why a cleaner topology still inherits a bad map

The complete `5d015001…` design is used. Extract flat extreme support faces
from the native span ledger; no fitted surrogate boundary. The Z planes share
the through spline but different outer rectangles (top ends at round contact).
The minimum-Y face ends at the *mouth* of the side bevel. Neither cuts through
its thickness nor tests the 3D intersection. Code was committed before the
front measurement. The front plane's size and patch count were known.

Use the native cyclic inner arcs, a max-clearance visibility centre for the
sampled chords, a monotone angular correspondence per side, and a competition
between distance to inner chords and distance to the outer rectangle. Forty
bisections per ray give stations on an approximate equal-distance front;
join them with chords. This is an offset-front guide, **not** an exact medial
axis, constant-width layer or harmonic map. Round station coordinates to
rational multiples of 1e−9 mm inside the experiment. Keep the four corners
and line supports, and preserve the original inner arc controls exactly.
Form two ruled quadrilaterals per arc. Check oriented edge cancellation with
exact elevation. A single cyclic annulus with the original simple inner loop,
monotone original rectangle sides, consistent matching and positive maps
covers the same section by boundary degree. No independent proof of the
original sketch's accuracy is inferred.

For columns a,b of a planar Jacobian require `det(a,b)>0` and
`50 (|a|²+|b|²) ≤ 2501 det(a,b)`. For positive determinant this is equivalent
to κ₂ + 1/κ₂ ≤ 50 + 1/50. Testing every pair of derivative controls suffices
by separate convexity; equal two-axis proof splits preserve the ratio. Exact
rational decisions; independent SciPy 9×9 SVD readback and Gauss 6×6 area
checks. Four manufactured tests include 50 transformed boxes, refusal of a
negative orientation, zero corner, a square annulus and a near-threshold
rational perturbation.

**Post-run witness**, not a new gate: `draw.py` locates the worst sampled
bottom ring patch at index 114, corner (1,1). Its inherited cubic ends at
(−9.49499, 1.297306) mm. The final control spacing is 7.4069e−8 mm;
unit-square column lengths are 2.2221e−7 and 14.6005 mm, sine of the angle
0.497. Even the ratio of these lengths alone exceeds 65 million. For the
front ring the corresponding lengths are 3.0316e−6 and 14.6377 mm. These
are not physical wall thicknesses. Merely moving a medial chord cannot cure
the very slow native edge speed at fixed first-layer depth. Any future local
trial should separate *image* fidelity from *parameter* speed and explicitly
budget transitions and size. Do not relax this trial or launch full M3.

## Post-hoc algebraic check: can ordinary knot removal erase the worst seams?

**No, for the reported inner-ring witnesses on this stored design.** Not a
new campaign or a count of removable knots. Run `python3 "$D/seam_witness.py"`
after the [replay](../../scripts/experiments/section_ogrid/README.md).
The script reads the recorded worst inner element and uses the endpoint from
`draw.py`. Let u and v be the oriented last and first Bézier control differences
at that join; a and b the corresponding second differences. These are cubic
polynomial pieces with a common endpoint. A single regular cubic after undoing
an affine subdivision requires `v=q u`, `b=q² a` for some positive q and
agreement of the third jet too. For both Z caps `q=14020040/3` aligns first
differences but `det(v,b−q²a)≠0`: even signed curvature differs. For the
front `det(u,v)=−2521/536870912000000 mm²`, nonzero. A fully removed knot
cannot reproduce these traces. This does not exclude reducing multiplicity,
removing other knots, or reparameterizing separate pieces with the join kept.

A seam can be artificial in design intent and still be **non-removable in
the stored representation**. The [crossing contract](../capabilities/transverse-profile-cut.md#crossing-mixed-nurbs-sweeps)
allows interval-wise certified cubic fits. The [builder](../../src/section_patches/transverse_profile/synchronized.rs)
can impose a short handle for a foreign turn. This is a mechanism, not a
proven origin for each witness. The [exact inverse insertion](../../src/exact/spline.rs)
already checks reinsertion, and the [mixed strip path](../../src/section_patches/transverse_profile/synchronized/mixed/strips.rs)
already attempts it. Rebuilding from the sketch with different certified fits
would be another construction, **not** exact removal on this body. No change
to the frozen O-grid gates or the solver.
