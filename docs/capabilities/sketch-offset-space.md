# Direct spline turn between two subtractive extrusions

**Capability · local numerical prototype.** [Code](../../scripts/experiments/sketch_offset_space).
Unlike the [through-strip experiment](volume-morph-iga.md), no finished
body, cell subdivision, interface list, prior spline basis or solver field
is an input. Unlike [isolated collars](wall-collar.md), this volume ends on
the wall of the **other tool**. It covers one open sector from the lateral
entrance to the first intersection. It is not a closed partition of the
whole part, a new CAD representation or a mechanical qualification.

## Inputs and exclusions

`history.parse(section, edits)` adapts the design part of the existing
native history to a local frame (horizontal, inward depth, up). One
rectangular stock, one upright through removal, an orthogonal blind cut
beyond the bore, optional whole stock top round and equal-setback lateral
entrance chamfer. The round reserves its full top band; no part of the
round or blind floor is rebuilt here. The pilot requires the chamfer.
No approximation of an unsupported operation by ignoring it. The fixture
reader selects only design inputs from the archived JSON. The old failure
point is used only **after** the extraction, for inverse evaluation.

`Space(design, pitch, nu, nr, nw)` assumes valid simple loops of polynomial
cubic Bezier arcs with positive constant weight per arc in the common
frame. Require a left reversal inside a single increasing-height arc, a
monotone previous arc, nearly aligned joint normals (difference to shared
normal below 0.002), room for a sleeve, and precisely two bore hits here.
Require the sector to stay inside one open bore projection interval, away
from other side arcs. Refuse ambiguous branches, unsupported frames or
edits, invalid pitch, clipped or folded sample maps and invalid extraction.
This screen is not a general Boolean validator. No writes to the input.

## Construction

1. Solve for the sketch derivative roots, not machining or atlas stations.
   Select the near branch of the through extrusion. Leave 30% of the
   available clearance on the left and stop 20% short of the right-hand
   event or arc limit. These are construction fractions. Never project the
   reversal through the material as an interface.
2. Traverse the lateral curve `C` and a temporary two-half elliptical
   transition `B` by corresponding polar directions. Generate radial
   cubics from `C, C+h n_C, B-h n_B, B`, with `h` limited by one third of
   local separation. Match the transition endpoint tangents to the stock
   limits. The handles are offset **guides**. This transition is not the
   exterior stock wall or a complete medial surface. The two ports and
   outer transition need future attachment to neighbouring volumes.
3. Invert the near bore branch at the new section abscissae. Interpolate
   this Boolean height in the same cubic space. Map depth linearly over
   the bevel and add a C1 quadratic correction behind it to reach the
   varying termination. Apply the entrance normal setback with a compact
   radial taper. The actual bevel and intersection are numerical fits,
   not exact offsets or certified approximations.
4. Positive sparse extraction with variable continuity: keep the original
   angular join value as an independent control only on the wall row.
   Other rows use a convex combination of neighbours weighted by the two
   restricted arc speeds. The common change of speed applies to the map
   and the field. At the bevel end release a cubic depth knot to C0 only
   on rows with nonzero taper. For all other rows insert the extra knot
   by prolongation of a C1 basis. Interior simple knots are C2. Both
   geometry and displacement use the same columns before clamping.

## Validity and limitations

* **Geometry:** check positive extraction, partition of unity to 1e-12,
  stock height to 1e-11 relative and branch containment of controls.
  The named replay samples the two original sketch walls and the nominal
  lip with a 0.001 mm diagnostic screen. Not a Hausdorff certificate, a
  global injectivity proof, or a full coverage check against a stored STEP.
* **Regularity:** check positive orientation at knots, midpoints and each
  integration point. Neither interior samples nor a small inverse residual
  constitute a closed-span Jacobian proof. The reported conditioning uses
  the complete normalized chart, not individual unit Bezier spans.
* **Analysis:** clamp the artificial transition, pressurize the new lateral
  wall including the bevel at 1 MPa, leave remaining boundaries free. Check
  linear residual and resultant balance relative to nodal force norm below
  1e-8. Evaluate one-sided stress tensor differences on a 3×3 Gauss grid
  per knot-face fragment. Separate the two finite crease supports from
  the smooth faces. The remaining bevel jump is significant. This is not
  the service load and must not be scored against previous whole-part
  results. No validated stress, singular analysis or THB claim.

## Replay

Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. No native
build, exported cells, prior solutions or external CAD files required.

```bash
R=$PWD
J=$R/scripts/experiments/sketch_offset_space
export PYTHONPATH=$J:$R/scripts/experiments:$R/scripts
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
ruff check "$J"
cd "$(mktemp -d)"
python3 "$J/test_sector.py" -v
python3 "$J/replay_sector.py"
python3 "$J/figure.py"
```

Tests exercise 50 generated curved pairs with an independent parabolic
termination, rotated, translated and scaled copies, affine field and
loaded tests, the actual history and a moved bore, and atomic refusals.
`sector.json`, `field5.npy`, `field7.npy`, `sector.png` and `sector.pdf`
are diagnostic outputs, not solver inputs or a new format.
