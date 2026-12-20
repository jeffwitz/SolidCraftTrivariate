# Local normal Dirichlet loading on the fitted crossed mesh — freeze

Claim. Article follow-up on `01c53175` (PR #251); mechanics inputs on `f85b48d3`.
Before solving, fix the conditions and controls below. No new CAD or solver
policy. This tests whole **selected macro faces** on one constant-z top,
not cuts inside a face, arbitrary moving normals, or unilateral contact.

## Fixed problem and observations

* Reuse all of J3-R (`recipe-cross-web/report.json` after checksum) and
  `recipe-turn-thb/Tq6.npz` L3 levels without any re-marking. Use the same
  units, material and fixed base as [P](recipe-field-protocol.md). No
  pressure or body force in either displacement solve. All unconstrained
  tractions are natural. Select z only; x and y remain free on the top.
* **U**: whole planar top only, not the fillet, hole, bevel or other walls.
  The common constant d is the area-mean normal displacement of the archived
  pressure P5 FEM: -2U/(p A) with p=1 MPa, d=-0.001235415760227482 mm.
  Compare only with the independently solved [U FEM](dirichlet-crossing.md)
  on those same conditions, never with P stresses. Known U reaction, energy
  and `Uref` exposed; retain A/B 1 mm for secondary readback after fixing
  the implementation. The locations and historical results are not new parts.
  Also give the outcome at the fitted field's own pressure mean by linearity
  and state which pressure field it came from. Same mean is not same force.
* **Local test, reserved**: the same body, base and d, but prescribe z only
  on whole top faces whose projected control hull lies in the lower-x half
  of the stock (max x <= midpoint of the stock x extrema), including shared
  traces. Leave the other top faces traction free. The boundary follows
  the selected face edges, not a cut plane; do not identify this load with U.
  No FEM ranking for this new mask. Report membership, area, motion outside,
  reactions and work. No mask changes after looking at fields.
* U at L3 Gauss 4 and 6 per field span, same top set and correction, global
  solve each time. Re-solve P at q4 with this trace-compatible stencil and
  compare direct integrated displacement to work; archive original L3 P mean
  as well. Local test at unrefined L0 q4 to isolate selection, not an accuracy
  claim. Hold back the local solve until implementation and selection are
  committed. No 450k+ free system or 15 GiB+ single process. Report incomplete
  runs. Do not select another space based on the FEM.

## Enforcement and criteria

Select traces by exterior incidence and actual oriented THB extraction. Make
vertex fits on selected planes reproduce tangential gradients from selected
edges, then fit the normal column from off-plane residuals. Use one stencil
per shared vertex on all incident macros. Reject nonplanar, empty, conflicting,
rank-deficient or unsupported traces. Check the corrected field, not just
coefficients. Eliminate only prescribed components by an inhomogeneous lift;
form reactions from the full stiffness residual. Retain the pressure affine
and positive-pivot checks. Test an analytic affine field on a box, nonuniform
rational weights and unequal neighboring levels, joint sharing and refusals.

Require trace RMS and largest sampled discrepancy relative to |d| < 1e-8;
relative free residual, resultant imbalance and |2U−dR|/|dR| < 1e-8;
nonzero tangential motion under U and nonconstant unselected travel in the
local test (>1e-6 |d| departure); local area strictly between zero and total.
P direct mean vs work relative < 1e-8. Require no lost/ambiguous inversions
on the 8,896 original positions. Compare U q4/q6 for reaction (<0.1%) and
VM profiles (<0.5%, normalized by q6). Report separately U q6 differences
from U FEM: absolute reaction <1%, primary A/B 0.5 mm VM lines <3% each,
secondary A/B 1 mm <3% each; peak displacement in physical location <0.15 mm
on both primary lines as a separate gate. No continuum or local peak bound.
Reference is a numerically different representation of the design. Preserve
all misses. No comparison at matched cost or extension to a general solver.

Frozen checksums (SHA-256):

```
820e6e81479b606f65c1c3889b32220446a62e2edd738b941a2fbe3be5a51e01 recipe-turn-thb/Tq6.npz
52a5df5ebd227c6e16ea83b57b8b22125f816fa364ea59098b0631a648bb56cc dirichlet-crossing/platen-fem.json
2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01 dirichlet-crossing/stresses.npz
```
