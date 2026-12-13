# Bounded diagnostic protocol for the tutorial pocket

Freeze before the area-weighted diagnostic and independent FEM run.
The earlier 32 by 32 unweighted sampling of one interface and h0–h2
Rust solutions are exploratory inputs, not held-out predictions.
Base 04252ed3, archived feature SHA256
`886c6fde5c38bf75357f66c45363d977bd23d6f610ad47e57e23f219d0012af2`
and job `0b8e2d6c5f38947fca76f66a2964ae1b86f3708abd7e04a49180497c2c556207`.
The one fixed case is the 8 by 8 by 7.2 mm plate with central radius 1 mm
pocket of depth 1.8 mm and circular lip radius 0.0625 mm.
Clamp the base, load the flat upper face with -1 MPa along z,
E = 70000 MPa and Poisson ratio 0.33.

* Compare Rust certified Q2 C0 h0, h1, h2 at q8. Report sampled RMS
  traction mismatch on all internal faces and separately across parents,
  using physical surface weights and 4 by 4 interior Gauss points.
  Repeat with 8 by 8 on the same solutions as a sensitivity check.
  Check displacement jumps below 1e-10 mm. Require decreasing interparent
  RMS before presenting h2 as an improvement. No local accuracy threshold.
* Independent conventional FEM check with Gmsh OCC and scikit-fem quadratic
  tetrahedral displacement. Construct the ideal solid independently with
  the dimensions above. Compare coarse and finer sizes 1 and 0.65 mm,
  reporting geometry discretization, loaded area, total force, energy,
  and mean top displacement. Check the fine mesh loaded area within 1%,
  free residual below 1e-8 and h2 energy within 3% of fine FEM. Record
  failures. Do not equate agreement of global responses with local convergence.
* Hold back an affine constant-stress patch for the indicator tests.
  This exercise makes no claim across geometries. No stress smoothing.
