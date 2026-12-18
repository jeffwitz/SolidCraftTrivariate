# Complete bevelled crossing: fixed-face repair and material-site trial

[Protocol](material-sites-protocol.md) · [Replay](../../scripts/experiments/material_sites/README.md) · [Baseline and independent FEM](opening-bevel-fit.md) · [Stop note](../blockers/2026-12-18-material-sites.md)

**Neither arm passes.** The first is rational fitted IGA on changed maps.
The second is a physical **meshfree** approximation with material sites,
not fitted U-splines, not a reconstruction of the native interior and not
the previous background THB space. No claim beyond one load and four lines
on the known, previously measured geometry. No production changes.

## Experiment

Use `Ouverture-chanfrein-025.sc` revision `5d015001…` with both crossing spline
cuts, external R2 and full lateral entry bevel 0.25 × 0.25 mm. Validate the
original audit digest and retain the existing STEP-based enriched NGSolve
P5 reference (999087 free components, 1.894484 N mm); do not use results from
the unbevelled trial. Base fixed; 1 MPa on the horizontal top only, E=70000 MPa,
ν=.33. Raw stresses on the same 8896 positions. Primary errors below are
relative L2 of von Mises on lines at 0.5 mm. A and B here and below refer to
the two different depths, not to different loads. Each native contact is
sampled at 4 × 4 interior Gauss points on each side, 2190 fragments. No
nodal recovery or peak interpolation. Reference peak ambiguity at A 1 mm
remains excluded from position gating. No line directly surveys the lip.

Initial protocol `130a401f`; after seeing pilot order-four energy, freeze the
finer spacing and MLS comparator in `6628593b`; separate fitted arm `08375700`
and comparator `8c868898`. Previous reports disclosed reference energy and
errors. This is not a blind new part. Neither arm uses probe positions or
values to construct the field. Read raw P5 tensors only after all solves.

| Field | q | Free | Half-work N mm | Error % | A % | B % | Worst sampled tensor jump MPa |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original fitted (archived) | 8 | 33465 | 1.705027 | 10.00 | 39.38 | 40.69 | 20303 |
| Repaired fitted | 6 | 33516 | 1.7050263 | 10.00 | 39.385 | 40.690 | 13402 |
| Repaired fitted | 8 | 33516 | 1.7050261 | 10.00 | 39.385 | 40.690 | 12330 |
| MLS pilot | 4 | 11679 | 1.867213 | 1.439 | 6.300 | 5.454 | 2.70e-12 |
| MLS pilot | 6 | 11679 | 1.867002 | 1.451 | 6.116 | 5.444 | 2.67e-12 |
| MLS fine | 4 | 47919 | 1.886264 | 0.434 | 2.393 | 2.092 | 1.81e-12 |
| MLS fine | 6 | 47919 | 1.886021 | 0.447 | 2.375 | 2.107 | 1.79e-12 |
| Immersed THB (archived) | 8 | 65970 | 1.882978 | 0.607 | 0.474 | 0.584 | 2.86e-13 |

![Full fitted profiles and physical-field details](material-sites/profiles.png)

All new volume/area deviations are below 0.1%, free residuals and numerical
resultant imbalance below 1e-8. MLS reaction is the residual action on the
prescribed translation lift `1 - z/H` (constant minus a free field); its
resultant is algebraically tied to the free residual, **not** an independent
surface-traction balance test. Each arm meets order sensitivity for global
half-work (<0.2%) and VM lines (<2%). This does not establish convergence of
traces or of the continuum maximum. No cross-method cost comparison.

## Fitted arm

[Reconstructed body](material-sites/chord/analysis-body.json) · [Measurements](material-sites/chord/metrics.json) · [Tensors](material-sites/chord/stresses.npz)

* Geometry: chord redistribution selects 17 of 115 parents without identifiers.
  A short end interval on a constant-weight single cubic row marks its parent.
  Elevate transverse linear degrees to two in the shared exact kernel. Only
  for rows strictly interior in both transverse directions replace the inner
  pair by `(2P0+P3)/3, (P0+2P3)/3`. Multiply homogeneous controls throughout
  by three for integer storage. The six parent faces are unchanged up to
  exact elevation and common scale; independent SciPy readback max difference
  3.56e-15 mm or less. Interface, embedded-edge and design-boundary records
  are identical. These are new parameter lines, **not a new topology**.
  No original document edited. Coverage relies on the original valid parent
  boundary, matching faces and preserved positive orientation: at regular
  values the degree counts positive preimages. No new global CAD proof.
* Regularity: accept only regular input and output spans on changed parents.
  Repeat whole-body structure and span audit; same ordered boxes and classes,
  890 regular, 96 simple-edge and 4 sector cells. No singular map edited.
  At the previously worst Q2 and rational samples, local Jacobian condition
  drops from 3735111 to 631 and 2351656 to 3265 respectively. Diagnostics
  only; not a bound on either map or on the stiffness system.
* Analysis: matched rational basis with original singular constraints. An
  initial attempt using boxes without rail metadata stopped before solving;
  the replay transfers only matching boxes and singularity data, never old
  displacements. Affine projection defect 1.29e-11. No improvement in the
  energy or VM lines of practical importance. At q6 the worst residual jump
  is now between band/sweep/69 and /74; at q8 it moves to band/sweep/55 and
  /62 (traction jump 10030 MPa). There the scaled determinant is near one,
  but one derivative has norm 3e-6 mm on the local unit domain. These are
  numerical differences, not physical stresses. The arm is unqualified.

## Physical-site control

[Pilot](material-sites/metrics.json) · [Fine](material-sites/fine/metrics.json) · [Pilot tensors](material-sites/stresses.npz) · [Fine tensors](material-sites/fine/stresses.npz)

* Geometry and map class: unchanged original 990-cell atlas. Thin native
  boundary and volume quadrature sites in seeded order, boundary first,
  anisotropic separation using the curvature markers of the original job.
  Pilot 3893 sites; fine 15973 sites. Spacing multiplied by 0.60, no nested
  space claim. Integrate volume on native metric panels (fine 1041536 and
  3515184 samples); integrate top at order 16.
* Analysis: at each evaluation point fit a complete quadratic with moving
  least squares (MLS), weights `(1-r²/9)⁴` inside radius three in local
  spacing units, zero outside. Differentiate both the weights (including
  spacing derivatives) and the moment inverse. Moment Cholesky and the ten
  reproduction identities including gradients are checked at evaluations.
  Multiply by distance to the base to enforce the clamp. It is the **raw**
  MLS basis that reproduces all quadratics. Weight and gradient vanish at
  cutoff. Native traces evaluate the **same** physical field from two maps;
  their agreement does not imply fitted basis compatibility. No global proof
  of moment rank, absence of coupling across voids, stiffness integrability
  on the whole body, or quadrature error. No background lattice functions.

| Fine q6 | VM error % | Tensor error % | FEM peak | MLS peak | Peak error % | Distance mm |
|---|---:|---:|---:|---:|---:|---:|
| A 0.5 | 2.375 | 4.711 | 6.59937 | 6.93774 | **5.12727** | 0.15455 |
| B 0.5 | 2.107 | 4.384 | 6.47494 | 6.44428 | 0.47353 | 0.15321 |
| A 1 | 1.814 | 3.689 | 4.97458 | 4.98828 | 0.27544 | 3.07476 (not gated) |
| B 1 | 1.653 | 3.261 | 4.80022 | 4.77367 | 0.55312 | 0.27842 |

Peaks in MPa. Fine q6 correctly identifies both dominant ends. Max traction
jump 7.19e-13 MPa. A 0.5 fails the 5% amplitude gate at **both** orders
(q4: 5.31439%); q4 also misses the B location (0.79829 > 0.75 mm). Pilot q6
selects the wrong end at B. Refinement helped on these two samples but is not
proof of convergence. Seven targeted tests and principal-stress readback of
24 line comparisons; no general integration run. See the stop note before
starting further variants.
