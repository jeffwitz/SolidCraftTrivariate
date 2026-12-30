# Public SolidCraft replay and the stress at a concave fillet

30 December 2026 · [Protocol](../public-fem-replay-protocol.md) ·
[Recipe](../../../benchmarks/fem-reference-parts/README.md) ·
[CAD and studies](drawings.zip) · [Raw observations](observations.zip)

**The original energy comparison hides a large local error.** On the
stepped shaft the native solution at 49,440 unknowns misses the reference
energy by 0.042%. Yet the largest principal stress drops abruptly at
36.87° inside the fillet. The displacement is continuous at the joint. The
stress obtained by differentiating it is discontinuous. A field refinement
on the same maps reduces the measured one-sided difference from
56.29 to 0.17 MPa. This control is exploratory. The delivered
FieldCraft studies use the original solver settings.

![Stress profile, junction and one-sided measurement](shoulder.png)

## What was replayed

The [submission](../../../benchmarks/fem-reference-parts/ORIGIN.md)
contains the sources and departures from the originals. This is a public,
non-blind replay. The nine loaded cases include a half lug, a 3D bracket
with a distributed resultant, a fully clamped stepped shaft, a HexMe
bridge and **five simplified** MAMBO models. The six cases from the
meshing collections have benchmark loads. They have no published
elasticity targets here.

* The production code is kernel `81508f678` and FieldCraft
  `a45157dae` (merge trees `8baf1f409` and `8a1c4e2a8`).
  The pinned recipe copies the diagnostic programs into a temporary
  build. A second executable records the parent at actual probe reads.
  Only that instrumented build adds logging to the isolated host sources.
  Neither working copy nor the initial executable is changed. The local run used the same code and release profile in stages.
  The first design-only stage used the development engine while the release build ran. All nine .fc, STEP and face inventories were rebuilt byte for byte with release before pairing the analysis receipts. All 20 trivariate bodies also matched byte for byte across the drawing recheck. Their own STEP headers include the export time.
* Ten SolidCraft 0.63 drawings include both lug halves as one full
  design and a separate half model. The CAD is an editable timeline.
  The placed body, STEP and placement audit are separate companions.
  All ten edited timelines reopened and produced different volume data
  from their originals. See `dimensions.csv` in the archive.
* For eight drawings OCCT measured zero missing and extra material
  against the saved STEP, including the edited versions. For the rod
  and fork the native copy uses explicit bounded contacts. The largest
  displacement bound over the four copies was 2.8113e-05 mm, at most
  9.3715e-07 times the local size. Both cuts against a separately rebuilt
  moved operand measured zero. Do not equate that to exact coincidence
  with the original CAD. Direct subtraction was inconclusive on the rod.
  On the unedited fork it measured 0.00171 mm³ missing and 0.00269 mm³
  extra. The original drawing and its selected faces are unchanged.
* The command engine opened the nine embedded .fc studies in fresh
  directories without access to .sc files in the study folder. The Solve dispatcher ran all ten original steps and all ten steps after editing, including both half-lug modes. Updating with `geometry.open` in keep mode preserved model.json content and reported no stale selection. Each edit changed the measured volume. The revised solves check recalculation and balance only. See [saved studies](saved.csv).
  The release grid sweeps use `solve.static.iga`. The two independent
  exports on opening and reopening agree byte for byte per case. Gmsh
  4.15.2 meshes that labelled design STEP for Code_Aster 18.2.1.
  The original host and the placed spline solid remain distinct in
  the two bounded cases. This exercise used no graphical window.
* Of the 68 spline rows, 66 solved. The last edge-graded settings for the lever and fork exceeded the stiffness budget. Of the 60 primary FEM rows, 59 solved. The last graded fork mesh at 788,769 unknowns exceeded the 700,000 limit. This skip was absent from the submitted 127 rows. It is the only additional status. All previous spline counts and rounded energies agreed at the frozen tolerance.
  The comparison keeps the two lug work steps separate. For work it
  uses the original unprobed TETRA10 ladder. An additional twelve FEM
  records locate the bore stations. For the lower half of the hole we
  first add the displacement vectors and the six-component stress tensors
  at matching points, then compute magnitudes. Maxima cannot be added.

## Work in N mm

The table gives the largest *observed* work on either side, with the
corresponding displacement counts. The sign is IGA minus TETRA10,
divided by TETRA10. For each family and the two finest completed spacings
see [increments](increments.csv). The [ledger](ledger.csv) includes
failed settings. [Energy](energy.csv) has the associated grid and change
against the original FEM run for every step.

| Case | Step | IGA | DOFs | TETRA10 | DOFs | Difference |
|---|---|---:|---:|---:|---:|---:|
| `abaqus_lug` | SYM | 50.3085 | 37,824 | 50.2889 | 28,164 | +0.039% |
| `abaqus_lug` | ANTI | 2333.94 | 37,308 | 2330.78 | 176,139 | +0.135% |
| `ansys_corner_bracket` | LOAD | 6.02353 | 62,652 | 6.02117 | 28,296 | +0.039% |
| `calculix_stepped_shaft` | LOAD | 5132.69 | 49,440 | 5133.22 | 168,438 | -0.010% |
| `hexme_bridge` | LOAD | 0.10005 | 36,720 | 0.0999828 | 204,882 | +0.067% |
| `mambo_m1_flange` | LOAD | 7.69461 | 208,248 | 7.6158 | 231,693 | +1.035% |
| `mambo_s1_plate` | LOAD | 2.4311 | 111,990 | 2.42698 | 107,709 | +0.170% |
| `mambo_s22_lever` | LOAD | 9.28537 | 27,516 | 9.38327 | 424,245 | -1.043% |
| `mambo_s8_fork` | LOAD | 12.6797 | 34,395 | 12.8968 | 272,322 | -1.683% |
| `mambo_s9_rod` | LOAD | 321.189 | 107,490 | 318.788 | 249,306 | +0.753% |

Different domains, non-nested spaces, load integration and quadrature
prevent an accuracy ranking by the largest work alone. In particular
the stepped shaft illustrates why this quantity cannot qualify a stress
field. The largest change from the submitted FEM maximum was 0.0223% on the lug. The finer spline settings on the lever and fork remain unresolved due to the budget. The maximum measured imbalance across the original spline solves was 5.36e-07 N relative to the independently prescribed resultant.

![All completed strain energies by grid and number of unknowns](energy.png)

## Local comparisons

* The [published lug example](https://abaqus.uclouvain.be/English/SIMACAEGSARefMap/simagsa-c-ctmmeshconverg.htm)
  reports a vertical travel of about 0.315 mm and a bore stress
  near 345 MPa. At the lowest generatrix of the bore (90°) on the skin and
  at mid thickness the downward displacement is 0.31513 and 0.31519 mm
  from IGA, and 0.31496 and 0.31501 mm from TETRA10. Its Euclidean
  magnitude at mid thickness is about 0.318 mm in both. The largest
  sampled von Mises values are 346.50 and 339.57 MPa at 130°.
  These numbers use the finest boundary-graded setting on either side.
  The finest **uniform** FEM signals 342.69 MPa, so there is appreciable
  sampling and mesh uncertainty in the local comparison. The 34
  positions do not establish the continuous maximum.
* The [CalculiX example](https://github.com/calculix/CalculiX-Examples/tree/master/Linear/StressConc)
  has a [219 MPa contour](https://github.com/calculix/CalculiX-Examples/blob/master/Linear/StressConc/Refs/worstps-zoom.png)
  with axial restraint. Both 3D solvers here have a fixed large end.
  No Abaqus, Ansys or CalculiX executable was run. On the 5° stations
  the original edge-graded spline gives 230.93 MPa, while the
  finest uniform and graded TETRA10 results are 217.51 and 216.07 MPa
  respectively, all at 20°. The last uniform tetrahedra give 192.20
  and 177.67 MPa at 35° and 40°. Code_Aster uses recovered nodal stresses. The independent
  meridian and spline checks below both differentiate displacement
  directly.

### Independent resolution check

The axisymmetric Q2 solve uses analytic coordinates, hoop strain and the
radial integration weight. It shares no trivariate builder, matrix
assembly or field evaluator with either 3D solve. The straight annulus
case had 1.31 × 10⁻¹⁴ mm maximum displacement error under uniform tension.
The resultant was checked against 100 π (25² − 10²) N. The meridian
assembly also checks volume against the closed form.
[Resolution record](reference.csv) includes axial and clamped ends.

The first common qualifying resolution has 64 intervals on the arc. On doubling from 32, the clamped work changes by 0.0022% and the principal profile by 0.456% of the peak. The resulting clamped reference has 5,134.848 N mm and a peak of 216.767 MPa. Axial-only support gives 216.902 MPa. At 128 intervals the clamped peak is 216.495 MPa and the profile change is 0.167%. The support choice cannot explain the observed gap. These are numerical reference checks, not bounds on the exact solution.

### Locate the jump before attributing it

At azimuth 0° the two 5° stations give 219.38 and 156.37 MPa. Tighten the angular distance to the joint on each side to 0.1°, 0.01° and 0.001°. The absolute differences are 55.694, 55.494 and 55.509 MPa. The measured difference survives the distance change and is larger than 2% of the reference peak. On the matched coarse space at 6,168 DOFs, doubling quadrature order from 6 to 12 changes the maximum difference from 98.56 to 97.86 MPa. Quadrature alone does not remove it.

The 180° angle is the smooth exterior boundary in the meridian.
The three sectors on each side of the azimuth seam have angles
37.43°, 82.31° and 60.26°. The smallest signed determinant of the
**unit** corner directions is 0.608. The six incident parents are
regular there. There is no single collapsed 180° cell at this location.
The common displacement trace couples the values, leaving different
normal derivatives possible. These values come from direct queries on
each parent at the same physical point, without stress averaging.

| Field | DOFs | Work error | σ₁ gap (MPa) | Max traction jump | Component error | von Mises, inside |
|---|---:|---:|---:|---:|---:|---:|
| Uniform 12 mm | 37,044 | -0.045% | 51.42 | 34.13% | 14.70% | 26.50% |
| Uniform 8 mm | 94,380 | -0.018% | 41.26 | 24.99% | 10.55% | 17.96% |
| Uniform 6 mm | 154,284 | -0.008% | 27.80 | 18.89% | 7.69% | 13.93% |
| Submitted spline setting | 49,440 | -0.042% | 56.29 | 35.30% | 14.90% | 26.83% |
| Tangential, depth 2 | 55,104 | -0.041% | 60.00 | 34.92% | 14.20% | 26.87% |
| Inward, depth 2 | 61,920 | -0.002% | 6.41 | 7.31% | 8.18% | 7.09% |
| Inward and both contacts, depth 2 | 75,168 | -0.001% | 8.15 | 7.57% | 4.51% | 5.31% |
| Inward and both contacts, depth 3 | 89,904 | -0.000% | 0.17 | 1.41% | 2.08% | 1.35% |

For the traction diagnostic the same normal is used on both sides of
each touching interface. The percentage is the maximum norm of
(σ⁺ − σ⁻) n divided by the reference peak. The [full results](interfaces.csv)
also use the nominal 100 MPa traction as a second denominator.
There is no sharp reentrant edge on this smooth arc.

### Change the join, then hold all geometry fixed

In a second, exact annular partition the meridian circle meets the
straight faces at the two tangent contacts. The test changes the
parameterisation and parent layout too. The three variants keep the
radial and circumferential partitions fixed and use either no internal
joint, one at 36.87°, or one at 53.13°. With the 8 mm setting the
largest one-sided gap at the internal joint is 0.18 MPa at the old
station and 0.10 MPa at the shifted one. However, the gap at the first
contact is about 29 MPa in **all three**. The principal peak error is
2.54–2.55%, the component error about 10.58% and von Mises about 7.66%.
These alternatives fail both local criteria. Moving a joint alone is
insufficient.

![Normal and tangential knot controls at an unchanged CAD boundary](knots.png)

The second control keeps all 24 design volumes, 40 interfaces and the
original field knots. Only the displacement spaces gain knots. Refining
along the arc alone leaves a gap of about 60 MPa. Refining **toward** the
arc instead brings it to 6.41 MPa at depth two. The two tangent ends
still need resolution. Grading toward the arc and the two ends at depth
three gives a sampled peak near 215.39 MPa (−0.64%). The largest component
and von Mises discrepancies on the arc are 2.08% and 1.44% of the
reference peak. The maximum principal profile discrepancy drops from
15.81% to 0.98% or less. The largest sampled free traction falls from
35.03 to 5.67 MPa or less. At the two contacts the differences in σ₁
against the adjoining straight walls are at most 2.40 MPa.

All figures are finite samples. The original rule checks the peak
against 2% and the largest individual cylindrical stress component
error and von Mises error against 5% of the reference peak. The
principal profile, free traction and internal traction are reported
independently. The 17° and 31° meridians supplement the 0° meridian.
No strip at a contact has been removed. See [profiles](profiles.csv).

The [supplementary probes](interior-check.md) include seven directions
into the material at each of the three stations and four distances down
to 0.00005 mm. All 252 internal and 18 straight-wall observations per
solve are retained, including the parent addresses. See the [aggregates](interior.csv)
and the [finer reference](interior-sensitivity.csv). At depth two the
combined refinement meets the surface criteria yet reaches 5.37% in a
component and 5.31% in von Mises in the material. At depth three the
maxima over those extra probes are 1.80% and 1.35% versus the 64-interval
reference, 1.62% and 1.31% or less versus 128. For the original setting
the corresponding von Mises errors are 26.83% and 26.91%.

### Which side did the point query choose?

A second control inserted exactly the same field knots in two ways. It
keeps the displacement space fixed. A first comparison by physical
coordinates [failed](parent-pair.md). The inverse landed in different
parents for 11 of the 270 interior and wall probes. The displacement
difference stayed below 7 × 10⁻¹⁷ mm. The largest stress component
difference was 0.00633 MPa, with 55 component checks failing the original
tolerance.

For both fields we then evaluated the **same 1,206 parent and parameter
tuples**, including both incident choices. The maximum difference between
corresponding stress components was below 9 × 10⁻¹¹ MPa. Every original
observation was recovered in its own parent. This [paired test](address-check.json)
explains the mismatch. Stress on a shared face needs a side label even
for two numerically equivalent fields.

The [host probe comparison](probe-precision.md) exposed another
side ambiguity. Of 54 principal readings in the common azimuthal plane,
18 differ by more than 0.01 MPa at the analytic stations and 20 at the
literal stored triples. The largest discrepancies are 0.203 and
0.238 MPa. **Both coordinate-only checks failed.** The
[observations](stored.csv) and [verdicts](checks.json) retain them.

The [separate observation build](host-parent.md) logged the actual
FieldCraft inverse, including the search radius and parameter address.
The field uses the same reference coordinates, up to 1.43 × 10⁻¹⁴ mm
of numerical conversion. The resulting [chosen side](host.csv)
differed from the direct literal lookup in 24 of 54 cases. With those
actual addresses, all six components at all 54 locations match the
original FieldCraft responses to within 3 × 10⁻¹⁴ MPa. The same STEP,
counts, displacements and work survived instrumentation. The sub-MPa
sampling discrepancy cannot account for the large discontinuity along
the fillet. It does show why a stress probe on a face should return both
sides, their parent labels and a common normal.

![Stress errors measured on rays inside the three sectors](interior.png)

**Conclusion.** On this fillet the evidence points to the resolution of the displacement
gradients near a regular multi-block junction. The peak and local stress
criteria fail on the submitted setting despite good strain energy.
A genuine sector singularity elsewhere would need a separate analysis.
There is no reason to smooth the reported peak, remove a strip, change
the CAD partition or increase the global degree on this evidence.
The finer space passes the sampled checks **on this problem**. The
refinement was designed after observing this case. Independent shapes
and loads are needed before adopting it as a product default.

## Other constructor evidence

The seven unloaded histories do not enter any mechanical total.
Two reach placement (`rod_web_from_0` and `lever_open_top`).
The other five remain refusals on the pinned version. `rod_three_eyes`,
`rod_web_from_minus_10` and `tube_on_plate` each report an unresolved
one-sided vertex. `lever_tangent_top` reaches the span budget and
`flange_eight_holes` reports a nonpositive planar corner.
All seven can be opened as editable drawings in the diagnostics folder
of the raw archive.
The two web variants have zero measured material difference in
both directions. The web endpoint is internal to the eye. This is
a regression witness for removing immaterial construction points before
partitioning. No fixture-specific admission or deletion of a legacy
path was made in this study.

## Reproducibility

Use `make check-fem-reference-parts` for the lightweight receipt and
archive checks. The [full recipe](../../../benchmarks/fem-reference-parts/README.md)
builds the paired tools, recreates the drawings and edits, then solves
and plots the benchmark sequentially. The raw archive includes
`environment.json`, `tools.json`, `sha256.json`, individual receipts,
all retained solutions, diagnostic samples and displacement grid
definitions. Hashes refer to this run, including generated transport
files. Gmsh topology and solve times are not deterministic. Large
scratch files are excluded. This comparison makes no timing claim.
