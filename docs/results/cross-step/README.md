# A circular bore across the edge of a raised pad

**24 December 2026 · Offline experiment.** Both whole parts passed
the [82 frozen checks](criteria.csv) against independent cubic FEM on
SolidCraft STEP. A through drill removes a complete disk from the lower
section and a circular segment from the upper one. The edge of the pad
passes through the bore axis in the development case and misses it by
3 mm in the reserved repeat. The two sides of the joint use different
field grids. Strong displacement elimination needs no weak tie.

[Protocol](protocol.md) · [Geometry audit](geo.log) ·
[All primary runs](fields.csv) · [Probe details](sites.csv) ·
[Additional FEM comparison](reference.csv)

![Crossing probes on both levels](crossing.svg)

## Physical results

Both parts use a 48 × 32 × 8 mm stock, an 8 mm high rectangular pad
and a vertical drill. The three [SolidCraft commands per part](../../../scripts/experiments/strong_fem/crossing.json)
feed the offline native builder and SolidCraft CLI separately. Each
pair yields one valid solid per side, matching boxes and zero measured
missing and extra material. All 26 native parents have regular maps
under the Rust span check. The temporary matching view has 30 cells.
A conforming control is therefore possible on both geometries.

| Case | Radius | Offset | Volume (mm³) | Loaded area (mm²) | Load centroid (mm) |
|---|---:|---:|---:|---:|---|
| Diameter | 4 | 0 | 14,276.814 | 298.867 | (30.614, 16, 16) |
| Chord | 5 | 3 | 13,874.222 | 276.818 | (31.290, 16, 16) |

Clamp the whole stock side x=0. Apply 1 MPa towards −Z on the
remaining pad top. For radius r, offset d and half chord s, the
removed segment has area r² acos(d/r) − ds and first moment 2s³/3
about the vertical diameter in plan. Subtract these from the full
pad to check force and moment independently. The same segment removes
material over the pad height. Use E=210000 MPa and ν=0.3.

Entries below are percentages. Stress is the norm of the concatenated
full tensor differences divided by the corresponding FEM norm, separately
for each [fixed group](../../../scripts/experiments/strong_fem/cross_sites.py).
Six probes surround the two crossing points, six each lie below and
above the joined arc, six near the exposed arc and eight near the
opposite straight edge. The points avoid singular edges.

| Case and grid | Free unknowns | Work | Below arc | Above arc | Crossing | Free arc | Straight |
|---|---:|---:|---:|---:|---:|---:|---:|
| Diameter n=2 | 9,645 | 1.004 | 8.057 | 9.919 | 8.918 | 7.849 | 6.475 |
| Diameter n=3 | 27,249 | 0.411 | 3.563 | 5.179 | 2.574 | 3.494 | 5.957 |
| Diameter n=4 | 56,349 | 0.189 | 3.262 | 6.319 | 2.690 | 1.458 | 2.064 |
| Diameter aligned | 76,761 | 0.184 | 2.688 | 6.326 | 2.681 | 0.901 | 2.545 |
| Chord n=2 | 10,461 | 0.871 | 8.570 | 9.900 | 6.071 | 7.263 | 6.791 |
| Chord n=3 | 27,249 | 0.344 | 2.884 | 5.984 | 2.771 | 1.860 | 5.067 |
| Chord n=4 | 57,549 | 0.153 | 4.628 | 4.839 | 2.162 | 1.786 | 2.732 |
| Chord aligned | 80,175 | 0.149 | 1.739 | 4.755 | 2.167 | 1.678 | 2.550 |

The nested grids use **26.6% and 28.2% fewer free unknowns** at n=4.
The aligned control is more accurate just below the joined arc,
especially on the offset cut. Agreement at the crossing alone would
hide this difference. The upper grid is identical in each pair.
Some stress errors increase at the final level. The results do not
establish a convergence rate, edge peaks or a runtime gain.

- The largest final nested displacement and von Mises gaps across
  all groups are 0.261% and 1.885% or less. Work changes by 0.222%
  and 0.192% from n=3. Increasing planar Gauss order from eight to
  twelve changes work by less than 4e-9%.
- Rigid modes give normalized residuals below 2e-17. Relative errors
  in nine affine strain energies are below 2e-12. Internal quadratic
  form and external work agree within 1e-11 relative. IGA load, volume,
  balance and solution residuals stay below 4e-11.
- Estimated diagonally scaled clamped stiffness condition numbers in
  millions are 2.36 vs 2.65 and 2.81 vs 3.49, nested vs aligned.
  These estimates concern the specific grids and basis.

## Reference sensitivity

Netgen and NGSolve independently mesh and solve the actual host STEP.
The two solvers share the prescribed material, probe positions and
stress postprocessing. The primary references have 178,587 and
178,086 free unknowns. The checks at 85,470 and 85,326 unknowns give
work differences of 0.064% and 0.069%. The largest tensor differences
are 1.848% and 3.562%. Across the FEM runs the relative curved mesh
volume error stays below 9e-7. Relative applied force and normalized
moment errors reach 2.26e-6 and 1.33e-6 respectively on a coarse
FEM mesh. The 1e-6 applied-wrench criterion was specified for IGA.

At the offset crossing, FEM sensitivity exceeded the initial IGA
gap. The [supplement](reference.md) froze a third discretization after
that observation. At 246,213 free unknowns the preceding fine FEM
differs by 0.6405% in crossing stress and 0.0314% in work. The nested
and aligned crossing gaps against this third mesh are 2.0745% and
2.0832%. Below the joined arc the difference persists, 4.757% vs
1.582%. The third solve leaves the original verdict unchanged.

## Construction and scope

The [geometry builder](../../../scripts/experiments/strong_fem/cross_geometry.py)
uses integer millimetre inputs, a centered transverse bore position on
an axis-aligned pad edge, offset between zero and 3r/5 and an integral
half chord. It requires space for a square ring and a remaining straight
pad extension. The circular profile is exact on this admitted input.

- Join eight rational sectors between the circle and a surrounding
  square. For linear polynomials p and q, the local homogeneous circle
  is r(p²−q², 2pq) with weight p²+q². Translation is homogeneous.
  The identity follows by squaring. A side of the pad is represented
  by two straight radial boundaries ending on the chord endpoints.
  The rest of the lower plate uses rectangular spans.
- The [native assembly](../../../scripts/experiments/strong_fem/cross_body.py)
  shares four entire rational sector caps and two partial rectangular
  caps. It checks side coincidence and accounts for free portions.
  Rust validates the oriented body before export. The common contact
  is planar and has a curved boundary. Both levels share sector maps.
  This construction does not overlay independently parameterized arcs.
- The [field transfer](../../../scripts/experiments/strong_fem/cross_trace.py)
  tests homogeneous map agreement up to constant scale at an unisolvent
  2 × 3 set for degree (1,2) or lower. Every fine element lies inside
  one coarse element. To obtain a fine nodal value at a mapped point,
  multiply the coarse Q2 tensor Lagrange coefficients by the respective
  coarse nodal weights and divide by the denominator at that point.
  The scaled denominators agree. Both numerators are biquadratic on
  the fine element, so equality at nine nodes proves identity on the
  entire rectangle. Rows are constructed and compared over rationals
  before conversion to floating point.
- In-plane coupling must reduce to identification. Shared slave rows
  must agree exactly from every adjacent cap. At n=4 this covers 73
  and 75 repeated rows respectively. Of 837 and 887 scalar slave nodes,
  472 and 522 require interpolation. They touch 365 and 399 coarse
  nodes respectively. Each row uses at most nine nodes from one lower
  element, at depth one. All lower unknowns and all upper unknowns
  above the joint are retained, so the lift has full column rank.
  The pad never reaches the clamped stock boundary.

The 50 seeded geometry checks test circle and contact identities.
Only the two specified parts have host and mechanical results.
The partition is constructed around the bore on both levels. These
tests do not establish general Boolean construction, arbitrary offset
support or production readiness. The next geometric restriction worth
removing is the transverse centering of the bore. A useful repeat
should keep a below-arc accuracy check and a matched control.

## Reproduction

Protocol and FEM at `dc855f88a`, IGA at `783c29135`, supplementary
mesh at `25208103d`. Use the [prior environments](../strong-coupling-fem/README.md)
with Python assertions enabled. Stages were run using the existing
offline Rust binaries and separate solver processes. This wrapper
rebuilds the binaries and runs the stages serially in a fresh directory.
Remeshing and solver ordering can affect the final digits.

```bash
bash scripts/experiments/strong_fem/cross_step.sh /tmp/cross-replay "$freecad_python"
```

Data-only replay from the review bundle uses

```sh
export PYTHONPATH=$PWD/scripts/experiments/strong_fem
python3 -m unittest test_cross_step test_level_faces test_loaded_corner test_leaves
python3 "$PYTHONPATH/cross_report.py" --supplement
python3 "$PYTHONPATH/cross_plot.py"
python3 review.py
```

Compare fields.csv, criteria.csv, sites.csv, reference.csv and crossing.svg
against docs/results/cross-step. Work and field gaps are percentages.
Equilibrium, volume, energy and spectral residuals are ratios.
