# Crossing with a bevel on the lateral opening and a perimeter round

[Protocol](opening-bevel-fit-protocol.md) · [Inputs](opening-bevel-fit/inputs.zip) ·
[Replay](../../scripts/experiments/opening_bevel/README.md) · [Blocker](../blockers/2026-12-18-opening-bevel-fit.md)

## Identity and geometry

`Ouverture-chanfrein-025.sc`, companion `5d015001…`, matches the archived
SolidCraft audit: through spline in the section, orthogonal blind spline
cut 40 mm deep, whole upper outside R2, then the **whole front opening**
bevel 0.25 × 0.25 mm. Not the variant with a lower stock bevel. The prior
P5 reference omitted the last edit. Its tensor, volume and energy were not
used for comparison. No changes were made to the CAD recipe or body.

* **Geometry:** [native replay](opening-bevel-fit/audit.json) reproduced the
  stored body with all three edits. The STEP exported from it imported as
  one solid in Gmsh. 115 parents; 716 knot boxes, 990 conforming analysis
  spans, 2,190 shared fragments. Existing [crossing and offset contract](../capabilities/transverse-profile-cut.md#whole-lateral-opening-on-a-synchronized-sweep)
  applies: the two separate approximation certificates are not an aggregate
  1 µm claim against ideal unquantized tools. No independent global
  injectivity proof or certification of the desktop display is inferred.
* **Map class:** [native classifier](opening-bevel-fit/classes.json) finds
  890 regular spans, 96 simple-edge and four sector cases. Not strictly
  positive on all closed spans. The two adjacent pairs at the largest fitted
  jumps are themselves regular, not singular rail cells.
* **Material check:** [direct knot-box integration](opening-bevel-fit/material.json)
  gives 166928.990218 → 166926.194296 mm³. The chamfer removes 2.795923 mm³,
  versus 2.795946 from the ideal parallel-strip formula using original
  perimeter 88.946670 mm. This diagnostic can detect an omitted edit which
  the global volume window alone would miss.
* **Analysis:** the numerical gates below concern one load and four offset
  lines, not local accuracy at the chamfer, the entire crossing or surface
  maxima. Map classification and two-order agreement are not an integrability
  proof for an arbitrary field. In the immersed case the gradients of each
  active polynomial piece are bounded on its closed leaf and the volume
  integrand pulls back with the determinant, not an inverse at the rail.
  This does not certify quadrature or rule out across-void support effects.

## Controls

Base fixed, flat end pressure 1 MPa, E=70000 MPa, ν=.33. FEM P4/P5 here
mean two different mesh resolutions with local cubic enrichment of a
quadratic H1 field. Same CAD, independent approximation and assembly. Gmsh
initially reported 7 and 10 inverted curved elements. The existing curvature
repair moved 77 and 115 mid-edge nodes respectively before acceptance by
its numerical Bernstein orientation screen. P4: 109204 tets, 593046 free
components; P5: 180346 tets, 999087 free. P5 volume 166926.294313 mm³,
loaded area 3066.957279 mm², compared with native area 3066.947842 mm².
The archived probes supply positions only; none are used to tune IGA.

The polynomial baseline is Rust Q2 with selective C¹, order 16. The fitted
rational trial uses actual local map degrees raised to at least two, the
map denominator, shared traces, selective matched gradient constraints and
rail compatibility from `affine_space`. Not the old collar or a new
U-spline prism fill. Its volume is reported from the identical native
partition's Q2 geometry integration, not as a second independent volume
estimate. The immersed field uses native-domain quadrature but an independent
physical quadratic THB lattice. Its five-level masks agree; six free
components differ between quadratures after small-support filtering, so
this tests sensitivity, not fixed-space convergence. No stress recovery.

## Results and verdict

**Native reconstruction passed. The immersed THB control passes this finite
comparison. Both fitted fields fail.** Do not generalize to other designs,
other loads or the continuous peak at a real corner. Protocol commits
`6e890d29`, `fed87edb` (additional arm) and `90fbe10b` (material check).
The first analysis was launched before all result files were available;
only the complete replay with both new FEM fields and both rational orders
is reported. No missing stations replaced or omitted.

[Metrics](opening-bevel-fit/metrics.json) · [Raw tensor arrays](opening-bevel-fit/stresses.npz) ·
[Local unit-span map diagnostics](opening-bevel-fit/distortion.json)

| Field | Free components | Energy N mm | Error % | VM relative L² %, A/B at 0.5 mm | A/B at 1 mm | Max native stress jump MPa |
|---|---:|---:|---:|---:|---:|---:|
| FEM P4 | 593046 | 1.893970 | 0.0271 | 0.357 / 0.354 | 0.339 / 0.374 | — |
| FEM P5 | 999087 | 1.894484 | — | — | — | — |
| Fitted Q2 | 12735 | 1.665502 | 12.087 | 39.645 / 41.141 | 34.267 / 35.254 | 42250.3 |
| Fitted rational q6 | 33465 | 1.705027 | 10.000 | 39.384 / 40.690 | 34.212 / 35.111 | 25275.0 |
| Fitted rational q8 | 33465 | 1.705027 | 10.000 | 39.385 / 40.690 | 34.212 / 35.111 | 20302.9 |
| Immersed THB q6 | 65964 | 1.882918 | 0.610 | 0.487 / 0.630 | 0.495 / 0.686 | 2.56e-13 |
| Immersed THB q8 | 65970 | 1.882978 | 0.607 | 0.474 / 0.584 | 0.487 / 0.663 | 2.86e-13 |

![Whole profiles and peak details](opening-bevel-fit/profiles.png)

All solves meet the equilibrium and volume/area gates. P4 to P5 changes
energy by 0.0271%, profiles by at most 0.375%, and primary peak station
positions by 0.053 and 0.051 mm. These shifts are comparable to the
immersed-to-P5 differences; no sub-station accuracy inference. The A 1 mm
location remains outside the protocol. B 1 mm moves by 0.318 mm between
references. Recomputing VM from principal stress differences confirms all
20 comparison profiles. These samples do not test local stress at the
chamfer lip: the nearest section is 5.5295 mm behind the entry plane.

| Probe | P5 peak MPa | Immersed q8 MPa | Peak error % | Motion mm | Tensor relative L² % |
|---|---:|---:|---:|---:|---:|
| A 0.5 | 6.59937 | 6.56894 | 0.461 | 0.0527 | 1.390 |
| B 0.5 | 6.47494 | 6.44817 | 0.413 | 0.0517 | 1.076 |
| A 1 | 4.97458 | 4.99306 | 0.371 | 0.0554 | 1.408 |
| B 1 | 4.80022 | 4.77062 | 0.617 | 0.1615 | 1.160 |

Both immersed orders retain the right/left primary maxima. Order changes:
0.00318% energy and at most 0.217% VM. At q8 maximum traction jump on
native contacts is 1.55e-13 MPa. Across 80073 independent THB leaf traces
(including the extension outside material, 8788 level transitions), maxima
are 9.07e-11 MPa tensor and 6.28e-11 MPa traction. Native contacts check
one global field at independently mapped positions, not separate THB jets.
All face diagnostics use 4×4 interior points and are not upper bounds.

Q2 misses the A primary lobe by 41.35 mm. Rational q8 locates the correct
lobes but misses B by 0.830 mm, A peak amplitude by 6.30%, and all four
profile gates. Order changes under 0.00001% energy and 0.003% VM do **not**
stabilize its worst jump. Neither failure proves a limit of fitted IGA:
the fields have different budgets and neither fitted solve is an h-ladder.

At Q2's worst point (20.77159, −24.91750, 35.67300 mm), parent `sweep/55`
meets `sweep/62`. Column lengths on the former are 0.00000303, 11.098 and
0.3415 mm with normalized determinant 0.725. At the rational worst point
(20.74916, 8.65074, 49.86114 mm), `band/sweep/53` meets `band/sweep/61`.
Here column lengths on the former are 1.258, 6.823 and 2 mm with normalized
determinant 2.38e-6. Local Jacobian condition numbers exceed 3.73e6 and
2.35e6 respectively. These are **derivatives on unit spans**, not thicknesses,
not global stiffness condition numbers and not evidence for actual stresses
of tens of thousands of MPa. Testing angle alone would miss the first case;
testing column lengths alone would miss the second. See the blocker before
attempting another fitted construction.
