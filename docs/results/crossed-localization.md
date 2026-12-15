# Where does the crossed cut concentrate stress?

**Single-case finding.** The physical C¹ grid used in the original result
places the high stress too far up the flank of the right tip. A whole-solid
FEM calculation with **995,340 free displacement DOFs** locates the concentration much closer to the tightest bend
of the sketch. On the primary line 0.5 mm inside the material, the maxima
are **2.81 mm apart**. The cubic-enriched FEM passes the prespecified
convergence tests there. The maximum over the entire 3D boundary remains
unresolved.

This compares a saved solution with a more finely discretized reference.
It cannot rank the methods at equal cost. The previous
[physical-grid checks](../reviews/physical-grid.md) concern continuity
and a different, loaded-end location.

The [local THB follow-up](physical-thb.md) uses the same geometry, FEM fields
and stations. Both 0.5 mm peaks move to the FEM stations at depth five.

## Elapsed time on the whole solid

| Field | Free displacement DOFs | Calculation (s) | Full command (s) |
|---|---:|---:|---:|
| Physical C¹ grid | 14,316 | 31.98 | Unrecorded |
| FEM P2 with local P3 (P5) | 995,340 | 105.78 | 107.13 |

The calculation includes assembly, solution and equilibrium checks.
IGA starts with certified charts. FEM starts by reading an existing mesh.

The full command includes the calculation, startup and output. The FEM
command also samples the volume. Both timers exclude mesh generation
and section plots. These single runs used different work budgets and
cannot establish a speed ranking.

## The same two points in the same section

![Paired stress maps and right-tip details on one physical scale](crossed-localization/section-0.png)

The section goes through the displayed maximum. At Y = −19.4705 mm,
the following values come from direct evaluation on a shared 0.05 mm
grid in XZ. Stress is in MPa. A and B label the largest sampled values
of each field in the plotted window.

| Sample | X (mm) | Z (mm) | Physical C¹ IGA (14,316 free) | P2 FEM (1,264,617 free) | FEM with local P3 (995,340 free) |
|---|---:|---:|---:|---:|---:|
| A · IGA peak | 29.65 | 32.65 | 7.139 | 3.126 | 3.086 |
| B · enriched FEM peak | 31.80 | 31.00 | 5.325 | 15.320 | 15.220 |

The peaks in this raster are 2.71 mm apart. A and B lie only about
0.005 mm from the native wall. This makes them useful for showing where
the two fields differ and particularly sensitive to boundary approximation.
The cubic series gives 15.078, 15.147 and 15.220 MPa at B.
The profile tests below keep a fixed physical distance from the wall.

The 213,346 exported IGA points gave 7.140470 MPa at
(29.596205, −19.470499, 32.667543) mm. Directly differentiating the
order-12 displacement spline there reproduces this value. Sampling the
native wall more densely in the same plane gives 7.149 MPa. Neither
changing the display grid nor suppressing lines between volumes moves
the IGA peak back to the tip.

## Curvature and load path

Curvature alone cannot determine the maximum. In the
[Kirsch solution for a circular hole](https://www.fracturemechanics.org/hole.html),
the radius is constant and the tensile axis selects the two most loaded
points. In this part the surrounding ligaments, the second opening and
the boundary conditions vary in three dimensions. The sketch curvature
is a geometric landmark, independent of the stress solve.

For the planar lateral profile we evaluate
κ = |x′z″ − z′x″| / (x′² + z′²)^(3/2). On the constant-weight cubic
pieces, write D = x′z″ − z′x″ and G = x′² + z′². Test one-sided endpoints
and interior roots of 2D′G − 3DG′. All locations below are in XZ.
The [curvature script](../../scripts/experiments/crossed_localization/curvature.py)
uses rational endpoint differences and floating-point polynomial roots.

* The requested spline has its tightest bend at (31.8381, 30.7739) mm,
  κ = 0.99266 mm⁻¹, R ≈ 1.007 mm. B is 0.23 mm from it, A is 2.88 mm
  away. At the left tip the local radius is about 1.36 mm.
* The realized right-tip extremum is at (31.8382, 30.7726) mm.
  The actual wall has **two other extreme one-sided curvatures** at
  X = 20.749158 mm, Z = 25.856343 and 34.736725 mm.
  Two control polygons have final X increments of 0.000001 mm.
  Endpoint differentiation gives about 6.27 × 10⁷ and 3.84 × 10⁷ mm⁻¹.
  These very short transitions are below the spatial resolution of either
  calculation. The chart below marks the sketch extrema. Neither mesh
  measures stress at the scale of these transitions.
* The 72 realized spans close to within 8 × 10⁻¹⁵ mm numerically.
  The largest one-sided tangent mismatch is 0.287°. Curvature at a
  tangent discontinuity has no single classical value. Positional
  accuracy of an approximation alone gives no bound on its curvature.

## Fixed-distance comparison

![Both ends of the profiles at a half millimetre into material](crossed-localization/traces.png)

The lateral wall is extruded along Y. Read the front segments from the
native boundary regions. Follow the lower branch from left to right and
return along the upper branch. Sample 2,224 nearly equally spaced arc
stations (0.040 mm spacing, using 801 parameter samples per span to
invert arc length). At each station step along the unit normal into
material. Both methods evaluate the stress at these same points using
their displacement gradients and the isotropic law. Take von Mises
before any plotting. No smoothing, nodal recovery or fitting is applied.
The gate uses the Euclidean movement of the maximum in physical space.
The relative L² difference below is the discrete norm along the wall
divided by the corresponding FEM norm. The IGA has 14,316 and the
locally enriched FEM has 995,340 free displacement DOFs.

| Y (mm) | Offset (mm) | IGA peak (MPa) | Local P3 peak (MPa) | Relative L² difference | Location difference (mm) | Local P3 gates |
|---:|---:|---:|---:|---:|---:|---|
| −19.4705 | 0.5 | 5.971 | 6.593 | 47.94% | 2.81 | Pass |
| −19.4705 | 1 | 4.768 | 4.969 | 29.50% | 4.54 | Movement fails |
| −14 | 0.5 | 5.758 | 6.472 | 48.78% | 39.38 | Pass |
| −14 | 1 | 4.610 | 4.801 | 29.79% | 5.14 | Pass |

On the primary trace the FEM maximum is at (32.0275, −19.4705, 31.6378) mm.
There the IGA field gives 4.599 MPa. At the IGA maximum on this trace,
FEM gives 2.969 MPa. Agreement of the two maximum magnitudes alone
would miss most of the error.

On the [held-out section](crossed-localization/section-1.png) the
39.38 mm difference means a **switch of tips** on the 0.5 mm trace.
The left and right enriched FEM maxima are close, 6.472 and 6.298 MPa.
IGA gives 5.320 and 5.758 MPa. Closer to the surface, the highest
raster pixel still lies at the right tip. The second plane was held out
from the choice based on the display. Both planes receive equal local
refinement in the cubic series.

## FEM convergence and failures

DOFs count independent displacement components after essential constraints.
The L5 and P5 solves share their tetrahedra but have different DOF counts.

The [quadratic protocol](crossed-localization-protocol.md) was frozen in
fb0346d8. The [supplementary degree check](crossed-localization-p-protocol.md)
was frozen in b7871739 after observing the L4 to L5 failure and before
any cubic solve. Meshes L3–L5 support a second field with cubic edge
and face modes on tetrahedra with a vertex within 1.5 mm of the probes.
The labels P3–P5 below identify these three meshes. The enriched
polynomial degree is three throughout that series.

The calculation column uses the elapsed seconds printed by `fem.py` with
the energy and reactions. The command column uses the elapsed wall time
from GNU `time` for that same invocation. For each of the nine runs,
the mechanical values in the log match the JSON file checked against
its [archived digest](crossed-localization/run.sha256). The times come
from the logs. P3–P5 reuse the L3–L5 meshes. Neither timer includes meshing.

| Run | Tetrahedra | Free DOFs | Calculation (s) | Command (s) | Energy (N mm) | Primary trace peak (MPa) | Raw volume peak (MPa) | Y of raw peak (mm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| L1 | 53,787 | 258,546 | 17.87 | 18.66 | 1.886749 | 8.179 | 13.410 | −24.167 |
| L2 | 60,078 | 287,943 | 18.90 | 19.58 | 1.890516 | 7.310 | 13.380 | −21.410 |
| L3 | 74,966 | 356,022 | 25.18 | 25.95 | 1.892501 | 7.000 | 13.836 | −19.657 |
| L4 | 108,640 | 507,009 | 42.41 | 43.47 | 1.893732 | 7.029 | 14.734 | −19.072 |
| L5 | 179,655 | 818,940 | 81.78 | 82.93 | 1.894240 | 6.630 | 14.757 | −21.163 |
| L6 | 282,868 | 1,264,617 | 156.50 | 158.03 | 1.894479 | 6.626 | 15.071 | −21.701 |
| P3 | 74,966 | 398,880 | 30.14 | 30.94 | 1.892755 | 6.587 | 13.626 | −22.067 |
| P4 | 108,640 | 589,788 | 51.68 | 52.71 | 1.893856 | 6.637 | 14.411 | −16.625 |
| P5 | 179,655 | 995,340 | 105.78 | 107.13 | 1.894341 | 6.593 | 14.728 | −21.448 |

Require two consecutive changes below 0.5% for energy, 3% for the
relative L² profile, 5% for its maximum and 0.75 mm for its location.
Divide by the finer magnitude. Both energies and all four profile norms
pass in each series.

* At 0.5 mm on the primary cut the quadratic peak change of 6.01%
  from L4 to L5 fails. L5 and L6 then agree within 0.07%. In the cubic
  series, successive L² changes are 0.64% and 0.33%, peak changes are
  0.75% and 0.66%, and movements are 0.158 and 0.053 mm.
* At 1 mm on that cut the highest sample switches between two lobes.
  The final movement exceeds 2.88 mm in both series. The other two
  traces pass all gates in both series.
* The raw search takes four symmetric interior points per tetrahedron.
  Its sample set changes with each mesh. The quadratic location moves
  2.09 mm on the penultimate step. The cubic check fails both the raw
  magnitude and movement gates. Its enrichment covers the two sections
  only. A raster can exceed the raw search because it samples other points.
* The slot ends at a sharp edge at Y = 15 mm. The R2 fillet is on the
  outer top perimeter. In a separate diagnostic band |Y − 15| < 0.25 mm,
  the quadratic sample peak grows from 4.37 to 10.18 MPa. A
  [sharp re-entrant edge can give a singular stress](https://www.comsol.com/blogs/how-identify-resolve-singularities-model-meshing).
  These observations neither prove a singular exponent nor establish
  a finite global peak.

The saved IGA solution uses 14,316 free components, pitches of 3.69–3.85 mm
and a strain energy of 1.753710 N mm, 7.42% below P5. The pitch spans
several local radii. Continuity removes artificial jumps but cannot
supply the missing spatial resolution. Resolution, extension of weakly
supported splines and coupling across thin gaps remain confounded.
An IGA refinement study should keep these exact probe locations fixed
and check both tips before accepting a new grid.

## Reproduction

See [commands and numerical checks](../../scripts/experiments/crossed_localization/README.md),
[inputs and displacements](crossed-localization/inputs.zip),
[measurements and individual gates](crossed-localization/comparison.json)
and [run digests](crossed-localization/run.sha256). The experiment leaves
the native solid, production solver and defaults unchanged.
