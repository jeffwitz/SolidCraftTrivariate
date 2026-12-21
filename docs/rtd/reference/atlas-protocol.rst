From sketch rails to a global THB field
==========================================

**This experiment uses an immersed field.** It is the direct-atlas
control, not the :doc:`shared fitted profile <../explanation/fitted-thb>`.
See :doc:`../explanation/immersion` for a side-by-side distinction.

A fitted atlas tells us **where
material is**. A separate set of splines tells us **which displacements
we can approximate**. The first determines where to integrate. The second
sets the resolution of the stress field. Only a *fitted displacement* trial
uses the chart coefficients themselves as the starting unknowns.

On the rounded two-cut test the direct-atlas calculation recovers both dominant
notch ends. At a similar budget it is **not more accurate** on either
primary profile than the previous automatic immersed calculation. Its
benefit is that the solver can take the audited cubic atlas directly,
without reconstructing the earlier sweep sections or importing a grid.
This is an experimental route, not a change to the desktop defaults.

.. contents:: Follow one calculation
   :local:
   :depth: 1

Two partitions of the same material
-----------------------------------

.. figure:: ../_static/atlas/field-and-atlas.svg
   :class: atlas
   :alt: The same notched section partitioned by material charts and by a background grid refined near the root. A grid cell crosses an internal chart seam.

   Schematic section, not the measured mesh. On the left a seam divides two
   charts. On the right one polynomial can cover both sides of that seam.
   The grid extends into the opening; the opening contributes no stiffness.

Trace a point through the two descriptions. A quadrature point in a chart
maps to a physical point **x**. Find the active grid leaf containing **x**.
Use the chart determinant and quadrature weight to measure the material,
but evaluate the displacement functions and their derivatives on the leaf.
A chart split need not add a single mechanical unknown. A THB refinement
need not split a single CAD volume.

1. Construct and check the material
-----------------------------------

The general solver starts at step 2 with an **already audited** atlas.
The following upstream steps explain how the particular test atlas was
built. They are not required edits to every new part.

#. **Replay the design.** Use quantized sketch curves, two transverse cuts
   and the upper round. Keep the design faces and operation history. Locate
   sweep events, pair the lower and upper walls of each material interval,
   and retain triangular ends where the interval closes. Do not bridge a
   gap just because two traces are close.
#. **Fit the rails before filling the section.** Share a tangent on a
   smooth continuation. At a real corner keep both one-sided source slopes.
   Check every changed segment against the quantized input over its whole
   interval. Exact restriction or extraction leaves the physical image
   unchanged; a certified refit can move it.
#. **Choose the interior parameterization.** Using local thickness as the
   transverse speed transmits a corner on one wall to its smooth neighbour.
   Interpolate a positive speed from the two end sections instead. Move
   the interior divider, check strict ordering along the fibres and match
   the homogeneous traces. Accept a change of basis only after checking
   local rank, partition of unity, weights, support and the original joins.
#. **Treat the first fork separately.** Two outgoing branches require
   incompatible nonzero tangent directions. Insert a short transition
   and let longitudinal speed fall quadratically to zero on the fork rail.
   The wider tested slice is 1.079 µm long. Its cumulative planar profile
   bound is 0.943 µm against a 1 µm allowance, not a bound on all curve
   intersections. The other three projected ends have not been rebuilt.

.. list-table:: Rounded history, the same 982 original joins throughout
   :header-rows: 1
   :widths: 48 11 11 11 19

   * - Construction
     - C⁰
     - C¹
     - C²
     - Controls
   * - Coupled sketch rails
     - 90
     - 353
     - 539
     - 5,683
   * - Joint extraction and certified refit
     - 74
     - 369
     - 539
     - 5,616
   * - Independent interior speed
     - 66
     - 377
     - 539
     - 5,566
   * - First fork transition
     - 54
     - 389
     - 539
     - 5,650

**Why also report 96 C⁰ contacts?** The table keeps one key per original
join and the lowest order among its fragments. Counting every working
contact, including internal subdivisions, gives 96 C⁰, 453 C¹ and 596 C²
on 566 elements. These are orders of scalar extraction columns in the
chosen parameter metric. They are not counts of stress discontinuities.

Keep three decisions separate. **Geometry:** check closure, orientation,
injectivity and material coverage. **Map:** the new determinant vanishes
like ``s + v²`` for inward distances from the station and rail. A strict
positive lower bound on the closed chart is false. **Analysis:** physical
splines have bounded gradients here without inverting that singular chart.
Finite entries do not guarantee accurate quadrature or a resolved peak.
See :doc:`edge-continuity` and :doc:`singular-maps`.

2. Construct the approximation space
------------------------------------

#. **Identify faces and set the mechanical problem.** Read rational cubic
   boxes and terminal triangular prisms in the material frame. Match ordered
   extraction rows using declared incidence, not geometric proximity. Clamp
   the complete planar start and apply a uniform traction on the exposed
   end flat. The fillet is not part of that load.
#. **Mark from geometry, not FEM.** On exposed lateral walls, sample signed
   projected curvature on the sweep rails. Use the graded angular-change
   criterion to choose nested refinement regions within the component
   budget. Split each marked cell in sweep and height, keeping the whole
   depth column. No saved masks, notch coordinates or stress probes enter
   this choice. It is not a mechanical error estimator.
#. **Build truncated hierarchical B-splines (THB).** Start with tensor
   quadratic C¹ functions on a physical box. At a refined level activate
   fine functions supported inside its region. Remove coarse functions fully
   replaced there. Express overlapping coarse functions in the fine basis
   and drop the contributions now carried by active fine functions. This
   truncation preserves a smooth transition without counting those terms
   twice. Each independent site carries three displacement components.
#. **Integrate on the material only.** Use composite Gauss panels on the
   rational charts and a collapsed tensor rule for the triangular prisms.
   Accumulate volume moments and face loads on the receiving leaves.
   A leaf that crosses a wall does not contribute its full box volume.
#. **Select independent coefficients.** Compare each spline's integrated
   mass in material with its full background mass. Omit empty unloaded
   supports. Continue weak active coefficients below the 0.001 ratio from
   well-supported neighbours using an affine-reproducing stencil. Impose
   the clamp, assemble elasticity, solve and check the reactions. A mass
   threshold does not test connectedness through material.

On this history a 21 × 13 × 13 base grid and five transverse levels give
21,996 leaves. The 65,000 budget limits the count **before** support
selection (63,135 after clamping). Order 8 retains **54,114** free scalar
components. None of these counts is the number of geometric controls.

3. Compare like with like
-------------------------

All rows use the same nominal history and loading: small-strain isotropic
elasticity, Young's modulus 70,000 MPa, Poisson ratio 0.33, downward
1 MPa on the horizontal flat. The FEM reference is archived run **P5**
(quadratic tetrahedra with local cubic enrichment, not degree five).
Different fits do not define identical solids: the new integrated volume
is 166,928.422 mm³ versus 166,928.958 mm³ for FEM.

.. list-table:: Relative discrete von Mises L² errors against FEM, 0.5 mm inside the wall
   :header-rows: 1
   :widths: 39 15 18 14 14

   * - Domain and displacement field
     - Free DOFs
     - Energy (N·mm)
     - A
     - B
   * - FEM reference
     - 995,340
     - 1.894341
     - —
     - —
   * - Fan, fitted cubic
     - 15,141
     - 1.798850
     - 25.31%
     - 25.94%
   * - Fan, constrained fitted + local THB (0.25 mm)
     - 15,651
     - 1.410896
     - 48.60%
     - 49.47%
   * - Mixed sections, immersed THB with inherited masks
     - 65,970
     - 1.882851
     - 0.496%
     - 0.585%
   * - Mixed sections, automatic immersed THB (Graded 65k)
     - 53,976
     - 1.881672
     - 0.590%
     - 0.692%
   * - **Fan, automatic immersed THB (order 8)**
     - **54,114**
     - **1.881652**
     - **0.600%**
     - **0.703%**

**Same atlas, different field.** On the fan, enforcing physical gradients
on the fitted cubics alone reduces the energy to 1.369028 N·mm. Adding
local corrections restores little of it. Under the same force the low
energy indicates excessive stiffness. Global THB recovers the response,
but uses more unknowns. This is not an equal-cost comparison.

**Same budget, different integration.** The previous Graded 65k route
integrates sweep sections. The direct fan route integrates the materialized
charts. The latter uses 138 more free components and the two primary errors
are about 0.01 percentage point higher. Both select the right end on A
and the left on B, with sampled peak displacements of 0 and 0.052 mm
relative to FEM. The counts do not establish equal masks, equal quadrature
cost or a speedup. The inherited hierarchy is more accurate on these lines
but requires a pre-existing grid.

.. figure:: ../../results/atlas-global-fem/profiles.png
   :class: atlas
   :alt: FEM and global THB give nearly coincident stress profiles at both ends. The constrained local field underestimates both peaks and misses the dominant end on B.

   The **local** curve is a constrained fitted field plus corrections,
   not the earlier automatic immersed result. The latter is in the table.
   Each maximum comes from the full 2,224-station line, not just the zoom.

4. Decide whether the result is usable
--------------------------------------

* **Equilibrium and energy.** Relative residual and force imbalance below
  10⁻¹²; energy 0.670% below FEM (1% gate). A small residual alone only
  checks the discrete equations.
* **Stress and location.** At 0.5 mm the FEM → THB peaks are 6.593 → 6.566
  MPa on A and 6.472 → 6.457 MPa on B. Both meet the 5% amplitude and
  profile limits and the 0.75 mm location limit on the correct end.
  At 1 mm the profile errors are 0.603% and 0.761%. The FEM winner on A
  at 1 mm is unstable: **no location verdict**. These offsets are not
  maxima at a sharp edge or over the whole solid.
* **Chart agreement.** At 4 × 4 points per working contact, map from
  both sides and evaluate the same global solution. Maximum tensor jump
  1.73 × 10⁻¹³ MPa. This checks registration, not independent polynomials.
* **Field continuity.** Compare the two leaf polynomials directly on
  66,012 face fragments, including 8,632 level transitions and the empty
  extension. Maximum tensor and normal traction jumps are 9.11 × 10⁻¹¹
  and 6.30 × 10⁻¹¹ MPa (limit 10⁻⁵ MPa). No smoothing. Even the failed
  local field passed the jump gate. Neither screen bounds singular peaks.
* **Integration sensitivity.** From order 6 to 8, energy changes by
  0.00192% and profiles by at most 0.221%. The masks match, but nine
  components change in the count after support selection. This is not a
  fixed-space quadrature proof or a refinement convergence study.

Which route should I use?
-------------------------

* **Fitted cubics** follow material connectivity and expose chart-local
  controls. Use them to audit the geometry. Do not use the tested constrained
  field as a stress reference: smooth joins did not restore missing modes.
* **Section-based immersion** is useful when the original sweep intervals
  and partial joins are available. It can cancel redundant dividers. Its
  separate support-component option is not part of this fan solve.
* **Direct atlas immersion** keeps the actual integration charts, including
  the prism ends, and builds a grid without a previous solution. It needs a
  connected audited conforming sweep, compatible ordered traces, exposed
  concave rails and planar end conditions. It does not repair CAD defects.
  Incompatible inputs must be refused, not silently remeshed.
* **Independent FEM** tests both the field and the integration choices.
  It needs a separate mesh and its own convergence checks. A large DOF
  ratio is not a timing or accuracy guarantee.

For **either shared-coefficient immersed field**, test narrow gaps first.
A basis function can reach both lips of a slot even if the void is never
integrated. Check connected material inside its support and try a one-sided
load before trusting transfer. Through-depth variations, sharp features
without sampled curvature, cracks and contact need separate treatment.
The generated tests exercise invariance and analytic quantities; the FEM
accuracy result is limited to this one history and load.

Evidence and replay
-------------------

* Geometry: `independent rails <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/independent-sweep-rails.md>`_
  and `fork certificate <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/turning-sweep.md>`_.
* Controls: `fitted failure <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/wall-field-fem.md>`_,
  `matched grids <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/mixed-matched-five.md>`_
  and `automatic section grids <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/mixed-auto.md>`_.
* Direct solve: `adapter contract and generated tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/atlas-global-thb.md>`_
  and `frozen gates, measurements and replay commands <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/atlas-global-fem.md>`_.
  The linked report includes the archived numerical inputs, file hashes
  and a check of the saved fields without recompiling the solver.
