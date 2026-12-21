From a SolidCraft sketch to stresses in FieldCraft
====================================================

Build an 8 × 8 mm plate with a blind pocket, link the pocket depth to the
plate height and solve a taller variant. Cut through the pocket, probe
von Mises stress and compare two ways to spend the same approximate
number of displacement coefficients. Click any screenshot to enlarge it.

.. contents:: Follow the study
   :local:
   :depth: 1

Before you start
----------------

Use the **ordinary compact profile**. This lesson uses a linked blind
pocket and the Rust polynomial displacement field at **h2**. It is not
the :ref:`fitted crossing profile <linked-fitted-thb>` with levels L0–L3.
Steps 1–30 form the walkthrough. The later comparisons use archived
reference runs. For a terminal-only check of the two h2 solves, skip to
:ref:`pocket-h2-replay`.

The Linux reference setup uses SolidCraft 0.63 with its matching CLI and
the plugin built from the same checkout as the tools (0.6.28 at the time
of this revision). The illustrations show the **older 0.52** English
compact ribbon and saved intermediate documents. Follow command names and
values, not pixel positions.

For the study, use the optional FieldCraft 0.10.1 adaptation. The stock viewer
lacks the IGA study panel. With the desktop build dependencies, the Rust WASM
target, wasm-tools, Python 3.11+, NumPy, SciPy, VTK and Zenity installed, run
the following from the repository root. Set ``WASM_TOOLS`` to your executable
and use a **new** profile and output directory. The script builds a plugin,
not the CAD host. Use the same Python environment for both programs.

.. code-block:: bash

   cargo fetch --locked
   cargo fetch --locked --manifest-path plugins/solidcraft-trivariate/Cargo.toml
   mkdir -p build && mkdir build/desktop-en
   bash scripts/headless_plugin/build.sh build/desktop-en --english-ribbon
   bash scripts/build_fieldcraft_post.sh
   packages=(build/desktop-en/dist/solidcraft-trivariate-*.zip)
   [[ ${#packages[@]} == 1 && -f ${packages[0]} ]] || exit 1
   LC_ALL=C.UTF-8 LANGUAGE=en python3 scripts/solidcraft_compact_desktop.py \
     "${packages[0]}" --new-document --profile build/desktop-en/profile

To prepare the profile without opening a window, append ``--prepare-only``
to the final command. For the lesson launch it without that option and keep
the companion running. Leave the language set to **System**. Use millimetres.
If the ribbon is narrow, expand the **SolidCraft Trivariate** group to see the remaining commands.

Keep SolidCraft's companion directory with the document. These instructions
use a single native body and its linked dimensions. If you already have the
linked example, skip to :ref:`pocket-transfer`.

Constrain the plate
-------------------

**1. Draw the rectangle**

Choose **New Sketch** on XY and **Rectangle**. Snap the first corner to the
origin and place the opposite corner near (8, 8) mm. Horizontal and vertical
constraints leave two lengths free.

.. figure:: pocket-study/iga-pocket-01.png
   :alt: Blue rectangular sketch with two degrees of freedom in the Plate panel.
   :width: 100%

**2. Set the width**

Press **D**, select the top segment and click above it. Enter **8 mm** and
press Enter.

.. figure:: pocket-study/iga-pocket-02.png
   :alt: The first horizontal dimension is being edited above the square.
   :width: 100%

**3. Fix the height of the sketch**

Repeat on the left edge with **8 mm** and press Escape. Check for **Fully
constrained**. If the rectangle can still slide, constrain the first corner to
the origin. Click **Finish Sketch**.

.. figure:: pocket-study/iga-pocket-03.png
   :alt: Two 8 mm dimensions and a fully constrained sketch.
   :width: 100%

Extrude and cut the pocket
--------------------------

**4. Create the native solid**

Select the sketch. In the **SolidCraft Trivariate** group choose **Extrude**,
set **Depth** to **5.25 mm**, press Enter and leave **Automatic** selected.
Click **Run**.
Use this plugin group throughout the build to retain the native history.

.. figure:: pocket-study/iga-pocket-04.png
   :alt: Trivariate extrusion dialog with the initial thickness entered.
   :width: 100%

**5. Attach the second sketch**

Pick the top face, check that it turns blue and choose **New Sketch**.
Remember this face for the load. The opposite face will be clamped.

.. figure:: pocket-study/iga-pocket-05.png
   :alt: The upper face highlighted on the extruded plate.
   :width: 100%

**6. Locate the circle**

Use **Circle** to place the centre 4 mm from each adjacent edge. Press **D**
on the circle and set the diameter to **2 mm**. The image shows two remaining
freedoms. Dimension the centre horizontally and vertically from the projected
edges to fix both at 4 mm. Finish the sketch.

.. figure:: pocket-study/iga-pocket-06.png
   :alt: Diameter of 2 mm on the upper face before fixing the centre.
   :width: 100%

**7. Cut a blind pocket**

Select the circular sketch and open **Extrude** again. Choose **Remove
material**, set **1.5 mm**, press Enter and select the plate as **Target body** if
prompted. Check the preview and execute. The depth leaves a floor below the
opening.

.. figure:: pocket-study/iga-pocket-07.png
   :alt: Material removal selected with a depth of 1.5 mm.
   :width: 100%

Round the opening
-----------------

**8. Pick the rim**

Zoom in and click one arc where the cylindrical wall meets the top face. Check
the blue highlight before clicking **Fillet**. Avoid the lower circle at the
pocket floor.

.. figure:: pocket-study/iga-pocket-08.png
   :alt: One arc of the opening highlighted in blue.
   :width: 100%

**9. Extend the fillet around the rim**

Enter **0.0625 mm** for **Radius** and press Enter before clicking **Run**.
Clicking **Run** while typing can apply the previous radius. The control
may display **0.062** after confirmation. Verify the full value in step 12.
Enable **Treat the entire end face
contour** to extend the treatment around the opening. Click **Run**.

.. figure:: pocket-study/iga-pocket-09.png
   :alt: Fillet dialog with one selected edge and full contour enabled.
   :width: 100%

**10. Inspect the transition**

Zoom in far enough to see the narrow rounded band between the wall and the top
face. If only one arc changed, check the contour option before continuing.

.. figure:: pocket-study/iga-pocket-10.png
   :alt: Close view of the rounded lip around the opening.
   :width: 100%

Link the design dimensions
--------------------------

**11. Publish once**

In **SolidCraft Trivariate**, choose **Publish dimensions** and click **Run**.
Skip this step if
the body already has linked parameters.

.. figure:: pocket-study/iga-pocket-11.png
   :alt: Publish dimensions in the English plugin ribbon.
   :width: 100%

**12. Identify the four lengths**

Click **Parameters** in **Modify**. Under **Named**, check the four starred
entries. The initial values in mm are 5.25 for height, 1.5 for depth, 1 for
pocket radius and 0.0625 for fillet radius. Preserve the IGA comments that
identify the links. For this example, rename the four inputs in that order to
``plate_height``, ``pocket_depth``, ``pocket_radius`` and ``fillet_radius``.
The initial names are ``iga_hauteur``, ``iga_profondeur_1``,
``iga_rayon_1`` and ``iga_conge_2`` in this example.

.. figure:: pocket-study/iga-pocket-12.png
   :alt: SolidCraft parameters table with four favorite lengths.
   :width: 100%

**13. Make depth follow height**

Set the expression for ``plate_height`` to ``6.4 mm``. Set ``pocket_depth`` to
``plate_height / 4``. Leave the field and verify **1.6000 mm** before clicking
**OK**. FieldCraft will expose only the independent favorite inputs.

.. figure:: pocket-study/iga-pocket-13.png
   :alt: Depth evaluated from the height expression in SolidCraft.
   :width: 100%

**14. Refresh and save**

Choose **Refresh** on the plugin ribbon and click **Run**. Wait for the rebuild and save the
**.sc** file. Keep its native revision in an adjacent ``profil/companion``,
``profile/companion`` or ``companion`` directory, or point ``SCT_COMPANION``
to that directory. The adapter replays linked dimensions only. It cannot
regenerate arbitrary sketch constraints.

.. figure:: pocket-study/iga-pocket-14.png
   :alt: Refresh command next to Publish dimensions.
   :width: 100%

.. _pocket-transfer:

Transfer the saved study
------------------------

From the repository root, start the study companion.

.. code-block:: sh

   LC_ALL=C.UTF-8 LANGUAGE=en SCT_STUDY_LANGUAGE=en python3 scripts/fieldcraft_study.py

**15. Select the document**

Choose the saved **.sc** file and click **OK**. The study companion uses the
last active native import. Importing the STEP alone would lose the design
links.

.. figure:: pocket-study/iga-pocket-15.png
   :alt: File chooser with Poche-parametrique.sc selected.
   :width: 100%

**16. Check the study inputs**

In **IGA study · variant**, verify the source name and the three lengths.
Height should read **6.4 mm**. Depth is absent because SolidCraft computes it
from height. If the panel is missing, check that you used the companion and
the adapted desktop.

.. figure:: pocket-study/iga-pocket-16.png
   :alt: Study panel with height and two radii next to the source solid.
   :width: 100%

Change the height in FieldCraft
-------------------------------

**17. Edit the independent height**

Set ``plate_height`` to **7.2 mm** and press Enter. Keep both radii unchanged.
Depth now follows as **1.8 mm**. The saved source remains at 6.4 mm. Look for
**Parameters changed · solve again**.

.. figure:: pocket-study/iga-pocket-17.png
   :alt: Changed height with a notice that a fresh solve is required.
   :width: 100%

**18. Rebuild the preview**

Click **3D preview**. Wait for **5 parents · STEP preview**, then choose
**View variant**. The original source may still be visible while the preview
is generated.

.. figure:: pocket-study/iga-pocket-18.png
   :alt: Five native parents reported after preview generation.
   :width: 100%

**19. Inspect the taller plate**

Inspect the new proportions and opening in the separate window. Return to the
study panel with Alt+Tab. The preview STEP is for inspection. The solver uses
the reconstructed NURBS parents.

.. figure:: pocket-study/iga-pocket-19.png
   :alt: FieldCraft displaying the regenerated variant.step.
   :width: 100%

Load and solve the variant
--------------------------

**20. Clamp and load**

Set **E** to **70000 MPa** and **Poisson ν** to **0.33**. Choose **Start
face** for **Clamp** and **End face** for **Traction**. Enter **0, 0, −1** in
the three XYZ fields in MPa. This loads the top face downwards. Set
**Quadrature** to **8**. Rust selects Gauss or Duffy locally. Select **h2**
(four subdivisions), explicitly **uncheck Automatic C¹ where compatible**
even if the form opened with it checked, then click **Solve**. Do not rely
on a previous study's saved settings.

.. figure:: pocket-study/iga-pocket-20.png
   :alt: Material, end faces, traction vector and quadrature for the Rust solve.
   :width: 100%

Do **not** substitute an automatic h0 preview for this comparison. It may
choose a different field. In the fitted h2 calculation each bisection
halves all three parameter intervals. Switching levels invalidates the previous
solution and keeps all five design volumes. Quadrature controls integration
within cells. Zooming only changes the view.

**21. Check the solution**

For this run the panel reported **21,912 free displacement coefficients** and
**0.0028796527 N·mm** of strain energy. If your values differ, check the
height, formula and load before comparing fields. Click **Show results**.

.. figure:: pocket-study/iga-pocket-21.png
   :alt: Completed study with the energy and the results button.
   :width: 100%

Inspect stress and displacement
-------------------------------

**22. Read von Mises stress**

In **Results**, select ``point_von_mises_mpa`` in **Field**. The displayed
range here is about **0.4031 to 2.0767 MPa**. The visible grid samples the
solution for display. It does not show the five persistent parents.

.. figure:: pocket-study/iga-pocket-22.png
   :alt: Stress contours with the range and units in the right panel.
   :width: 100%

**23. Switch fields**

Open **Field**. Use ``point_stress`` components for stress in MPa,
``point_strain`` components for dimensionless strain and
``displacement_norm_mm`` for displacement magnitude. Return to von Mises
stress for the cut.

.. figure:: pocket-study/iga-pocket-23.png
   :alt: List of displacement, strain and stress fields.
   :width: 100%

**24. Cut through the centre**

In **Section**, select **X** and move the slider to **50%**. The plane normal
to X reveals the pocket floor. **Flip side** changes the retained half. The
cut affects only the view.

.. figure:: pocket-study/iga-pocket-24.png
   :alt: Midplane section through the blind pocket.
   :width: 100%

**25. Probe the material**

Enable **Probe**, zoom and click on the solid part of the cut. In this view
the probe reads **0.9683 MPa** at cell 5380. Your sample depends on the click
position. A display sample cannot establish the stress at a singular edge.

.. figure:: pocket-study/iga-pocket-25.png
   :alt: Probe reading on the section beside the pocket wall.
   :width: 100%

Why are there still colour changes at patch boundaries?
The C⁰ field shares displacements. Stresses depend on derivatives, which can
differ on either side. The equations enforce equilibrium weakly. To check
the mismatch, compare the two stress tensors acting on the same unit normal.
The area-weighted RMS of this traction difference between parents falls from
0.2381 MPa at h0 to 0.09072 at h1 and 0.05914 at h2 (4 × 4 face samples).
This is a diagnostic, not a local error bound. Compare fields on a fixed
colour scale and avoid reading peak stresses on singular edges.
See the `independent FEM check <https://github.com/jeffwitz/SolidCraftTrivariate/tree/main/docs/results/tutorial-pocket>`_.

**26. Compare the deformed shape**

Turn the section **Off**. Select ``displacement_norm_mm`` and **Auto ×**. The
clamped end stays blue. Compare **Original** and **True scale**. The displayed
maximum is about **0.00010395 mm**. The automatic factor of 6450.35 changes
only the drawn shape.

.. figure:: pocket-study/iga-pocket-26.png
   :alt: Amplified deformed shape coloured by displacement magnitude.
   :width: 100%


Compare the same section with independent FEM
---------------------------------------------

Steps 27–33 use the full P2 FEM model with **56,706 free displacement DOFs**. For the locally refined
reference and its limits, see `How reliable is the FEM reference?`_.

**27. Check the pattern before comparing numbers**

Return to the undeformed **X = 50%** cut from step 24. Imagine looking
straight along the X axis, with the pocket opening at the top. On the left,
the Rust displacement field uses the five native NURBS volumes. In the
middle, an independent model uses 12,208 straight tetrahedra with quadratic
displacements. Both models have the same material, clamp and applied traction
on the flat top. The FEM mesh approximates the curved opening.

.. figure:: pocket-section-comparison.png
   :alt: Two von Mises sections at x = 4 mm and a signed difference map with a common probe below the left pocket wall.
   :width: 100%

   IGA has 21,912 free DOFs and FEM has 56,706.
   Compare the first two panels using the shared 0–2 MPa scale. On the
   right, blue means lower IGA stress and red means higher IGA stress.
   The colour limits saturate at ±0.2 MPa on the difference map.
   The ring marks the same physical point in all three panels.

Look just below the pocket floor. Both methods predict a zone of lower
stress. Its outline looks more rectangular in IGA and more triangular in
FEM. The difference map shows where this matters most. For example, at
**y = 3.13 mm, z = 5.39 mm**, just 0.01 mm below the floor, IGA gives
**0.945 MPa** and FEM gives **0.449 MPa**. The difference exceeds the
colour scale. Neither solution establishes the true stress there.

Across the 134,992 shared material samples on the 0.02 mm grid, the
median absolute difference is **0.0032 MPa**. At 95% of the samples
it is at most **0.0434 MPa**. The largest sampled difference reaches
**0.4962 MPa**. These figures describe this cut and its sampling density.
They do not bound the error throughout the solid.

**28. Read the mismatch**

The table compares h2 with the finer FEM run (0.65 mm target size).
Percentages are signed differences relative to FEM. For force and
displacement we compare magnitudes along Z. The last row keeps every
one-sided stress value at the probe by reporting their range.

.. list-table::
   :header-rows: 1
   :widths: 34 25 18 23

   * - Quantity
     - IGA h2
     - FEM P2
     - Difference
   * - Free displacement DOFs
     - 21,912
     - 56,706
     - −61.36%
   * - Loaded area (mm²)
     - 60.45344
     - 60.47359
     - −0.033%
   * - Applied force (N)
     - 60.45344
     - 60.47359
     - −0.033%
   * - Strain energy (N·mm)
     - 0.00287965
     - 0.00288417
     - −0.157%
   * - Mean top displacement (µm)
     - 0.095268
     - 0.095386
     - −0.123%
   * - Probe stress (MPa)
     - 0.81669–0.83097
     - 0.82240
     - −0.69% to +1.04%

The loaded areas differ slightly because of the faceted FEM boundary.
At 1 MPa, each additional square millimetre carries one additional newton.
This explains why area and force have the same relative difference.

The ring is at **(4, 3, 2.7) mm**, on a native interface below the pocket.
It is a fixed check independent of where you clicked in step 25. At h0,
the two IGA traces were 0.74935 and 1.08178 MPa. At h2 the range has
narrowed around the FEM value. Neither calculation gives an exact reference
for peak stress at the pocket corner.

Why spend fewer unknowns on seams?
------------------------------------

Look at the material directly below the pocket. The CAD kernel partitions
it into volumes so it can construct the floor and the curved wall. The
conforming view introduces further cuts for analysis. Imagine drawing a
line through this homogeneous material. Why should its deformed shape be
allowed to kink at every construction cut?

C⁰ joins the displacement values on both sides. C¹ also joins their slopes
where the geometry permits it. The solver can then describe a smooth motion
across several cells with fewer independent coefficients. **The main
opportunity is to spend those coefficients on finer spatial resolution.**

.. figure:: pocket-continuity-budget.svg
   :alt: Four C0 quadratic spans need nine coefficients. Four C1 spans need six. Seven C1 spans again need nine.
   :width: 100%

   One scalar quadratic field along a smooth parameter line. Green bars
   count spans. Each solid dot counts one independent coefficient, without
   implying a physical node location.

The first quadratic piece needs three coefficients. At each new join,
matching the value leaves two new coefficients. Matching the slope as
well leaves just one. For *n* spans, the counts are **2n + 1** for C⁰
and **n + 2** for C¹. Try reading the figure in two ways.

* **Hold the grid fixed.** Read the first two rows. Four spans need
  nine coefficients in C⁰ and six in C¹. A displacement already smooth
  across those joins can be represented exactly in either space. A field
  with a slope jump cannot. This is the sense in which the same motion
  can cost fewer unknowns.
* **Hold the number of coefficients fixed.** Compare the first and last
  rows. Nine coefficients now support seven spans instead of four.
  Curvature can change over shorter intervals. This can help resolve a
  steep variation near the pocket without buying more unknowns.

In three dimensions this choice acts along several directions. The actual
count also depends on supports and on which faces pass the geometric test.
Steps 29–31 isolate the effect of continuity. Steps 32–33 use the savings
to refine the field. Keep the two comparisons separate.

Try automatic continuity
------------------------

**29. Keep h2 and enable Automatic C¹ where compatible**

Return to the study panel. Keep the same dimensions, load and quadrature.
Check **Automatic C¹ where compatible** and click **Solve**. If the panel
is small, scroll to **Show results**. Uncheck the box and solve again to
return to the C⁰ reference.

.. figure:: pocket-auto-continuity.png
   :alt: FieldCraft h2 result with 5,280 free coefficients, 1,936 C1 faces and zero promoted faces between parents.
   :width: 100%

   Read **between parents** separately. The C¹ total also counts faces
   inside each of the five original volumes.

The solver first matches displacements. It then tests the geometric maps
on each shared face. If their inward derivatives point in opposite
directions with a constant positive scale after orienting their common
trace, the solver can match physical displacement gradients too. It uses
an exact sufficient test on the homogeneous controls. A varying transition
can fall outside this test even when the surfaces coincide perfectly.

**30. Compare savings and accuracy**

On this pocket, 1,936 of 2,256 internal cell faces pass at h2. All promoted
faces lie within parents. The transitions between different parents remain
C⁰. The five design volumes and the 832 mechanical cells are unchanged.

The field counts can be checked below. The FEM errors and jump measures
come from the earlier comparison, not from either viewer panel.

.. list-table::
   :header-rows: 1

   * - h2 result
     - C⁰
     - Automatic
   * - Free displacement coefficients
     - 21,912
     - 5,280
   * - Energy difference from fine FEM
     - −0.157%
     - −0.235%
   * - Traction jump, all internal faces (MPa)
     - 0.03554
     - 0.02304
   * - Traction jump, between parents (MPa)
     - 0.05914
     - 0.06933

The smaller space uses 75.9% fewer free coefficients. The jump over all
internal faces decreases while the mismatch between parents increases.
Use the C⁰ run as a cross-check before interpreting local stresses.
See the `three-level comparison <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/tutorial-pocket/continuity.md>`_.

**31. Compare the three fields on the same cut**

.. figure:: pocket-continuity-maps.png
   :alt: Same YZ cut for C0, selective C1 and FEM above the signed differences. The largest changes occur near the pocket floor.
   :width: 100%

   Top row — von Mises stress on the undeformed X = 4 mm section.
   The P2 FEM reference uses 56,706 free DOFs.
   Bottom row — subtract the second field in each title from the first.
   Red means higher and blue means lower. Values beyond ±0.2 MPa share
   the end colours. The ring marks the probe from step 28.

Start at the **bottom right**. This panel isolates the change made by
the constraints, with geometry, loading, integration and refinement fixed.
Look beside the left wall at **y = 2.99 mm, z = 5.43 mm**. The C⁰ value
is 1.374 MPa. Automatic continuity gives 1.045 MPa and FEM gives 1.853 MPa.
A smoother field can move further from the independent solution.

.. list-table:: Absolute von Mises differences in MPa over 134,992 shared samples
   :header-rows: 1

   * - Pair
     - Median
     - 95th percentile
     - Largest sample
   * - C⁰ and FEM
     - 0.00321
     - 0.04338
     - 0.49616
   * - Automatic C¹ and FEM
     - 0.00493
     - 0.04603
     - 0.80781
   * - Automatic C¹ and C⁰
     - 0.00358
     - 0.03409
     - 0.35278

The corner is sensitive to spatial resolution and the faceted FEM boundary.
A difference between two discrete solutions does not tell us which one
is more accurate at that point.

Compare at a similar number of unknowns
----------------------------------------

**32. Spend the saved coefficients on refinement**

The preceding comparison kept the cell grid fixed. Now keep the number
of free displacement coefficients close to the C⁰ h2 run. Leave
**Automatic C¹ where compatible** checked. Set **Subdivisions per axis**
to **7** and press **Solve**. The h0, h1 and h2 shortcuts correspond
to 1, 2 and 4 subdivisions. Seven splits each original analysis interval
into seven equal pieces. It is not seven successive bisections.

.. figure:: pocket-budget-study.png
   :alt: FieldCraft study with seven subdivisions per axis, automatic continuity and 21,048 free coefficients.
   :width: 100%

   Compare the free coefficients in the result summary. The original
   five volumes are still the design geometry.

We selected seven before computing the stresses. On this geometry the
first three runs predicted 14,196, 21,048 and 29,808 free coefficients
at six, seven and eight subdivisions respectively. The actual count
at seven is **3.94% below** the C⁰ budget. Repeat the count when
changing the geometry, supports or compatible faces.

.. list-table::
   :header-rows: 1

   * - Quantity
     - C⁰, n = 4
     - Automatic, n = 4
     - Automatic, n = 7
   * - Mechanical cells
     - 832
     - 832
     - 4,459
   * - Free displacement coefficients
     - 21,912
     - 5,280
     - 21,048
   * - Strain energy (N·mm)
     - 0.00287965
     - 0.00287739
     - 0.00288203
   * - Energy difference from FEM
     - −0.157%
     - −0.235%
     - −0.074%
   * - Parent traction jump (MPa)
     - 0.05914
     - 0.06933
     - 0.06123

**33. Inspect the new difference maps**

.. figure:: pocket-budget-maps.png
   :alt: Native C0 at four subdivisions, selective C1 at seven subdivisions and the same independent tetrahedral solution.
   :width: 100%

   The section, scales and 56,706-DOF FEM reference are unchanged. The lower right
   panel now includes both the change of continuity and the change of grid.

.. list-table:: Absolute differences from fine FEM on the same 134,992 samples (MPa)
   :header-rows: 1

   * - Quantity
     - C⁰, n = 4
     - Automatic, n = 4
     - Automatic, n = 7
   * - Median
     - 0.00321
     - 0.00493
     - 0.00164
   * - 95th percentile
     - 0.04338
     - 0.04603
     - 0.02593
   * - Largest sample
     - 0.49616
     - 0.80781
     - 0.70607

With the finer automatic grid the median mismatch almost halves compared
with C⁰. The largest sampled difference increases. At **y = 5.01 mm,
z = 5.41 mm**, next to the right corner, the automatic solution gives
1.121 MPa versus 1.827 MPa for FEM. The interparent traction jump also
remains slightly higher than in the C⁰ reference. At the ring, the two
traces give 0.81286 and 0.81939 MPa versus 0.82240 MPa for FEM.

**What did we gain?** With 3.94% fewer free coefficients than C⁰,
we have 75% more intervals along each original parametric direction
and 5.36 times as many mechanical cells. The 95th percentile of the
stress mismatch falls by about 40%. The finer grid changes the computed
field itself. Increasing the display resolution alone cannot do that.

The two grids are not nested. Matching the number of free unknowns
does not match the cost of integration. At seven subdivisions Rust uses
4,515 integration subcells and 2,311,680 volume quadrature points.
All 11,662 upgraded faces are inside the native parents. The remaining
980 faces retain C⁰. See the `budget check and reproduction commands <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/tutorial-pocket/budget.md>`_.

What the CAD partition still controls
-------------------------------------

Compare the two lower left panels in step 33. The imprint of the partition
below the floor is less pronounced in the refined automatic solution.
Across a promoted face the solver couples slopes **during the mechanical
solve**, so adjacent pieces describe one differentiable displacement
field there. No colour averaging is involved. A cut needed to build or
integrate the volume no longer has to become a break in the field gradient.

This is also the motivation for thinking about a more global spline field.
With a suitable T-spline construction, basis functions can span several
cells and local refinement can end at T-junctions. That gives the designer
of the analysis space more control over where resolution and continuity
change. See `Bazilevs et al., Isogeometric analysis using T-splines
<https://doi.org/10.1016/j.cma.2009.02.036>`_ and
:doc:`../reference/spline-fields`.

Here the solver builds one constrained field on a conforming temporary
partition. It uses uniform subdivision and checks each transition. It
does not construct a global T-spline basis. On this pocket no face between
different parents qualifies for C¹. The slightly larger interparent jump
is a reminder to inspect those seams separately. A real material interface
or a physical discontinuity would also need its own mechanical justification
before imposing extra smoothness.

How reliable is the FEM reference?
----------------------------------

**34. Refine the pocket while keeping the remote mesh size fixed**

The two IGA solutions have already been computed. This time change only
the independent FEM reference. Use the same undeformed cut, material, clamp
and traction. Two mirror planes allow us to solve one quarter of this
symmetric plate. The energy and forces below refer to the full plate.

.. figure:: pocket-local-mesh.png
   :alt: Actual FEM mesh sections with progressively smaller triangles at the wall, floor corner and rounded opening.
   :width: 100%

   Right half of the pocket in the symmetry plane. The target size away
   from the pocket stays at 0.65 mm. Along the two circular edges the
   target drops to one third of the wall setting. Gmsh remeshes the
   quarter at each level, so individual remote elements can move.

.. list-table:: Independent quadratic FEM
   :header-rows: 1

   * - Wall target
     - Free DOFs (quarter)
     - Energy (N·mm)
     - Mean top displacement (µm)
     - Probe (MPa)
   * - 120 µm
     - 42,990
     - 0.002883265
     - −0.0953867
     - 0.81981
   * - 80 µm
     - 74,201
     - 0.002883161
     - −0.0953840
     - 0.81843
   * - 55 µm
     - 135,389
     - 0.002883196
     - −0.0953854
     - 0.81745

**35. Check what has stabilized**

Look at the part of the cut within 2 mm of the pocket axis and above
z = 3.4 mm. At each refinement, compare the von Mises fields on 28,994
shared material samples. The last two changes in the discrete relative
L² norm are **1.06% and 1.03%**. The corresponding 95th percentiles of
absolute change are 0.0190 and 0.0175 MPa. Both meet the predeclared
limits of 2% and 0.020 MPa. The last energy change is only **0.0012%**.

.. warning::

   Do not use the 55 µm run as a converged peak stress. At y = 3.01 mm,
   z = 5.39 mm, just under the floor, FEM itself changes by **0.424 MPa**
   between the last two meshes. Local refinement also leaves the remote
   discretization error unmeasured.

**36. Compare both IGA solutions against the refined reference**

.. figure:: pocket-local-reference.png
   :alt: Same IGA solutions and signed differences as step 33, with the locally refined FEM replacing the earlier reference.
   :width: 100%

   FEM now uses 135,389 free DOFs on a symmetry quarter.
   Keep the same colour scales. Compare the bottom left and middle
   panels with step 33. The lower right panel still compares the two
   IGA fields directly.

.. list-table:: Differences from the locally refined FEM
   :header-rows: 1

   * - Quantity
     - C⁰, n = 4
     - Automatic C¹, n = 7
   * - Energy difference
     - −0.123%
     - −0.041%
   * - Median absolute difference near the pocket (MPa)
     - 0.01097
     - 0.00738
   * - 95th percentile near the pocket (MPa)
     - 0.09408
     - 0.05868
   * - Largest sample near the pocket (MPa)
     - 0.97793
     - 1.13933

These stress statistics use the **28,998 common points near the pocket**
in the final three fields. Step 33 used the entire section and an earlier
FEM mesh. The finer automatic IGA grid remains closer to FEM over much
of the pocket region, while the largest discrepancy still increases.
See the `local convergence checks and reproduction commands <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/tutorial-pocket/local-fem.md>`_.

Does local THB refinement help?
-------------------------------

**37. Locate the functions that change**

Start from the same five CAD volumes. Put the refinement centre at the
middle of the pocket void, shown by the cross. Rank the coarse cells by
the distance of their mapped centres to this point. Choose the radius
that gets closest to the original C⁰ budget, before solving.

.. figure:: pocket-thb-region.png
   :alt: Section showing coarse cells marked around the pocket in orange and unmarked cells near the clamp in green.
   :width: 75%

   The orange region extends well beyond the lip. In three dimensions
   it includes 628 of 832 coarse cells. This is a geometric selection,
   independent of the stress field.

A fine spline enters only when its **whole support** fits inside the
marked region. A coarse spline that crosses the boundary can still
contribute there. To avoid counting the same fine functions twice,
express the coarse spline in the fine basis and remove the contributions
already carried by active fine functions. This is the truncation in
*truncated hierarchical B-splines* (THB).

The field goes from four to eight intervals per direction locally.
It is C¹ inside each of the 13 original charts and C⁰ across their
boundaries. The solver still integrates on all 6,656 fine cells.
Only 7,384 independent scalar coefficients remain before clamping.
The extra integration cells and the 57,137 scalar values used to
display the solution are not independent unknowns.

**38. Read the differences at comparable displacement budgets**

.. figure:: pocket-thb.png
   :alt: Uniform selective continuity, local THB and the refined FEM on a common section, with three signed differences.
   :width: 100%

   FEM has 135,389 free DOFs on one quarter. The IGA counts in the
   table cover the full body. Symmetry constrains the cut planes, so
   multiplying the quarter count by four would miscount unknowns.
   Compare the upper panels on the same 0–2 MPa scale. The lower
   right panel subtracts the uniform selective solution from THB.
   The signed colours saturate at ±0.2 MPa, so read the table for
   the largest discrepancies.

.. list-table:: Absolute von Mises differences from FEM (135,389 free DOFs per quarter) near the pocket
   :header-rows: 1

   * - Space
     - Free DOFs
     - Median (MPa)
     - P95 (MPa)
     - Max (MPa)
   * - Uniform C⁰
     - 21,912
     - 0.01097
     - 0.09408
     - 0.97793
   * - Uniform selective C¹
     - 21,048
     - 0.00738
     - 0.05868
     - 1.13933
   * - Local THB
     - 21,744
     - 0.00557
     - 0.04951
     - 0.93137

**Where do you need accuracy?** On the same 28,998 points near the
pocket as in step 36, THB reduces the median difference by 24% and
the 95th percentile by 16% relative to uniform selective C¹. On the
entire cut the median instead rises from 0.00162 to 0.00296 MPa.
THB strain energy differs from FEM by −0.146%, compared with −0.041%
for uniform selective C¹. Look at the lower corners near the clamp
to see where the two IGA solutions diverge.

The spaces also differ in how they join the original charts, so this
comparison cannot isolate the effect of marking alone. The maximum
remains sensitive to the FEM mesh at the sharp corner. This experiment
uses the Rust command line. See the
`THB reproduction instructions <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/tutorial-pocket/thb.md>`_.

For the integration rules behind this study, see
:doc:`../explanation/singular-maps`. To repeat a solve from the command line,
follow :doc:`compact-pocket`.


.. _pocket-h2-replay:

Check the two h2 solves without the desktop
--------------------------------------------

Use a fresh Bash session at the project root, a current Rust toolchain
and Python 3 with NumPy and SciPy. This uses the **saved variant and job**
from steps 19–21, not your original sketch. It checks the two solves,
not the links in your CAD document or the historical FEM comparisons.

.. code-block:: bash

   cargo fetch --locked
   cargo build --release --locked --offline --example solve_polynomial_native
   src=docs/results/tutorial-pocket
   for mode in no-auto-continuity auto-continuity; do
     python3 scripts/solve_native.py --engine rust --field certified-polynomial-q2-c0 \
       --desktop --h-level 2 --"$mode" --model "$src/feature.json" \
       --job "$src/job.json" --output "build/lesson-$mode"
   done
   python3 - <<'PY'
   import json, math, pathlib
   for mode, free, basis in [('no-auto-continuity', 21912, 'polynomial_Q2_C0'),
                             ('auto-continuity', 5280, 'polynomial_Q2_selective_C1')]:
       r = json.loads(pathlib.Path(f'build/lesson-{mode}/result.json').read_bytes())
       assert r['field_basis'] == basis and r['free_dofs'] == free
       assert r['analysis_subdivisions'] == 4 and r['q'] == 8
       print(basis, free, r['strain_energy_n_mm'], r['reaction_force_n'])
       assert math.isclose(r['reaction_force_n'][2], 60.4534364, rel_tol=1e-6)
       if mode == 'auto-continuity':
           assert r['c1_faces'] == 1936 and r['c1_interparent_faces'] == 0
   PY

Both reactions are about **+60.45 N** along z. Expect about 0.00287965
and 0.00287739 N·mm, respectively. ``--desktop`` here selects the Rust
study rules, not a window. The explicit h2 setting keeps both fields
fitted. If you see a physical grid, check the selected resolution and
:doc:`field identifier <../how-to/check-field-contract>`.
