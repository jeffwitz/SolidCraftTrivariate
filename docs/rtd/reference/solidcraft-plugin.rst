SolidCraft viewport and sketch bridge
=====================================

The geometry service owns the rational volume maps. SolidCraft owns the display
of a design. The bridge passes construction sketch entities for a planar layout
and a STEP boundary representation for a solid. SolidCraft reads the boundary
and tessellates it using the same display path as any other CAD body in the
application. Changing the viewport quality requires no change to the volume
maps. The STEP file carries the boundary; retain the model JSON for interior
charts, exact weights and analysis.

Current native workflow
-----------------------

Use :doc:`current-capabilities` and :doc:`native-feature-history` for the
current typed history, sidecar contract and admitted feature composition.
The native SolidCraft path builds the entire result in the trivariate
kernel; unsupported native requests are refused rather than delegated to
host Booleans or host fillets. The older bracket and tool workflows below
are historical, separately qualified interfaces.

Edit an operation in the history panel
--------------------------------------

With plugin 0.6.25 or later on SolidCraft 0.63, open **Sketch → Historique**.
The history panel docks on the left below the browser. The browser
groups the entire native body under one feature. The panel lists the
operations and their current dimensions in millimetres.

1. Double-click a row or select it and click **Modifier**.
2. Change the prefilled length. A chamfer has two setbacks in the
   original selection order. A circular blind pocket has depth and radius.
3. Choose **Apply**. The kernel replays the following operations on
   the native volume. For example, increasing an extrusion height
   lengthens through holes while keeping the depth of blind pockets.
   A failed replay or export leaves the previous body in place.
4. After **Undo**, **Redo** or switching documents, click
   **Relire l’historique** to display the active revision.

With plugin 0.6.26, select a longitudinal edge and both adjoining edges
of one end of a straight-sided extrusion. Leave whole-contour selection
off. One fillet or chamfer command gives the three edges a common
initial size. In **Historique**, **Z** marks the longitudinal operation.
The other two rows show their sketch identities with **+** for the upper
end or **−** for the lower end. Edit one row to change only that edge.
To mix chamfers and fillets, pick the original edges in separate commands.
The longitudinal profile follows the offsets of the two end treatments.
This construction requires independent straight wall directions and
clearance for the entire moving profile.

Keep the native companion files when moving a document. Only dimensions
recorded in a native section history can be edited. The original sketch
and selected edges stay fixed. For dimensions already linked with
**Publier les cotes**, use **Change Parameters** and then **Actualiser**.

Preview an edit in SolidCraft 0.63
----------------------------------

Select a closed sketch and choose **Extrude**. For a separate part choose
**New body**. With depth 12 mm and a start offset of 1 mm, the endpoints
measured along the sketch normal are as follows.

.. list-table::
   :header-rows: 1

   * - Direction
     - Start (mm)
     - End (mm)
   * - One side
     - 1
     - 13
   * - Reverse
     - −11
     - 1
   * - Symmetric (total length)
     - −5
     - 7
   * - Two sides, second depth 3 mm
     - −2
     - 13

.. figure:: images/preview-extrude.png
   :alt: SolidCraft 0.63 extrude dialog with preview enabled
   :width: 100%

   The yellow preview includes the inner loop of the sketch.

Changing the placement of an XY section with a hole moves the hole with
the stock. An offset section is stored as a static native body. For a
through cut, attach a sketch to an end face of an editable native section,
choose **Remove material** and enable **Through all**. The kernel uses the
current section height. Enter a depth for a lateral cut.

Select one edge for a local **Fillet** or **Chamfer**. For a closed
horizontal rim enable **Treat the entire end face contour**. Only edges on
the selected loop enter the preview. A second chamfer distance of zero
means equal setbacks. **Flip distances** exchanges two unequal setbacks.
On native sketch extrusions **Tangent chain** follows smooth joins and
stops at a sharp corner. Clear it to limit the edit to the picked sketch
curves. A single circle or spline can have several visible segments.
They still belong to the same design curve. At a tangent join, stopping
a constant-radius treatment abruptly is refused. Enable the chain or
select the adjoining edges too. This control does not extend the pick
contracts of separate cuts or crossed sweeps.

.. figure:: images/preview-chamfer.png
   :alt: SolidCraft 0.63 chamfer dialog with preview enabled
   :width: 100%

   The chamfer form separates edge selection from the two setback distances.

.. important::

   SolidCraft draws the yellow preview on a disposable copy. It has no
   access to native sidecar files. **Run** rebuilds and checks the actual
   trivariate volume, which can still refuse the request. **Cancel**
   discards the preview. For a partial revolution on the opposite side of
   an axis the preview can turn in the opposite direction. The native
   sweep starts toward positive Z.

.. figure:: images/preview-revolve.png
   :alt: SolidCraft 0.63 revolve dialog with preview enabled
   :width: 100%

   A full turn of a profile touching the axis produces a solid shaft.

Native opening and perimeter edits
----------------------------------

For a spline through-opening on an eligible native stock, select the rim
where the through-wall meets the top or bottom planar face. Multiple display
segments can resolve to the same design rim. The cap lineage distinguishes
the two rims. Fillet takes a radius; Chamfer on this class takes equal
setbacks. Select a current contact edge to replace an earlier treatment.

Try a quarter disk extruded from two radii and an arc. Pick the top arc
and leave the whole-contour option off. The treatment stays concentric and
ends on the two radial walls. A part with a rounded rectangular corner
behaves differently. With **Tangent chain** on, the arc also selects
the two smooth straight runs, up to their next sharp corners.

Free ends of a selected polynomial spline can slide along straight walls
when the curve meets them at right angles. A quadratic graph between
parallel walls can also meet them obliquely when the native offset
certificate succeeds. The tolerance on either fitted surface is one
micrometre relative to the quantized input. Curved stops, colliding
profiles and unsupported corners can still be refused.

For straight sketch edges the native kernel solves for both endpoint
motions against the adjacent wall planes, including oblique planes.
There must be sufficient material around the strip. Two adjacent
symmetric chamfers may have different setbacks. The intersection edge
between two existing blends has its own admission test.

The ribbon submits a semantic request to the trivariate kernel. A refusal
preserves the prior operand and the host timeline. An accepted operation
should be tested by Undo, Redo and save/reopen on the resulting document.
Opening a previously saved result starts a fresh host undo history.

Persistent-parent vertical edge workflow
----------------------------------------

The reviewed SolidCraft 0.52 adapter supports one visible extrusion-parallel
edge on a body carried by a single native STEP import feature. Start from a
**Build Recipe** result with canonical sketch lineage. In **Chamfer** or
**Fillet**, choose one straight vertical corner in the viewport and enter
the setback or radius in millimetres. To replace the treatment, select one
of its current vertical contact edges against the original walls. Each
contact resolves to the same original native design-face pair and piece
index. Select another eligible
sharp corner to apply a separate edit.

The host passes the two current incident import-face handles, and the
adapter verifies the candidate's endpoint and midpoint geometry against
the audited native presentation. The local host handles and edge indices
belong to that presentation. The kernel design-face pair and piece index
carry the selection identity across replacement. The adapter sends the
resolved request to the native transaction, which computes and certifies
the edit. A successful request publishes one import timeline edit. The
import's STEP comments keep its editable native operand and history.
An ambiguous selection or refused request preserves the preceding import.

Desktop verification
~~~~~~~~~~~~~~~~~~~~

Run the current smoke script with the candidate plugin ZIP, an empty output
directory and the active desktop display. The recorded SolidCraft 0.52.0
run used:

.. code-block:: bash

   DISPLAY=:0 python3 scripts/check_solidcraft_embedded_edges.py PACKAGE.zip EMPTY_OUT_DIR

The script reads live edge rows from the graphical host, invokes the
plugin command entry and writes the resulting documents, host log and
``report.json``. The integrated WASM built from ``df5997c`` passed the package
check and the complete rectangular sequence in 19.40 seconds locally.
On the 40 × 40 × 12 mm plate it applied a 0.5 mm chamfer and a disjoint
0.5 mm fillet, replaced the first treatment with a 0.75 mm fillet selected
through a contact edge, saved and reopened the document, refused a 100 mm
replacement, and accepted a 0.375 mm chamfer after reopening. The five
native parent IDs remained stable. The reopened STEP bytes and canonical
operand matched the pre-save state. The refused request preserved the same
state.

In a separate SolidCraft 0.52.0 run using ordinary viewport clicks and the
native ribbon, a 0.25 mm chamfer and its replacement by a 0.25 mm fillet
both kept five parents and the same original native edge key. Their
measured volumes were 19,199.625 mm³ and 19,199.839048622547 mm³. That run
exercised the actual selection and dialog path.

For the optional through-bored stress case, run the same command with
``--bore --guest-ms 120000``. The plugin candidate completed the same
sequence with 44 native parents under that isolated test ceiling. The
rectangle uses the default 30,000 ms guest ceiling.

The adapter contract and trial procedure are in the
`candidate branch reference <https://github.com/jeffwitz/SolidCraftTrivariate/blob/83d936bcd913ece65ba3e76436cb8f01a050b7ec/docs/capabilities/solidcraft-embedded-vertical-edges.md>`_.
See :doc:`embedded-edges` for the kernel contract and the
`capability matrix <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md>`_
for the verified host scope.

Compact sketch ribbon
---------------------

This workflow uses the STEP-backed sketch bridge. Launch the separate compact profile to open the sharp FieldCraft bracket:

.. code-block:: bash

   python3 scripts/solidcraft_compact_desktop.py /path/to/solidcraft-trivariate-0.5.0.zip

Its Sketch tab pins new sketch, line, two-point rectangle, coincidence,
horizontal/vertical, fit-point spline, control-point spline, finish and cancel. The same ribbon adds **extrude**,
**drill**, **boolean**, **chamfer** and **fillet**. Standard modeling tabs are
hidden. SolidCraft still provides its sketch section menus and global search.
On SolidCraft 0.48.1 the Sketch-tab plugin buttons use the host's plug glyph;
the entry dialogs use the package's operation icons.

* **Extrude** takes the latest authored sketch by default. On an attached planar
  face choose **Add material** or **Remove material**, then enter a positive
  depth in millimetres. The attachment identifies the body; its outward normal
  sets the sign. **New body** creates a separate solid. Linked face outlines
  and construction geometry are excluded from the authored profile.

  Admission depends on the selected native body and its profile. On the
  current native section route, geometry and replay remain kernel-owned.
  Older tool-only experiments do not establish native-body capability.
  See :doc:`current-capabilities` for the supported classes.
* **Drill** cuts a centered through-bore. On the reference box enter a radius.
  On a rectangular sketch extrusion also identify the original sketch and height.
* **Boolean** accepts the reference box and crossing cylinder as two viewport
  picks. The chosen operation updates the stock feature and suppresses the tool.
* **Fillet** and **Chamfer** accept viewport picks on a single solid. For a
  sharp body created by the trivariate **Build Recipe** or **Extrude** command,
  select one explicit edge. The plugin retrieves the exact rational model
  sidecar, matches the selected SolidCraft edge by its world-space midpoint
  and endpoints, and calls the Rust trivariate edge-treatment constructor.
  The constructor returns the edited spans; the kernel sews their exact
  boundary and the plugin replaces the STEP payload of the same import
  feature. The host ``solid.fillet`` and ``solid.chamfer`` commands are not
  used for these qualified trivariate edits. The radius or equal chamfer
  setback is converted to a rational millimetre value with at most six decimal
  places. A match that is missing or ambiguous, or a constructor refusal,
  leaves the feature unchanged.

  The original single-treatment adapter is historical. The newer native
  section route supports typed history, replacement and replay of admitted
  cap treatments and through cuts. A missing or ambiguous native operand
  is refused. The fixed-partition bore-rim example remains available
  through **Build Recipe** under its separate contract.

Sketch and extrusion
--------------------

For a closed polygonal sketch on the origin XY plane, the companion enumerates
the exact edges with two incident planar cells. A separate native sketch holds
one construction line per shared edge. The descriptor keeps its rational
coordinates, the source feature and the source timeline. Only the host display
coordinates go through a floating-point conversion. A rectangle can give zero
interior lines. The L profile from the bracket history gives one diagonal from
(0, 0) to (8, 8) mm, two cells and, at 40 mm height, 32,640 mm³. This is the
layout **before** the bracket's later fillet and holes.

To create an ordinary SolidCraft design with the overlay initially hidden, run
the following from the repository root:

.. code-block:: bash

   cargo build --release --locked
   python3 scripts/solidcraft_preview_design.py \
       tests/references/solidcraft_sketch_bracket.timeline.json 1 build/bracket.sc

Open the design and toggle **SCT Partition 1** in the SolidCraft browser.
The preview can also be generated when the timeline contains only the sketch.
The preview accepts integral polygon coordinates in the planner's ±4096 mm
range and coincident, horizontal and vertical line constraints. The extrusion path accepts a
positive new-body extrusion of 1 through 64 mm with the supported profile
selection. It applies the same planar planner through the actual thickness.

.. figure:: ../../results/solidcraft-plugin/native-sketch-toggle.png
   :alt: Two crops of the same native SolidCraft viewport, with the dashed diagonal hidden and shown.
   :width: 400px

   Identical crops of the SolidCraft desktop. The partition is hidden on
   the left. On the right the dashed construction line joins the origin
   to the reentrant corner. The solid and source profile are hidden in both
   captures to isolate the overlay.

For a captured two-feature timeline, these commands build the exact result for
inspection in either SolidCraft or FieldCraft:

.. code-block:: bash

   target/release/solidcraft-trivariate sketch-preview timeline.json 1 partition.json
   target/release/solidcraft-trivariate extrude-sketch timeline.json model.json
   target/release/solidcraft-trivariate export-step model.json result.step

SolidCraft exposes sketch visibility and shaded body display separately. The
stock shaded setting suppresses the body's edge overlay. Switching display
styles can expose edges between adjacent STEP boundary faces. The volume
partition remains recorded in the model JSON. FieldCraft's stable 0.8.1 headless reader refused the STEP;
its design reader accepts format 57 and SolidCraft 0.48.1 writes format 66.
FieldCraft nightly 0.8.1-nightly.20261124.89.1 opened the trivariate
box-minus-cylinder STEP and rendered it through its own viewport. The
`two-client test and original screenshots
<https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/46017997317>`_
use the same STEP bytes in both clients. FieldCraft's snapshot includes
boundary-face edges. The SolidCraft shaded display setting applies only in
SolidCraft.

Intersecting oblique pockets
----------------------------

The SolidCraft reference starts from a 40 mm cube with two disjoint openings
on its top face. Tool A has a periodic cubic control spline. Tool B has four
weighted quadratic arcs with distinct tangent directions at their joins.
Each pocket is a loft between a profile and its translated copy. The two
translation vectors are (10, 0, −22) and (−8, 0, −17) mm. Both tools end inside
the cube and their volumes intersect below the top surface.

.. code-block:: bash

   python3 scripts/check_solidcraft_oblique_cube.py
   solidcraft build/solidcraft-oblique-reference/both.sc

.. figure:: ../../results/solidcraft-plugin/oblique-cube-section.png
   :alt: Native section through two oblique blind pockets that meet below separate openings.
   :width: 520px

   SolidCraft section at y = 20 mm. The hatched material separates the mouths
   and remains below both floors. The two swept voids communicate at depth.

The script rebuilds both single cuts and the combined cut as independent
SolidCraft documents. It reopens them, checks their closed shells, and tests
seven material locations in each. Inclusion–exclusion of their measured
volumes gives a tool overlap of 440.91218 mm³ and a remaining volume of
60,497.17099 mm³. The B-rep reference uses the host's modeling kernel. Its
volume and classifications qualify the reference geometry; qualification of
trivariate charts requires a separate construction and determinant audit.

A separate native trivariate fixture, ``oblique_blind_pockets_v1``, uses a
10 mm cube, two interior footprints, and independent shear slopes +1/5 and
−1/10 in y per millimetre of depth. The floor depths are 7 and 5 mm.
The first profile has a true C¹ quadratic span joint with unequal second
derivatives. The other profile is rectangular. Both closed profiles have
corners. The openings overlap at the surface in this fixture. The planar
wall envelopes change order at an interior depth that varies with x.

The construction has 64 whole tensor-product charts and 122 shared faces.
Their Bernstein certificates bound the Jacobian determinant from below by
0.29583 mm³. The source-profile inequalities agree with the cell coverage on
616 off-boundary probes. SolidCraft opens the exported STEP as one closed
solid with 140 boundary faces and volume 871.43658667 mm³.

.. code-block:: bash

   target/release/solidcraft-trivariate build tests/references/oblique_blind_pockets.recipe.json pockets.json
   target/release/solidcraft-trivariate export-step pockets.json pockets.step
   solidcraft pockets.step

The Rust constructor reads the stock, ordered profiles, directions and
blind depths. It accepts a piecewise quadratic lower wall and a rectangular
second profile of the same width, with shared ends and one strict interior
crossing throughout the footprint. In this example changing the first depth
from 7 to 8 mm removes another 16 cubic millimetres. Neither profile is a
smooth periodic oval. Disjoint openings, exits through stock and crossings
outside their common depth are not covered by this arrangement.

Native rendering checks
-----------------------

.. code-block:: bash

   python3 scripts/check_solidcraft_native_render.py --help

The check imports exact boundaries, calls the host's ``model.mesh`` and takes
snapshots with the stock renderer. The number of display triangles depends on
display settings. Mechanical elements and rational volume spans are counted
separately. The fixed-partition FieldCraft bore chamfer and fillet use their
native boundary exports. The fillet has a singular contact rail; a successful
display establishes neither an analysis qualification nor the suitability of
that parameter map for every field space. Under the current geometry-first
D4, boundary singularities are recorded and assessed through geometric
validity rather than rejected solely by a strict closed-domain Jacobian test.

Selecting bracket rails for a native edge edit
----------------------------------------------

In the matched 36-chart bracket document, pick a top outside rail or select
both rails meeting at (0, 0, 40) mm. SolidCraft can report ten edge segments
for these two rails. The plugin resolves the selection against one audited
shell and sends it to the Rust operator in a single edit. The corner uses
a miter shared by both treatment bands. At the inner bend, selecting the
return at z = 0 or 40 mm also treats the straight tangent runs on both wings.
The interlayer arcs at z = 10 and 30 mm are smooth seams on one wall.

Fillet takes a radius in millimetres and Chamfer takes an equal setback.
Both default to 0.25 mm. Each original design volume keeps its identity.
An axial knot splits each of the ten affected cap-layer charts into two spans.
For the fillet the axial parameter has zero speed at the terminal cap.
Its speed is strictly positive in the interior, where the planar Jacobian
factor is certified by a Bernstein bound. Mechanical qualification of that
singular cap is a separate experiment.

The native bracket operator admits the audited fixed and parameterized
bracket families. The STEP replacement in SolidCraft supports one native edge
edit per imported companion. Start each independent comparison from the
original paired document and model.
