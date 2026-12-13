Construction from native sketches
==================================

SolidCraftTrivariate constructs rational tensor-product volume maps from
supported, explicit sketch families. A sketch is design input; a partition is
an inspectable construction result. These are separate objects: changing the
partition need not change the represented boundary, while changing a profile
may invalidate both the partition and its certificates.

The implementation is a collection of qualified families, not a universal
sketch-to-solid algorithm. Each family has its own schema, geometric
preconditions, finite search budget, audit, and regression fixtures. The
planner rejects a recipe when no candidate meets its contract; a valid CAD
shape is not necessarily representable by the available family.

.. figure:: ../_static/kernel-figures/construction-recipes.svg
   :target: ../_static/kernel-figures/construction-recipes.svg
   :alt: A section with a hole and an axial material interval supplies the geometry and supports for a volume construction.
   :figclass: kernel-figure

   A feature recipe carries both a material operation and useful construction
   information. This schematic explains that relationship; each supported
   input family still has its own admission and coverage obligations.

From a recipe to persistent parents
-----------------------------------

The sketch supplies boundary curves and feature semantics. A constructor
chooses compatible section maps and accounts for material intervals, pocket
floors and supported crossing events. Preparation can then reserve a local
support for a later edit, such as a folded corner containing an embedded edge.
Its partition is a construction choice, not the user-facing design topology.

Several builders described below still produce the legacy block complex.
For sources and edge neighborhoods admitted by the preparation predicates,
the native-parent route imports and prepares that geometry into authoritative
NURBS parents. Unrelated curved parents may be retained unchanged; this does
not admit their edges for treatment. Subsequent knot insertion, degree elevation and control edits
act on those parents. Temporary span extraction is useful for construction
and certification, but does not create persistent volume identities.
Changing a persistent partition requires a geometric or topological reason,
coverage evidence and lineage. See :doc:`persistent-volumes` and
:doc:`embedded-edges` for that editing contract.

Sketch arrangements and separators
-----------------------------------

The polygonal input family is ``sketch_layer_partition_v1``. It accepts an
outer straight-edged contour, cut contours, their axial material/void
intervals, and optional construction guides. The coordinates are integer
millimeters. A loop has 3--64 distinct vertices; the recipe allows at most 12
cuts, 64 guides, integer height 1--4096 mm, and coordinates bounded by
4096 mm. Winding is normalized. Self-intersections, repeated vertices,
contour contacts, cuts outside stock, and unhistoried nested or overlapping
cuts are rejected. With explicit Boolean history nested loops are allowed,
but touching or crossing loops remain outside this contract. This family
represents line segments exactly; arcs and NURBS require other schemas.

.. figure:: ../../results/planar-lookahead/mixed-sizes.svg
   :alt: Two partitions of one three-hole sketch with fourteen blocks each.

   Moving a separator endpoint changes the angle at a triangular hole. On this sketch the maximum sampled planar condition number drops from 559.00 to 45.48. Both layouts use fourteen blocks.

For polygon inputs, candidate arrangements include rectangular strips,
radial constructions, quadrilateral separators, and convex hosts. The
automatic planner builds and audits each supported candidate and selects by
block count, then by a sampled condition-number diagnostic with stable
tie-breaking. For this planner family, exact area coverage, face incidences,
and positive Jacobian bounds are conservative admission conditions; the
sampled score is not a certificate. D4 does not make strict positivity a
universal CAD requirement: another construction may admit a boundary-singular
map with its own proof of physical validity, shell closure, coverage and
non-overlap.
The convex-host path handles multiple disjoint convex cuts with shared
separator points and floor cells for blind cuts. Candidate search is bounded
and a refusal does not imply that the sketch is geometrically invalid.

The NURBS path first extracts active Bézier spans and builds a planar
arrangement of supported intersections. ``plan-sketch`` reports the events
that the constructor will use; it does not promise that an arbitrary pair of
curves has an exact finite representation as a regular NURBS intersection.
For supported transverse profiles, event parameters, orientation, source
span, and provenance are retained through subdivision. Tangencies, stationary
parameterizations, unsupported loop relationships, arithmetic overflow, or
an unresolved event cause refusal rather than a guessed arrangement. See
``tests/counterexamples/nurbs_multiloop_stationary.json`` and
``tests/counterexamples/g2_cross_ordinary_levels.recipe.json``.

An arrangement is not just a set of drawn separators. The graph records
vertices, oriented edges, source support, parameter interval, and role as
boundary or interior separator. Shared intersections become common vertices.
The resulting cells must admit the selected volume maps and conforming
interfaces. The general problem of exact cubic curve arrangements has a
substantial literature. Eigenwillig, Kettner, Schömer, and Wolpert give a
complete, exact, and efficient algorithm for arrangements of planar algebraic
curves of degree at most three, including degeneracies such as tangencies and
singularities. That result is background, not the algorithm claimed for every
SolidCraft family: *Exact, efficient, and complete arrangement computation
for cubic curves*, *Computational Geometry* 35(1--2) (2006), 36--73,
`DOI 10.1016/j.comgeo.2005.10.003 <https://doi.org/10.1016/j.comgeo.2005.10.003>`_.

Implemented arrangement and planning modules include
``src/sketch_arrangement.rs``, ``src/sketch_quad_separators.rs``,
``src/sketch_radial.rs``, ``src/sketch_convex_hosts.rs``,
``src/sketch_nurbs.rs``, ``src/sketch_intersections.rs``,
``src/sketch_rational_event.rs``, and ``src/sketch_partition_plan.rs``.
The higher-level polygon contract and reproduction commands are documented in
the repository `README <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/README.md>`_.

Multiple holes and partition choice
-----------------------------------

For several disjoint polygonal holes, the convex-host planner separates holes
into hosts, adds rational split points to host boundaries when needed, and
uses the same separator points on both incident hosts. Blind cuts add floor
cells that reuse the wall vertices. The method is described with its corpus
and limitations in the
`convex-host report <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/convex-host-rings.md>`_. In particular, arbitrary
non-convex stock, arbitrary nesting, intersecting contours, and every
possible vertex-count combination are not promised. Other families cover
selected multiple circular bores and crossed NURBS tools; they have distinct
recipes and topology contracts.

Useful reproducible inputs include:

* ``tests/references/polygon_prism_corpus.json`` for polygonal benchmark cases;
* ``tests/references/sketch_boolean_blind_pocket.recipe.json`` for a guided blind
  pocket;
* ``tests/references/nurbs_multiloop.recipe.json`` for supported NURBS loops;
* ``tests/references/nurbs_cross_oval.recipe.json`` and
  ``tests/references/g2_cross_plate.recipe.json`` for cross-axis examples;
* ``tests/counterexamples/`` and ``tests/regressions/`` for explicit refusals
  and reproduced defects.

Fixture inventory evolves with the repository. The family identifier inside
each JSON file is authoritative; filenames alone do not define a schema.

Extrusion, layers, and cross-axis construction
----------------------------------------------

For an extrusion ``X(u,v,w) = S(u,v) + w d``, where ``d`` is the sweep vector
over a unit axial parameter interval, the Jacobian determinant is
``(S_u x S_v) . d``. The extrusion constructor can
therefore certify regularity from the planar determinant when the profile is
simple and the direction is transverse. Axial layer construction partitions
the sweep at feature start/end levels, pocket floors, shoulders, and supported
crossing events. Legacy constructors use a common subdivision on both sides
of each level to preserve whole-face interfaces. Native parent incidence can
instead compare exact traces on recorded parameter subregions. Void intervals
do not become inactive material blocks.

The ``nurbs_sketch_strip_v1`` family extrudes the region between two
monotone rational NURBS boundaries. Degree is 1--3, weights are positive,
knots are clamped integers under a common rational scale, and both profiles
must admit a common span partition and compatible parameterization. The
constructor proves strict longitudinal monotonicity and a positive gap over
each closed span using Bernstein bounds. It preserves the source parameter
interval for each output block. See the
`NURBS strip reference <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/nurbs-sketch.md>`_ and
``tests/references/nurbs_strip.recipe.json``.

``orthogonal_sketch_features_v1`` builds supported orthogonal feature stacks
and propagates compatible traces through multiple layers. Cross-axis bores
and NURBS profiles use specialized constructors: a transverse operation can
change section topology, so a single extrusion template cannot simply be
continued through the event. Intersections must be explicitly planned and
represented by shared edges/faces. For rational surfaces the intersection
curve need not itself be rational; the constructor supports only qualified
cases and refuses unresolved intersections. The crossed-profile example,
its exact-event recipe, and limitations are in the
`crossed-NURBS reference <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/nurbs-cross.md>`_.

Important implementation entry points are the `NURBS extrusion module <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_extrusion.rs>`_,
`curved-sketch builder <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/curved_sketch.rs>`_,
`curved-sketch audit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/curved_sketch_audit.rs>`_,
`orthogonal sketch builder <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/orthogonal_sketch.rs>`_,
`crossed NURBS constructor <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_cross.rs>`_,
and `multi-loop NURBS constructor <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_multiloop.rs>`_.
The API is exposed through the Rust crate where the module is public; JSON
adapters are separate from the geometry kernel.

Topology, interfaces, and conformity
------------------------------------

The legacy Bézier block is defined over the closed unit cube. A native
``NurbsVolume`` instead has the tensor-product domain defined by its exact knot
vectors. Its six parameter sides are covered by explicit oriented interface
regions and boundary regions. These regions need not occupy a whole parent
side. The structural audit checks parameter-side coverage without gaps or
overlapping interiors; exact trace comparison checks the recorded shared maps.
Neither check alone proves physical injectivity or material coverage.
Design-face identity and parent IDs are semantic metadata; they are not
inferred from a global numbering after an edit. See :doc:`exact-interfaces`.

Legacy constructions can require subdivision propagation: a cut introduced on a
parent face must be carried across exactly matched faces until the whole
complex conforms. `mapped seam discovery <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/mapped_seams.rs>`_
discovers supported exact traces; `mapped cut propagation <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/mapped_cut_propagation.rs>`_
propagates their rational subdivisions. A
bounded propagation budget can yield refusal/indeterminate status. Edge-only
or vertex-only contact does not establish a volume interface. Euler counts
and sampled classifications are useful consistency checks, but neither proves
local manifoldness, injectivity, or complete coverage by itself.

That persisted-cell mechanism is retained for compatibility, not extended as
the native NURBS editing strategy. A knot inserted into a native parent
preserves its map. Its neighbor can retain its own stored grid because the
interface comparison uses temporary common refinement. A changed physical
trace still requires a coupled construction; knots alone cannot repair it.

This distinction is also visible in a precise topological existence theorem.
For a connected domain whose boundary is a connected surface with topological
quadrilateral mesh ``Q``, Erickson proves that ``Q`` extends to a topological
hexahedral mesh of the interior if and only if ``Q`` has an even number of
quadrilaterals and no odd cycle in ``Q`` bounds a surface inside the domain.
The paper also states that the results extend to domains with disconnected
boundaries. This concerns existence of a topological mesh; it is not a
geometric parameterization or a rational-map certificate.
SolidCraft's family certificates remain specific to their represented blocks.
See Erickson, *Efficiently Hex-Meshing Things with Topology*, *Discrete &
Computational Geometry* 52(3) (2014), 427--449,
`DOI 10.1007/s00454-014-9624-3 <https://doi.org/10.1007/s00454-014-9624-3>`_
(`author's paper page <https://jeffe.cs.illinois.edu/pubs/hexmesh.html>`_).

From design features to volume maps
-----------------------------------

Chen, Bu, Jin, Xu, and Li describe a segmentation--mapping--merging pipeline
whose input is a semantic design-feature network, supplied interactively or
extracted from an existing model. They derive geometric feature networks,
segment these into complete feature networks, map each complete network to a
volume patch, then merge and adjust the patches for IGA. The comparison with
SolidCraft is at the workflow level: selected SolidCraft families arrange
explicit sketch features, construct rational control nets, and assemble
patches subject to their own coefficient checks. SolidCraft does not claim to
implement Chen et al.'s semantic feature extraction, network segmentation, or
patch-optimization method. The cited paper demonstrates its method on complex
mechanical and free-form models; it does not establish the correctness of a
SolidCraft construction.
Each admitted family also specifies which input configurations it can
certify and what a refused edit does to its prior state. Compare the
geometric representations and admission conditions when translating an
example between these approaches.
L. Chen, N. Bu, Y. Jin, G. Xu, and B. Li, “Construction of IGA-suitable
Volume Parametric Models by the Segmentation--Mapping--Merging Mechanism of
Design Features,” *Computer-Aided Design* 146 (2022), article 103228,
`DOI 10.1016/j.cad.2022.103228 <https://doi.org/10.1016/j.cad.2022.103228>`_.

Reproducing a build
-------------------

From the repository root, use a source recipe, then audit the serialized model
before exporting:

.. code-block:: console

   cargo run --locked --offline -- build tests/references/nurbs_strip.recipe.json build/strip.model.json
   cargo run --locked --offline -- audit build/strip.model.json
   cargo run --locked --offline -- plan-patches build/strip.model.json build/strip.patches.json
   cargo run --locked --offline -- export-step build/strip.model.json build/strip.step
   cargo run --locked --offline -- export-analysis build/strip.model.json 16 build/strip.analysis.json

The CLI routes through the same constructor and audit as the library. A
successful build means the family-specific checks passed; it does not imply
that a downstream STEP reader, a distinct B-Rep kernel, or an analysis solver
has independently validated the export. Use the independent replay scripts
and reports linked from the family pages for those claims.

Revolve a section
-----------------

Draw a closed profile on XY. Leave a gap for a hollow part. For
example, join the points (3, 0), (9, 0), (9, 2), (5, 2), (5, 7) and
(3, 7) in millimetres and close the loop. Finish the sketch. In the
plugin's Sketch ribbon, choose **Revolve**, select Y, set the offset to
zero and use 360 degrees for a flanged sleeve. With 137 degrees the
opening exposes the shoulder and the two radial end faces. The profile
starts moving toward positive Z. An offset of 2 on Y moves the axis to
the line x = 2. Selecting X instead moves the axis to y = offset.

The result is a fixed native volume snapshot. Recreate it after editing
the sketch. For a **solid shaft**, draw one straight edge on the
axis and make its two neighbours perpendicular to it. For example,
draw a rectangle from (0, 0) to (4, 8), choose Y, offset 0 and 360°.
The cylinder has radius 4 mm and length 8 mm. The centre is filled
by sectors. Do not cross the axis or touch it at a single point.
The section patches along the axis must be linear with constant weights.

For a stepped shaft, move the axis to the left edge of the example profile.

.. code-block:: bash

   target/release/solidcraft-trivariate revolve-sketch \
     tests/references/revolve-section.json y 3 360 shaft.step

To reproduce the example from the repository root, run

.. code-block:: bash

   cargo run --release --bin solidcraft-trivariate -- revolve-sketch \
     tests/references/revolve-section.json y 0 360 sleeve.json
   target/release/solidcraft-trivariate revolve-sketch \
     tests/references/revolve-section.json y 0 137 sleeve.step

The recipe height supplies a temporary straight section for the planner.
The angle determines the sweep. Each quadrant uses a rational quadratic
arc. At a full turn the last and first volumes share a seam. At other
angles the command reports the upper bound on the final trim displacement
in millimetres. Multiples of 90 degrees have zero trim error.
