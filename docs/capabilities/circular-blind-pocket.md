# Capability: circular blind pocket in an untreated NURBS parent

Kind: Capability. Initial kernel operator; no SolidCraft history or plugin
route is claimed by this capability.

## Admitted class

- One untreated parent of an audited `NurbsBody`, with a one-span,
  degree-one extrusion in a caller-supplied exact right-handed orthonormal
  frame.
- The parent section is a simple convex quadrilateral whose sides are
  visible from the requested circle centre. The frame normal follows the
  positive extrusion direction.
- The circle is rational on the quantized input, lies strictly inside the
  section, and has exact positive clearance from every parent side.
- The circle centre lies on one cap. The positive rational depth is less
  than the parent height; the pocket stops at a planar floor.
- The body has exactly one parent, no interfaces and no embedded design
  edges. Inputs connected to other parents are refused.

## Construction

The four exact annular parents from `section_patches::through_cut::ring`
retain their full height and their original outer-side parameterization. A
floor knot is inserted into each parent to make the wall's restricted span an
explicit Bézier cell; this refines the parameterization without changing the
four persistent parent identities or their geometry.
Below the floor (or above it for a pocket entering from the lower cap), four
sector parents fill the circular disk outside the inscribed quadrilateral,
and one bilinear core fills that quadrilateral. Thus one parent is replaced
by nine persistent NURBS parents: four annular parents and five floor-fill
parents. This increase is required to represent the cavity wall and the
material retained beneath the floor with conforming volume interfaces.

The sector outer traces copy the exact rational circle arcs from the annular
parents, including their internal knot spans. Each opposite trace is a
monotone piecewise representation of one straight chord, with positive
constant weights. The four chords form a convex quadrilateral; a bilinear
core covers it. The circle's four arcs and the four chords partition the disk
into four simple circular segments and the core quadrilateral. No collapsed
face or approximation is introduced.

## Certificates and tolerance

- Exact circle clearance and side visibility, using the existing through-cut
  predicates.
- Exact planar Bernstein Jacobian certificates for all annular spans, each
  disk-sector Bézier span, and the core; positive extrusion height preserves
  their orientation in 3D.
- Exact interface comparison and complete face coverage through
  `NurbsBody::validate_structure`.
- Boundary-shell closure through the native split-edge STEP view. A
  representative STEP was independently read by FreeCAD/Open CASCADE as one
  valid closed solid. Its volume agreed with the analytical stock-minus-
  cylinder volume within `3.9e-5 mm^3`.
- Independent volume target: removed material is exactly a circular
  cylinder, `pi * radius^2 * depth`. The generated Rust suite checks the
  native topology and a separate ignored witness test exports STEP for the
  FreeCAD/Open CASCADE volume audit.
- Tolerance: none; exact on the quantized input. Analysis admissibility is
  not qualified.

## Refusals

The operator returns an atomic typed/string refusal for nonpositive radius
or depth, a depth reaching or exceeding the opposite cap, a non-orthonormal
or left-handed frame, a non-extruded or multi-span parent, a circle outside
the material, insufficient exact clearance, an unsupported ring subdivision,
an occupied cap interface, an embedded edge, a split cap provenance region,
uncertified sector/core Jacobian, coefficient overflow, duplicate parent
identity, or a final interface/boundary audit failure.

## Qualification plan

The integration test includes a deterministic seeded family of 50 admitted
convex prisms and circles, translations, exact axis-permutation rotations,
and uniform rescalings. It also checks near-miss refusals and byte-identical
preservation of the input on refusal. Each accepted result passes exact
structure and interface-orientation audits; three representative results
also pass split-edge STEP closure. One separate STEP witness is volume-checked
by FreeCAD/Open CASCADE against the analytic stock-minus-cylinder value.

This prototype does not claim non-circular profiles, multi-span input
parents, pockets through treated parents, multi-parent cuts, preservation of
interfaces to neighboring parents, or `NativeHistory`/plugin integration.
