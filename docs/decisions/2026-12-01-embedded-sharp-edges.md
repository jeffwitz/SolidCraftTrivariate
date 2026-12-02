# Decision: construct embedded sharp edges in persistent NURBS parents

Kind: Capability.
Status: owner-authorized branch implementation, 2026-12-01.
Complements: D6, native NURBS parents and its N1–N5 migration contract.
Branch: `codex/nurbs-curved-edge-treatments`, from published `1139d70`.

## Direction and scope

The owner supplied the embedded-edge specification and requested its
implementation on the existing accessible branch. Keep `main` unchanged.
Prepare editable edges during construction using local hexahedral-cell
templates and edge-driven tensor assembly. During an edge treatment, insert
knots, elevate degree and change controls inside persistent parents. Do not
persist extracted Bezier children as replacement solids.

An embedded physical edge is on a parent boundary face, at an interior knot
in one tangent parameter. It is not an edge in the interior of the material.
A transverse section of its initial folded pair has two incident cells.
The construction must prove tensor compatibility; a valence count alone is
not a sufficient admission predicate.

Initial qualification concerns straight extrusion-parallel design edges on
planar translation-prism complexes. A census precedes template construction.
Curved cells, fan retopology and other edge classes are separate admitted
classes, never inferred from a fixture or recipe name.

## Implementation choices from the supplied recommendations

- Variant B keeps the interior C0 knot when the inner boundary is folded.
  The outer profile is an exact split conic or chord. Variant A removes a
  redundant knot only after exact homogeneous reinsertion proves that the
  entire edited parent admits the reduced basis.
- Chamfers use transverse degree two, so replacement by a circular fillet
  does not require a degree change. Contact nodes may remain C0 while the
  physical fillet is tangent. A regular circular contact is not C2.
- Construction templates act on temporary Bezier cells before fusion.
  Preparation may create the initial parents. Treatments preserve their
  identities and count, and leave all unaffected parents unchanged.
- T1 preparation must preserve all exterior-to-template interface maps.
  Templates are coordinated along complete axial chains; subdividing a shared
  end face without preparing its adjacent layer is not permitted.
- T2 may use a temporarily refined core to make the construction complex
  conforming. Its final core remains one logical parent.
- Placement is an explicit dimensionless policy applied to geometric cell
  depths. Contacts are physical distances and must fit the resulting fold.
  Report the admitted size; do not infer a size guarantee from the template.
- The new path requires strictly positive closed-span certificates and an
  additional coverage/non-overlap argument. This is its construction contract,
  not a reversal of D4 for existing singular-map capabilities.
- Existing legacy operators remain readable and available until their
  replacements pass the corresponding geometry and host gates.

## Persistence

The branch will define one reviewable native-parent envelope, with integer
homogeneous controls, exact rational knots, partial boundary regions and
oriented interfaces. Its reader accepts legacy Bezier models by an explicit
adapter. No arbitrary-precision wire format or floating tolerance is introduced.
The format is documented with its implementation before publishing it; this
branch does not migrate stored main-branch models in place.

## Deferred decisions

Top/bottom edges and vertex junctions require a design note before their
implementation; the supplied specification reserves the vertex-template
choice to the owner. The planner quality target proposed for sliver removal
is not an already-measured guarantee. Analysis qualification remains deferred.

## Evidence required

Report parents, spans, controls, bytes and temporary audit cells separately.
Prove exact trace preservation, the physical profile, boundary closure and
coverage. Repeated treatments and chamfer-to-fillet replacement must preserve
parents. Refusals are typed and atomic. History replay must reject altered
geometry. Each admitted capability has generated, invariance and near-miss
tests; no test of the former persisted-cell path is relabeled as parent
qualification.
