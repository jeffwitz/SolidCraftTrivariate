# Optional G+Smo geometry preflight

**State:** experimental validation utility; integrated under `tools/gismo`,
but not a generally qualified analysis adapter.

## Admitted input class

The current reader accepts standard G+Smo XML containing 3D tensor NURBS
geometries emitted by SolidCraft's `native-parents` export. The current mapped
C0 gate accepts a complete boundary map in which every patch side is either
external or paired exactly once with another complete patch side. Interface
orientation is supplied by the explicit map, not inferred from proximity.

The qualification fixture has two rational patches with unequal axis degrees,
nonuniform weights, nonunit parameter domains and one exact full-side C0
interface. A separate exact rational oracle checks position and first
derivatives. This is one asymmetric witness, not a generated qualification
corpus.

## Inputs and outputs

Inputs are the geometry XML, the canonical geometry map, the boundary map and
an independent exact-value oracle. The reader prints patch degrees, knot
vectors, domains, control points, weights, positions and first derivatives.
The preflight driver checks an affine displacement field, its constant
gradient, the residual and the interface trace mapper. Numerical comparison
thresholds in this tool are test gates, not SolidCraft geometry tolerances.

The tool only produces analysis diagnostics. It does not change or persist
NURBS parents, topology, history or plugin state. It does not claim that
Rust and G+Smo analysis spaces or global degree-of-freedom orderings match.

## Refusals and limits

The mapped gate refuses partial interfaces, incomplete side coverage,
duplicate side assignments, unsupported map schemas and disagreement between
the geometry ordinals and maps. G+Smo's `Geometry::id()` is not relied on for
the XML identifier; the reader's `getAll` ordinal is cross-checked against the
XML IDs and geometry map.

Not qualified: arbitrary generated bodies, a 50-instance rigid-motion/scale
invariance, partial interfaces, a common Rust/G+Smo analysis space, mechanical
comparison claims, FieldCraft, convergence, performance, or general mechanics
boundary conditions. Do not describe this utility as a generally qualified
interoperability or mechanics capability.

## Qualification still required

Before general qualification, add a frozen seeded generator with at least 50
admitted asymmetric rational multipatches and held-out cases; include axis
permutations, rigid translations, uniform rescaling, rational weights, and
supported full-side orientations. Refuse near-miss partial or incompatible
trace spaces atomically. Compare geometry, Jacobians, traces and global DOF
maps against an independent oracle. Freeze the mechanics protocol and verify
the analysis basis and actual DDL mapping before any cross-solver quantitative
claim.

Current build pins and observed preflight gates are recorded in
[`the S5.1 preflight review`](../reviews/2026-12-09-gismo-s51-preflight/README.md).
