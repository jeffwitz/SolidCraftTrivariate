# Conforming layers along native wall junctions

**Capability · opt-in.** Construct a new fitted working partition and a
cubic rational spline extraction, not just tags for subsequent refinement.
Start from the [wall junction planner](wall-junctions.md). No new CAD
entity, job format, edited source block or solver setting.

## Call and admission

`section_patches::mixed_sweep::post::wall_junction::layers::build(blocks,
design_faces, &width, cell_budget)` takes the native block and design
inventory. Requires the regular aligned whole-face tensor class of the
planner, degrees one through three, positive weights, identical elevated
homogeneous traces and at least one actual two-identity seam. Not the
mixed sweep adapter: triangular tapers and singular fillet cells are not
admitted. No recipe, operation count, world axis or stress data are used.
All identities, including stock, participate. They describe design regions,
not necessarily creases. The input must already resolve every intersection
as edges of material cells. This is not a Boolean or an unstructured fill.

`width` is a rational minimum fraction of each incident parent interval,
strictly positive and at most one half. It is **not** a physical distance,
normal offset or guarantee of element aspect ratio. `cell_budget` includes
all leaves, including those needed only for conformity. No approximate
construction, local numeric tolerance or geometric matching: exact on the
quantized input. Invalid inputs, no rail, insufficient budget, failed
incidence, incompatible extraction or failure to reproduce the geometry
return an error, never a partial or downgraded net.

## Automatic partition

1. Match the four topological sites of each oriented planner span against
   the twelve edges of every incident box, independent of edge traversal.
   Include all material sectors of a reentrant edge, not just the boxes
   carrying boundary faces. For each match request a layer from the two
   corresponding ends of its transverse parameter intervals. A corner can
   belong to several ribbons without duplicating matter.
2. For each parameter direction form sheets by joining neighbors across
   **only** faces tangent to that direction. All cells of a sheet must share
   the same cut coordinates. Never transmit a split across a gap by proximity.
   Sheet closure can extend beyond one junction zone. A single-sided request
   cuts at `width` from the requested end. Opposing requests initially meet
   at the midpoint. This compact partition must fit the budget.
3. Where `1 - 2 width >= width`, try a separate central interval between two
   opposed bands of the requested width. Process sheets in descending sector
   demand, then local axis and first parent index. Reprice the extra slice
   with the actual transverse subdivisions after every accepted change. No
   thin residual interval is forced. This is greedy, not an optimality claim;
   failure of the final spline audit is a refusal, not a budget fallback.
4. Restrict elevated homogeneous controls on the Cartesian product of the
   selected intervals by shared exact Bézier operators. Pair siblings and
   match descendants across each original face by transverse slot. Transfer
   each exterior side's design identity; re-enumerate the entire new exterior
   and check exact homogeneous traces. Preserve all three parent intervals in
   `children[i].bounds` (the legacy `Element.window` stores only the last
   two). `ribbons` lists incident source rail/span indices. `face_sources`
   distinguishes fragments of original faces from new internal knots.
5. Start from the C⁰ quotient. Use the existing compatible transverse
   stencil construction along each axis, prescribing **C² for inserted
   knots** and the source wall-first order for every old contact fragment.
   Match metric cycles and support stencils; compose extraction on the right
   to preserve previously established identities. Check control and extraction
   positivity, partition of unity, dimension, local column counts and exact
   recovery. Refuse if any requested order cannot be achieved. This is not
   THB, an assertion of global nestedness, or a mechanism to smooth old C⁰
   contacts. Independent chart directions are not redesigned.

## Separate guarantees

* Geometry: the slot intervals are strictly increasing from zero to one.
  Their products have disjoint interiors and cover each parent. Equal
  tangential grids match on both sides. The partition inherits global
  injectivity and material coverage **conditional on the input's**; the
  structural audit alone is not a proof of either property.
* Regularity: on a child, `det J_child = det J_parent * h0 h1 h2` evaluated
  at the affine preimage, with each interval length positive. Strict closed
  span regularity is inherited; no singularity is introduced or repaired.
* Analysis: the extraction gives a fitted basis. No claim about stiffness,
  conditioning, stress jumps at inherited creases, energy or FEM accuracy.

## Engineering checks

```sh
cargo test --locked --offline --profile iter --test wall_junction
cargo test --locked --offline --profile iter --test mixed_sweep post::lines::
```

Require 50 seeded reentrant grids and their translated, cyclically rotated
and uniformly scaled copies, varying shear, dimensions, design inventory,
width and budget. Also exercise the orthogonal 3/5/7/9-tunnel grid family,
variable rational gauge, competing bands, separated material components,
C⁰ and C¹-only joints, and refusal without mutation on missing seam, invalid
width and inadequate budget. These are **already partitioned** synthetic
inputs, not arbitrary spline Boolean histories.

The lattice oracle checks the incident edge sectors, disjoint preimages,
full parent coverage and each source side's parametric area. Closed-form
polar values for a quadratic shear check every child coefficient. A separate
rational map checks nonconstant weights. Forward/backward differences of
**each active extraction column** must cancel through the prescribed order,
using lengths independently scaled by the child intervals. These tests are
not measurements of convergence or of the performance of this policy.
