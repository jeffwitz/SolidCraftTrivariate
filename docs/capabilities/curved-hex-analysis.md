# Curved hexahedral analysis — active research contract

**Status.** The [claim inventory](../results/curved-hex-inventory.md) is
implemented offline for two checked companions. **No new mesher, solver,
production tolerance, CAD format, or default.** The following gates govern
future capabilities. Start with **H0** below. Read [STATUS](../STATUS.md)
first. Do not start by implementing a global U-spline basis or by editing
native parents. Keep the immersed control available. Offset enrichment is
paused for this workstream, not rejected by this experiment.

## What the builder may change

Input: an audited block complex, material incidences, oriented parent windows,
design regions and their lineage. A mechanical request additionally supplies
material regions, loads, supports, contacts and a target size/metric and
budget. No selection by recipe, entity name, measured stresses from another
method, model dimensions or stored fixture indices. The claim replay pins
its inputs for reproducibility only. It is not a production admission test.

* **Domain.** [Persistent parents](native-nurbs-volumes.md) and their native
  edit histories remain authoritative (D6). Work on a disposable analysis
  copy. Preserve the *entire* material/void boundary, including bores, lips,
  caps and rounds. Preserve oriented design regions and their inverse links
  after every split. Extract and restrict rational geometry exactly on the
  quantized data when possible. A new physical approximation needs a bound
  against its declared target within `APPROX`, with existing approximation
  budgets accounted for; no cumulative tolerance by repetition. Never infer
  fidelity from volume, STEP tessellation or coincident sample points.
* **Interior.** Distinguish disposable separators from protected interfaces
  (material change, contact, independent bodies, internal loads). Do not fuse
  across the latter. An offset used solely as a guide need not approximate
  a constant distance to `APPROX`. Clip competing fronts before collision;
  morph only with compatible topology and explicit correspondence. Otherwise
  insert a transition or stop. Every resulting **field map** must still pass
  the map gate. FFF bead spacing is a separate metric contract.
* **Certification.** Record geometric validity (coverage, orientation,
  injectivity, boundary closure, no overlap), map regularity and analysis
  admissibility separately. Check oriented internal trace equality over the
  whole face, exterior fidelity and material coverage after any cavity edit.
  A changed interior requires a fresh proof; a positive determinant alone
  cannot prove global coverage. For this strict hex route require positive
  weights and det J > 0 on each closed span. Preserve the original locus and
  order/bound for singular inputs and route them to reconstruction or an
  independently qualified method. D4 singular cases remain legal elsewhere.
* **Quality.** Bound the condition of the Jacobian on the unit analysis cell,
  distinguish skew from aspect ratio and account for intended anisotropy.
  Record size, change of scale, neighbouring graduation and quality against
  the requested physical metric. The inventory caps 20/50/100 are **not**
  acceptance thresholds. Missing proof → indeterminate; invalid input or
  exhausted budget → explicit refusal. Never silently change the CAD, field,
  body status, boundary conditions, resolution target or prior valid mesh.

## Implementation order and exit conditions

Each row is separate engineering work, one capability per branch, with a
scoped active spec, ≥50 seeded admitted cases by default, transformed copies,
near misses with atomic refusals, independent oracles and integration tests.
Keep arithmetic in the shared exact module. Quantitative comparisons are
separate claims with a committed freeze and reserved cases. Stop per AGENTS §7.

### H0 — coordinated split planner on regular components

1. Consume the certified temporary span view. Use `(parent, exact bounds)`
   plus oriented declared incidences, **not** JSONL line numbers or floating
   nearest-neighbour searches. If `source.domain != bounds`, restrict to the
   child before using a corner obstruction or a singular locus. Recover
   flips as well as swaps from the input. The [ledger](../../scripts/experiments/curved_hex_inventory/README.md)
   is a debugging oracle for the known case, not an API.
2. Retain **all** proven split options per map, not just the first reported
   plan. For an interface normal to axis k, the other two counts must agree
   after orientation; verify actual knot positions and rational restrictions
   too. Impose shared constraints on every face in a connected component.
   For a regular, whole-face dyadic subproblem, equality classes of tangential
   axis variables plus finite allowed triples per cell give a finite constraint
   problem. Prune unsupported values; search remaining choices deterministically
   within budget. A local fix can invalidate an adjacent certificate. Recheck
   all affected cells, including after any propagated split. Global cost counts
   children, not just modified parents. Return conflicts with reasons; exhaustion
   is not a proof of impossibility.
3. On unresolved neighbours expose the missing traces and keep the frontier
   open, not a fictional free surface. Report components and obligations.
   Validate on small generated regular grids against exhaustive enumeration,
   including swaps, flips, incompatible cycles and exhausted budgets. Then
   replay both companions; do not assume all 253 initial conflicts can be
   resolved. Do not call a partial component a whole mesh.
4. Independent mechanical prerequisite on simple conforming cubes/beams:
   verify element extraction, affine patch tests and rank before H4. Reuse
   the existing solver where admissible; no new job format.

### H1–H3 — replace bad maps, not just bad sampled values

* **H1, regular triangular extrusion.** Start from the [prism fan](triangular-edge.md).
  Join the three edge midpoints to an interior barycentre in the reference
  triangle; extrude the three quadrilaterals. Compose bilinear embeddings
  with the rational prism, track any degree increase, prove shared nets,
  orientation and coverage, and reconcile every new face split. This is not
  a remedy for a singular source: `det J(F∘G)=det JF(G) det JG`.
* **H2, cavity replacement.** For a singular rail or scale-independent skew,
  try a different separator or regular layer topology. See [oblique turn](c1-turn-cavity.md).
  For speed imbalance try parameter redistribution first. Reprove the entire
  changed star including neighbouring caps. For inconclusive cases tighten
  enclosures with proof subdivision *without* billing proof leaves as elements.
  Never equate one face-connected group to a mandatory single reconstruction.
* **H3, geometry ladder.** Extruded round/bevel, circular/elliptical hole,
  spline opening, intersecting removals, finally both archived companions.
  Exercise multiple openings, changes of sweep direction and incompatible
  front events. Preserve the final opening bevel; a volume check alone misses
  small edits. No general all-hex claim from one crossing.

### H4–H6 — approximation and mechanical validation

* **H4.** Start with a conforming C⁰ trace space. Separate geometry extraction
  from field extraction and rational normalization. A polynomial Q2 pulled
  through a rational cubic map need not span physical coordinates. Require
  partition of unity, rank, translation/infinitesimal rotation, constant strain,
  interface consistency, finite integrals, quadrature sensitivity and system
  equilibrium. Use compatible rational degrees or prove reproduction separately.
  Verify non-constant bending and h-convergence: affine tests alone do not
  guarantee useful modes. Monitor raw traction jumps on bonded faces; stress
  need not be continuous across material jumps. No field continuity across
  open contacts by default. Check host agreement before a host solve.
* **H5.** Compare like loads on the same design. P = 1 MPa on the horizontal
  top with base fixed ([P reference](../results/opening-bevel-fit.md)); U =
  prescribed uniform normal displacement, tangential slip and base fixed
  ([U control](../results/native-offset-thb.md)). Never rank one against the
  other. Resolve BC-change edges independently of CAD creases; the plateau
  is not explained by this inventory. Freeze mesh/DOF and end-to-end time
  budgets separately. Include at least two FEM levels, immersed THB, energy,
  reactions, fixed physical profile windows, tensor and traction jumps,
  h-ladders, assembly, solve, memory and meshing cost. Keep failed gates.
* **H6.** Only after H4–H5, introduce [selective smoothing](post-uspline.md)
  on compatible stars. Compare at fixed geometry and mesh first. Check
  `J_A^{-T} ∇N_A = J_B^{-T} ∇N_B` where physical C¹ is claimed. Preserve
  admissible creases and sufficient local modes. Bézier extraction alone
  implies neither a U-spline basis nor physical C¹.

**Owner input:** none needed for the offline H0 prototype. Agree a production
metric, budgets and policy for unresolved regions before any default change.

## Medial initialization checkpoint

The [disposable voxel screen](../results/voxel-medial-screen.md) failed its
localization gate. **Do not insert M1–M3 ahead of H0** on this evidence.
The approximate skeleton is not a protected interface or a refinement mask.
Use spacing in the slice for bead paths; a 3D distance serves another purpose.
If a future independent construction is authorized:

* A candidate is a distinct constrained minimum on the material boundary,
  including edge and vertex possibilities. A stationary normal alone need
  not be a minimum. Permit two contacts on one feature and true wedge
  bisectors between adjacent faces. Preserve native provenance through any
  coarsening. Do not equate every region switch with a skeleton.
* `d1/(d1+d2)` is a pair-specific initializer. At a positive-radius triple
  event its pairwise value exists but the chosen pair and gradient need not
  be unique. A harmonic replacement needs side conditions. The maximum
  principle bounds the range, not strict monotonicity on all rays, a nonzero
  gradient or a positive volume Jacobian. Certify the resulting map.
* Thick cores may need no sheet (prefer a single regular block on a cube).
  Keep topological events separate from display/sizing pruning. Dispersion
  between individual planar section distances reflects obliquity too; only
  comparable axis-combined estimates form a discretization diagnostic,
  never an error bound. See the [deferred layout gates](../results/voxel-medial-screen-protocol.md#later-m3-decision-not-measured-here).

## Construction checkpoint: 2D annular fronts

[Three actual plane layouts](../results/section-ogrid.md) test a different
question from the voxel screen. Overall gate failed, front mouth alone passed;
no full 3D extension. Keep the unchanged native rim as a domain constraint,
not an unconditional requirement to transport every unfavorable parameter
speed to an analysis element. The next local design, if separately authorized,
must bound speed, certify preserved traces on neighbouring faces and account
for first-layer depth. No general exact spline offset, valid 3D cell or
solver promotion follows from planar positive orientation.

## H0 assignment checkpoint

[Two bounded optimizations](../results/hex-coordination.md) establish the cost
of coordinating the **proven subset**, not delivery of H0 or a component mesh.
No fully compatible assignment in these menus. Keep all unresolved neighbours
explicit. The next capability should isolate a protected cavity and support
local changes of count with trace-preserving transition templates. Check
whole rational restrictions, size, propagation and refusal before applying
to the crossing. Do not silently relax the cap, presume every mismatched pair
needs a local repair, or turn the cheapest incumbent into a solver mesh.
