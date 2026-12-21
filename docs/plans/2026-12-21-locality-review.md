# Review board: plan the complete solid, keep unrelated cuts local

**Capability · planning draft for owner review**, based on `a2f08a99`.
Not an approved contract, frozen protocol, coverage result or change of route.

## First decision: can one floor move without cutting the other pocket?

Start from [U1](../capabilities/canonical-sweeps.md) and
[U2a](../capabilities/local-cavity.md). U2a protects the outside of **one**
convex core. It does not yet solve the following problem.

* **Input:** one complete straight extrusion with separated top pockets.
  Begin with rational contours admitting a certified local annulus and
  bottom fill. Derive disjoint supports and their joins from the design;
  the caller supplies neither boxes nor connectivity. Admit by predicates,
  not by the number or names of pockets. Keep a separate through-cut case.
* **Discriminating example:** A and B have ample wall and bottom clearance
  but almost equal floor heights. Change A from above B to level with B
  to below B, then reverse. There is no physical sheet of material of
  thickness `abs(zA-zB)` between disjoint footprints. A global list of
  heights would introduce one artificial interval when the levels differ.
  This is a proposed test, not a result of running the crossing constructor.
* **Pass on the admitted examples:** use one native volume and exact traces.
  Before the edit identify A's support and freeze its outer join. No new
  station outside it. Compare B and the exterior by parent identity, knots,
  controls, oriented incidences and boundary owners, not counts. Keep fine
  connectivity too. Reopen, verify the STEP boundary, reverse the edit and
  compare the original revision. Refusing every edit is not a pass.
* **Separate control:** a real narrow ligament or a floor close to the base
  is a different problem. Preserve it exactly or refuse with the failing
  condition. Include touching footprints, broken joins and stale identities
  as near misses. Refusals must leave the previous revision byte-identical.
* **Evidence before acceptance:** specify the class first. Use at least 50
  seeded admitted designs plus named cases, rotations, translations and
  uniform scales. Check coverage, lack of overlap and shell independently
  of orientation and closed-span `det J > 0`, `κ₂(J) ≤ 50`. Check analytic
  removed volume and first moments on simple profiles and surface ownership
  on all cases. For the fitted field, independently check trace constraints,
  an affine displacement and reactions on each floor. A geometry pass says
  nothing by itself about field admissibility, factor reuse or peak stresses.

## Construction queue (one capability per branch)

1. **Local joins from day one.** Try [exact partial interfaces](../rtd/reference/exact-interfaces.rst)
   where trace maps agree. A common proof grid need not become permanent
   topology. If a conforming all-quad transition is necessary, specify its
   whole boundary: `4Q = 2E_interior + E_boundary`. A single 1:2 patch
   with both lateral sides unsplit has five boundary segments, hence cannot
   be tiled this way. Pair transitions or allow a neighbouring split. A
   1:3 boundary has even parity, not a regularity proof.
2. **Broaden the section:** from disjoint supports to interacting collars,
   turns, holes and distinct depths. Add a transition only for a documented
   obstruction. Keep [orthogonal event boxes](../capabilities/orthogonal-crossings.md)
   as a bounded exact case and comparison, not the general partition policy.
3. **Crossings then treatments:** carry only active changes of wall order
   and floor incidence across the common direction. Reserve treatment space
   at initial planning. Qualify multi-edge corners separately. Reuse the
   rational-graph (`f042f71e`) and first-hit (`3191b2da`) branch tests after
   review; neither is in this base. Keep oblique regressions, defer wider
   clipping. No silent dispatch or retirement of existing paths.

## Separate question: how much of a population does this cover?

| Set | Permitted use |
|---|---|
| Published replay | Non-regression. At this snapshot 187 expected constructions and 68 intentional refusals. The [runner](../../tests/references/replay_geometry_recipes.py) keeps separately named duplicates and calls the existing CLI. Not a denominator for the common compiler. |
| Development | Seeded variation, close events with and without a physical ligament, transformations and refusal diagnostics. Use this histogram to choose the next mechanism. |
| Sealed | Unseen design lineages, held-out parameter regimes and authorised real designs with reconstructible definitions. Keep edits, transforms and near-duplicates together. Do not tune on this set. Once inspected, retire it from future blind evaluation. |

**Claim, only after a separate committed freeze.** Define the target population,
input contract, route, revision, strata, weights, resource limits, independent
oracles, gates and reporting before measurement. Score per distinct valid
source design: **complete certified Rust revisions passing the independent
material check / all valid target designs**. Valid but unsupported inputs,
proof exhaustion and storage failures stay in the denominator. Set a separate
end-to-end gate for a qualified field on that same revision; never count a
geometry-only pass as a solve. Preserve
invalid controls separately; any false acceptance fails the safety gate.
B-rep-only inputs cannot attest to compilation from a design history.

Record the first failing stage and cause: input/representation, unsupported
incidence, correspondence, material, map bound violated vs inconclusive,
storage or budget. Track STEP/reopen, edit and fitted-solve outcomes separately.
Keep parents, spans, field unknowns, bounds on `κ₂`, changed supports and
time distinct. For edits record the remote parents touched, changed fine
incidences, reassembled contributions and verified reuse separately. Geometry locality does not imply incremental execution.
An explicit immersed study is not a native compilation success.

Follow [U0](../decisions/2026-12-20-single-compiled-volume.md),
[U0-E](../decisions/2026-12-21-deform-before-repartition.md) and
[U0-R](../decisions/2026-12-21-rust-production.md). No coverage campaign here.
The independent local FEM reference and protected-radius study remain separate.

## Discussion: use a mixed transition before assuming a universal filler

These are analytic examples on reference cells, not kernel capabilities,
benchmarks, a new storage model or approval to replace a route. The
[protected insert](../capabilities/prism-insert.md) and [mixed macro-chart](../capabilities/mixed-c1-chart.md)
are precedents, not a mesher for arbitrary cavities. In the [C5 comparison](../results/mixed-bezier.md)
the tetrahedra restrict a known prism map; the test does not qualify local
stress or establish a condition bound of 50 for the tetrahedral variant.

### A one-to-many join in a straight extrusion

Keep the left, upper and lower edges of a unit square whole. Split only
the right edge at `a,b` with `0 ≤ a < b ≤ 1`. Extrude by the unit interval
`w`. Use one hex H on the unit cube and at most two prisms on the unit
right triangle `r,s ≥ 0`, `r+s ≤ 1` times the interval:

```text
h(u) = 1-u+u(b-a)
H(u,v,w) = (u, a u + v h(u), w)
L(r,s,w) = (r+s, a s, w)            omit if a = 0
U(r,s,w) = (r+s, 1-(1-b)r, w)        omit if b = 1
```

At fixed `x,w`, the y intervals are `[0,ax]`, `[ax,1-(1-b)x]` and
`[1-(1-b)x,1]`. They tile the fibre with disjoint interiors. Each map is
injective and its determinant is respectively `a`, `h(u) ≥ b-a`, `1-b`
(in L,H,U order). Never include a zero-width prism. The shared maps agree
identically: `L(0,u,w)=H(u,0,w)` and `U(u,0,w)=H(u,1,w)` for present
neighbours. Both tensor Q2 and triangular P2 times axial P2 give the same
full biquadratic trace on each of these **rectangular** joins. This is not
a solve, or a claim about continuity at other interfaces.

With `m=max(a,1-b)`, bounding `κ₂²` by `||J||_F² ||J⁻¹||_F²` gives
`(3+m²)(2+(1+m²)/(b-a)²)` for H and `(3+d²)(2+2/d²)` for a prism of
positive width `d=a` or `1-b`. For `(a,b)=(0,1/2)` the largest squared
bound is `65/2`; for `(1/3,2/3)` it is `560/9`. Both are below `8²`.
The two **end caps** inherit the split. This is not an insert into six
frozen unsplit faces. A physical map, even an affine stretch, needs its own
quality proof, as do the end joins and the uncut neighbours.

### Why quality cannot follow from a watertight boundary alone

On the standard right tetrahedron take the polynomial map
`F(u,v,w)=(u,v,w+cuv(1-u-v-w))` with `c=99/25`. Three faces retain the
identity; the fourth is cubic. At fixed `u,v`, the last component increases
strictly: `det J=1-cuv ≥ 1/100` since `uv ≤ 1/4`. Thus this gives a valid
injective curved solid. At `(1/2,1/2,0)`, however, `||J e_w||=1/100` and
`||J e_u|| ≥ 1`, so `κ₂ ≥ 100`. Even the two prescribed incident traces
fix these derivatives via the tangent vectors `e_u` and `e_u-e_w`.

The acute physical dihedral angle there is an obstruction even to local
subdivision **with this exact boundary and these reference shapes**. Normals
up to sign are `(99/100,99/100,1)` and `(1,1,1)`, giving `sin² θ=1/44403`.
In a unit cube, right unit prism or standard right tetrahedron every edge
has `sin θ_ref ≥ 1/√2`. On a regular edge, the normals transform by `J⁻ᵀ`.
For `A=J⁻ᵀ`,
`dist(Ax,span(Ay)) ≥ σ_min(A) dist(x,span(y))`, while
`||Ax|| ≤ σ_max(A)||x||`. Hence `sin θ ≥ sin θ_ref / κ₂(J)`. A bound of 50 therefore requires
`sin² θ ≥ 1/5000` for each incident cell. There is an open edge interval
where the material wedge is narrower. At a non-vertex point of that interval
in a finite fitted partition, incident wedges must fit **inside** it. They
cannot. This rules out a universal bounded-distortion guarantee, not a
regular tetrahedral representation or a different admitted geometry.

**Suggested experiment:** compare a structured fill and a mixed insert on
the same protected cavity boundary. Then test a real *layout* refusal with
known material and certified boundary traces. Separate a missing template
from unresolved intersection, poor intrinsic angle, storage overflow and
inconclusive proof. Keep the candidate in memory until a persistence decision;
never maintain a second mechanical solid. Require an actual material and
trace check, an edit and its reversal, and a separate fitted field test.
