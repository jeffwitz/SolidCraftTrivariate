# Embedded-edge census and local template assessment

Kind: Capability design note, 2026-12-01.
Baseline: `1139d70`. This is the inventory and local geometric assessment for
the owner's embedded-edge CdC, not a completed treatment operator or a claim
of simultaneous whole-body preparation.

## Reproduction and scope

```sh
EMBEDDED_EDGE_CENSUS_MODELS=build/embedded-edge-census/models \
  cargo run --offline --release --example embedded_edge_census -- \
  corpus docs/cad/embedded-edge-census/census.json
python tests/references/embedded_edge_templates.py \
  docs/cad/embedded-edge-census/census.json \
  build/embedded-edge-census/models \
  docs/cad/embedded-edge-census/template-assessment.json
python tests/references/embedded_edge_sequential.py \
  docs/cad/embedded-edge-census/census.json \
  build/embedded-edge-census/models \
  docs/cad/embedded-edge-census/sequential-assessment.json
```

The 80 source models comprise the original 50 seeded multiblock plate sources,
six named plate/polygon/NURBS sources, and the 24 existing direct-record
rectangle, bore and pocket variants. All 80 build and classify. The census uses
the native sharp design-edge classifier and exact rational cell-edge traces;
it counts interior fan cells as well as exterior coface owners. A geometric
partition seam is not counted merely because it is a cell edge.

The Python assessment uses `fractions.Fraction` on stored control points. It
does not call a production template constructor. It checks every bilinear
quadrilateral corner determinant, exact area, the entire oriented boundary
after matching subsegments, and design-vertex incidences. Its fan results are
for planar vertical sections; curved cap/floor templates are not implemented.

## What the actual sources require

The 50 multiblock sources contain 200 sharp vertical design chains, each with
one segment. The distribution is:

| Incident material cells q(e) | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Vertical design edges | 12 | 95 | 74 | 18 | 1 |

Thus 93/200 edges require a fan preparation; a q=1/q=2 implementation would
leave a common source class unfinished. The same sources contain 500 cap
design chains, with 1,392 straight and 1,176 curved segments, all q=1. These
counts describe this fixed capability corpus, not industrial prevalence.

Across all 80 sources there are 216 vertical segments with q>=3: 96 convex
segments (77 q=3, 18 q=4, one q=5) and 120 reentrant q=3 segments. The pocket
floor also contributes 60 reentrant q=3 segments in class F. They require a
later cap/floor construction; a vertical template does not qualify them.

Simultaneous sharp corners in each source section cell are also material:

| Sharp vertical corners per cell | Original 50 | All 80 |
|---|---:|---:|
| None | 1,917 | 2,067 |
| One | 501 | 668 |
| Two adjacent | 0 | 108 |
| Two opposite | 0 | 48 |
| Three | 0 | 0 |
| Four | 0 | 59 |

The original 50 therefore isolate fan preparation without another design
corner in any incident cell. Named rectangular, through-hole and pocket
sources exercise the additional simultaneous-corner obligation.

## T1 and T2 reference templates

For T1, use the CdC notation E=(1,1), P=(0,1), I=(0,0), Q=(1,0),
A=(a,1), B=(1,a), Y=(b,b), Z=(a,b), Z'=(b,a), with 0<a<b<1. The five quads are
`[E,A,Z,Y]`, `[E,Y,Z',B]`, `[A,P,I,Z]`, `[Z',I,Q,B]`, `[Y,Z,I,Z']`.
Their areas are respectively `(1-b)(1+b-2a)/2` twice, `a(2-b)/2` twice,
and `b(b-a)`. They sum exactly to one. All corner determinants are products
of positive factors from `a`, `b`, `b-a`, `1-a`, `1-b`, `a+b`.
A bilinear map has an affine Jacobian determinant, so positivity at its four
corners proves strict positivity throughout the cell.

T1 gives q(E)=2, but also gives q(I)=3. It cannot be applied independently
when I is another sharp design corner. This is a preparation preflight,
not a post-hoc geometric certificate exception.

For T2, use the centered diamond of half-diagonal g, 0<g<1/2, and the four
folded corner pairs. Each of the eight peripheral quads has area
`(1-2g*g)/8`, and the central diamond has area `2g*g`. One peripheral quad's
corner determinants are `(1-g)/4`, `(1-2g)/4`, `g(1-2g)/4`, `g(1-g)/2`.
All four design corners have q=2. The unsplit core requires N2 subfaces;
splitting the core into four quads gives whole-face conformity, with the
same five intended logical parents. The independent script checks 50
distinct rational instances of each reference template.

These are reference-map results. Mapping only their vertices through a
non-affine source map does not preserve that source parameterization.
Physical coverage and exact boundary traces must be certified after any
generalization to curved cells.

## Two-quad diagonal rotations are insufficient here

For adjacent fan quads `[E,Ri,Si,Rj]` and `[E,Rj,Sj,Rk]`, replacing diagonal
`E--Rj` by either `Ri--Sj` or `Si--Rk` removes one incidence at E without
changing the outer hexagon. The reference enumerates both choices recursively,
accepting only strictly convex output quads with the same boundary, area and
incidences at all other design corners.

Only 3/93 fans in the original 50 reduce to q=2. The remaining 90 have no
strictly convex flip sequence; 120/120 reentrant fans also fail this test.
The failing determinants can be strictly negative, rather than merely zero.
This is a failed candidate preparation route, not a blocker for the collar
construction below.

## A rational local collar, including reentrant fans

Translate E to the origin and orient an open, non-overlapping fan as
`Qi=[E,Ri,Si,R(i+1)]`, i=0..q-1. Every source quad must be strictly convex.
Its diagonal E--Si divides it into two positive triangles. The construction
uses the ordered rays `R0,S0,R1,S1,...,S(q-1),Rq`.

1. Select an existing interior ray v for which all four quantities are
   strictly positive: `cross(R0,v)`, `cross(v,Rq)`, `cross(S0,v)` and
   `cross(v,Slast)`. The reference chooses the middle of the feasible rays
   in this geometric fan order. This is deterministic and uses no world
   coordinate or fixture identifier. If there is no such existing ray,
   refuse this template. Existence of an arbitrary geometric dividing ray
   does not establish existence of an already represented ray.
2. Set `D=cross(S0,v)+cross(R0,S0)`,
   `k=1+ceil(cross(R0,v)/D)`. Symmetrically, set
   `D'=cross(Slast,Rq)+cross(v,Slast)`,
   `k'=1+ceil(cross(v,Rq)/D')`. Both denominators and both factors are positive.
3. Before scaling, set `A=R0`, `Z=k*S0`, `Y=v`, `Z'=k'*Slast`, `B=Rq`.
   The prospective inner boundary is the polygonal line `A-Z-Y-Z'-B`.
   It intersects each ordered fan ray at one positive parameter t_i.
4. Scale every point of this inner boundary about E by
   `lambda=1/(2*ceil(max(t_i)))`. Every intersection now lies strictly inside
   its source ray, at parameter at most 1/2. This is a preparation clearance
   choice computed from the source; it is not an edit-radius bound.
5. These intersections define an initial placement for A_i and B_i. Keep
   A, Z, Y, Z', B and all source vertices fixed. Relocate only the other
   internal junctions to dyadic parameters on the same inner segments.
   Try levels 1 through 64, retain their strict order, and accept a candidate
   only after the complete exact template certificate succeeds. The minimum
   dyadic level that succeeds is the deterministic allocation choice.
6. Emit the two folded quads `[E,A,Z,Y]`, `[E,Y,Z',B]` and, for
   each source quad, residuals `[A_i,R_i,S_i,B_i]` and
   `[B_i,S_i,R(i+1),A(i+1)]`. There are 2q+2 quads, with q(E)=2.

### Why the local partition is exact and strict

For the first folded quad, three corner determinants are positive multiples
of `cross(R0,v)`, `cross(R0,S0)` and `cross(S0,v)`. The fourth, at Z, equals
`k*D-cross(R0,v)>=D>0` before the common scale. The second folded quad has the
symmetric proof. They lie on opposite sides of E--Y, so do not overlap.

All geometric corners Z, Y and Z' lie on represented fan rays. Before dyadic
placement, the inner boundary is straight inside each source half-triangle.
Cutting its two radial sides strictly inside leaves a convex residual quad.
This establishes a strict initial placement; sufficiently close dyadic
placements exist by continuity. The bounded search still refuses if it cannot
find one within its declared budget.

After relocation, a residual can cross an old internal cell boundary. The
final certificate therefore proves coverage for the entire fan, not for each
old half-triangle separately. Every output quad is strictly convex and
positively oriented. Their complete oriented boundary sum equals the simple
source boundary of degree one, with all subsegments checked exactly. Hence
the sum of their interior winding numbers is one inside the source and zero
outside: positive quads cannot leave gaps or create overlaps. Exact area is
checked independently as an additional witness. Moved residuals carry a
conservative source-owner envelope of the whole fan; this is construction
provenance. The body assembler still verifies physical exterior-face lineage.

The outer source boundary is unchanged; only A and B introduce boundary
points, on the two design sides. The internal boundary has partial interfaces
where residual quads meet a larger folded face. N2 subface correspondence is
therefore required. Treating those faces as unmatched whole faces would be
an implementation error. The extracted cells and new internal trace nodes
must not automatically become extra persistent logical parents.

An arbitrary Y would invalidate the stated 2q+2 topology: a kink inside a
source half-triangle leaves a pentagonal residual. The prototype's first exact
area check detected this error. The existing-ray predicate above prevents it.

### Observed local results and remaining simultaneous constraint

The strict collar passes 93/93 fans in the original 50 and 216/216 vertical
q>=3 segments over all 80 sources, including all 120 reentrant segments.
Every accepted local result passes exact determinant, coverage, boundary and
q(E)=2 checks. This is evidence for implementing the reusable local template.

Splitting each source quad at E--Si increases the incidence at Si by one.
No Si is another sharp design corner in the original 50. In the named
two-holes-and-pocket variants, 72 local fan preparations alter another sharp
corner: 96 local incidences change from one to two across those preparations.
The other corner can also have cells outside this fan. These local results
must therefore not be composed blindly. A whole-section planner must compute
the resulting global q at every affected design edge, handle shared cells
once, and combine compatible T1/T2/fan templates or refuse atomically.

## Sequential preparation resolves the observed corner interactions

The independent section experiment processes the **original** sharp design
vertices once, retaining each prepared pair immediately. A T1 folded pair
contains no other original source vertex. A collar pair also excludes every
other original fan-boundary vertex because its intersections lie strictly
inside the source rays. A later original design vertex therefore belongs only
to residual cells, never to an earlier prepared pair. Its possibly increased
valence is handled at that later step.

The reference implementation applies the following finite template choices:

- q=1: apply T1 in the source quad, with a=1/3 and b=2/3;
- q=2 and both cells contain no other original design vertex: retain this
  already isolated pair;
- otherwise q>=2: apply the exact collar and retain its two folded cells.

For T1 on a physical convex bilinear quad, map the five reference quads'
vertices through the bilinear source map and connect their vertices by straight
edges. The resulting material partition is checked afresh. It need not retain
the old interior parameter map, but it does retain the physical outer boundary.

The script groups source cells by exact extrusion interval, runs the complete
preparation in forward and reverse original-vertex order, and checks at each
step that no retained pair is consumed or modified. Finally it checks q=2 at
every original design vertex, strict convexity of every resulting quad, exact
area, and the complete original boundary with N2 subsegments normalized.
It operates on the bilinear section-cell subset containing the V fans. Curved
section cells outside that subset remain unchanged; reported cell counts in
this diagnostic refer to the bilinear subset, not the complete source body.

All 91 sections containing vertical design edges pass in both orders:
**182/182 preparations, 1,076 original-vertex treatments**. There are 79 such
sources; the outer NURBS circle has no class-V edge. The original 50 contribute
200 vertices in each order. The largest intermediate q is 6, covered by the
same geometric collar predicate. The simultaneous adjacent/opposite/four-corner
patterns in the named sources therefore have an exact planar preparation
witness; they are not a demonstrated global blocker.

This establishes geometric preparation for the tested sections. It does not
yet establish a native NURBS body with correct semantic subfaces, a public edge
edit, or a proof that every possible fan admits an existing dividing ray.
Those remain explicit integration/admission obligations. T2 remains a useful
compact alternative for four-corner cells, rather than a prerequisite for
the successful sequential geometric construction.

## Finite exact storage: integer factors and dyadic junctions

The first native run exposed a storage limit absent from the unbounded
Fraction reference. On generated source `multiblock-02`, the direct rational
choices `k=1+C/D` and `lambda=1/(2*max(t))` produced a primitive cell with
minimal common homogeneous weight `276657612859700308032`. A coordinate
equal to 5 already required integer coefficient `1383288064298501540160`.
The native stack identifies `prism::Cell::block` before parent fusion. This
is a valid geometric template whose exact encoding exceeds the i64 contract;
relaxing the geometric certificate or storage bound would not fix it.

The current construction chooses integer upper factors with exact rational
`ceil`, as written above. It retains `kD-C>=D>0` and
`lambda*t_i<=1/2` while avoiding unnecessary denominator products. This
changes an internal preparation allocation, not the physical material or
an edit-radius contract. It is not a geometric approximation, introduces no
tolerance and does not guarantee that every rational input will fit i64.
The final stored-cell bound remains enforced.

Integer factors alone admitted 41/50 generated native sources. On source05,
two exact internal ray intersections still required minimal common weight
`7165003431962682638080`, before fusion. The failed controls and the 41/50
report are retained under `docs/cad/embedded-edge-preparation/`; this gate
remains recorded as failed.

The final dyadic placement avoids those independent intersection
denominators. It changes no material boundary, folded-pair vertex or source
vertex. It is an exact internal allocation, rather than a fitted boundary or
a relaxed geometric tolerance. The native source05 regression then passes
with maximum stored weight `6442450944` and coefficient magnitude
`496068722688`, including strict certificates, the temporary view and the
independent volume check.

The independent local and sequential scripts are rerun for the final
allocation. They retain exact coverage, strict convexity and protected-pair
checks on all 216 local fans and 182 complete sections; at most 9 dyadic bits
are needed in this corpus. Full native qualification is reported separately.
A distinct temporary knot-insertion overflow in the earlier compatibility
view was corrected by restricting exact source spans and encoding each derived
cell separately, without changing persistent parents.

## Integration obligations

Implement the local template only after this design review. Preserve design
lineage and exact N2 parameter domains, and form persistent NURBS parents
with the intended C0 knot through each sharp edge. Certify the stored result
again after assembly. Preparation, sharp/chamfer/fillet editing, replay and
certification are separate obligations. The present census does not prove a
metric edit, a radius range, repeated edits, cap/floor completion, or an IGA
continuity result.
