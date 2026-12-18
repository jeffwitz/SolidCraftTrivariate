# Wall junctions before U-spline extraction

**Capability · opt-in.** Automate a choice on an **existing fitted volume
complex**. Do not prescribe a partition for one pair of cuts. The output is
an incidence plan and an actual [restricted cubic U-spline](post-uspline.md)
net, not a new CAD solid. There is no Boolean intersection search, meshing
from a bare shell, new collar geometry, solver, host action or file format.

## Inputs and contract

`section_patches::mixed_sweep::post::wall_junction::from_complex(blocks,
design_faces, cell_budget)` takes native `BracketBlock`s and the standard
`(BlockSide, String)` design inventory. It runs `audit_complex` directly,
not a recipe audit. Every distinct design identity is a protected wall;
repeated identities are the same family, not necessarily one connected
region. `wall_names` resolves the plan's indices. There is no limit of two
families or intersections. No feature names have special meaning. The caller
must supply provenance at the intended granularity: one common feature ID
for all cuts cannot reveal their separate boundaries.

* Native adapter: regular whole-face tensor cells, each degree 1–3, positive
  weights and aligned charts (upper to lower on a common axis, no trace swap
  or reversal). Elevate homogeneous controls to cubic by the shared exact
  operators. Require identical homogeneous traces, not just matching images.
  Each output element retains its input block index. Refuse an over-budget
  input, bad incidence or shell, incomplete/duplicate design data, unsupported
  orientation, nonregular or unproved charts, or conflicting gauges.
* Alternatively, on an existing prepared mixed `post::Mesh` (including
  triangular prism tips), use `exterior_sides()` and `extract_wall_first`.
  Assign **every** exposed working side a family `Some(id)` or explicitly
  unprotected `None`. Never invent identity by spatial proximity. IDs are
  scoped to this working partition. This path inherits the mesh builder's
  admission and singularity declarations; it is not the native box adapter.
* Exact on quantized inputs. No geometric matching tolerance, sampling or
  approximation. Errors return no partial plan or net and leave inputs
  unchanged. The default `Mesh::extract` retains the axis-first policy.

## Algorithm and interpretation

1. Identify Bernstein sites across existing material contacts only. Mark
   each boundary vertex by the **set** of protected identities touching it.
   Match complete cubic shell edges by the four topological sites, up to
   reversal. Refuse missing or multiple mates and collapsed topological
   edges. A pair meeting at a point alone does not create an edge.
2. Follow actual edges between different protected walls. Stop at a change
   of identity, a non-two-valent node or a multi-wall vertex. Walk remaining
   cycles once. Each `Rail.spans` contains ordered cubic row indices in the
   returned `Spline`, reversible for traversal, not persistent host IDs.
   These are boundaries of provenance regions, not necessarily sharp creases.
3. For each vertex with at least two identities, collect **all** its incident
   material cells. Union stars sharing a cell transitively. `Zone.walls` is
   the union of identities; `peak` counts the largest simultaneous meeting
   at one vertex. Two remote occurrences of the same pair need not merge.
   The zones are candidate local reconstruction domains, not yet independent
   refinement or solver subdomains.
4. Rank internal faces by maximum number of protected identities at one
   corner, then number of protected corners, both descending. Break ties by
   local axis and stable input order. Try higher priorities first, keeping a
   separate interval metric per axis. The same regular star, perpendicular
   reservation, homogeneous derivative and cycle checks as `Mesh::extract`
   still apply. Ineligible joins stay C⁰. Extraction must still pass positive
   weights, partition of unity, dimension and exact geometry recovery.
   With no protected sides the ordering is the original one.

This is a local greedy policy. It can trade one smooth contact for another;
it does not maximize smoothness or guarantee globally C¹ displacements.
The zone grouping diagnoses shared neighborhoods; **face incidence**, not
zone size or a stress prediction, controls the order. The new operator does
not change the material domain, certify global injectivity, improve a bad
Jacobian, or qualify stiffness, quadrature or stress jumps. In particular a
multi-wall star can be precisely where the current extraction refuses C¹.

## Tests

```sh
cargo test --locked --offline --profile iter --test wall_junction
cargo test --locked --offline --profile iter --test mixed_sweep post::wall_junction_mixed_prism_replay
cargo test --locked --offline --profile iter --test mixed_sweep post::post_replay
```

Require 50 seeded material grids with intersecting rectangular tunnels,
variable dimensions, IDs and quadratic shear, plus cyclic axis permutation,
translation and uniform scale copies. They start as occupied cells, not as
unprocessed cut histories. A lattice oracle independently assembles expected
edge pairs, cell adjacency, priorities, connected zones and degree-raised
controls. Also check separate repeated openings, a four-way meeting without
diagonal rails, an actual priority trade, incompatible derivatives, invalid
inputs and preservation on refusal. On the plain and rounded mixed sweep
and their transformed copies, use **synthetic** side groups to audit prism
handling, column jets and geometry reproduction, not CAD identity recovery.

## Boundary of automation

An upstream builder must still carry design identity through splits and
Boolean intersections, including the side ownership of the mixed archive.
The optional [rail layers](rail-layers.md) operator now consumes the rails
on aligned regular native cells, resolves overlapping requests, restricts
the geometry and checks extraction. Changing the direction of parent charts
or filling from a shell still requires a different geometric operator. An
unresolved group must be reported, not silently connected across a void.
Only after those steps should a frozen mechanical comparison evaluate the
choice against the fitted and immersed baselines.
