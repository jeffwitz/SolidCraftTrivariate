# P3: physical fold allocation (diagnosis and proposed correction)

Kind: Capability. Base: `main` at `9de76df` (code at `4c37dd3`).
Status: **diagnosis complete; correction designed; implementation waits for
the owner decision on preparation-policy versioning** (section 4).

## 1. Reference state

Full generality sweep at `4c37dd3` (24 bodies, release, about 20 min): no
certificate refusal, no arithmetic overflow; six obligations fail, all on
the two convex outline edges of gen20 named below. Release checks at
`4c37dd3`: library `exact::` 31 and `embedded_edge` 16 pass,
`tests/nurbs_fold_edit.rs` 7, `embedded_edge_operations` 13 (1 ignored),
`make check-integration` passes (resumption guide, section 5c).

## 2. Diagnosis of the two gen20 edges

gen20 is the hexagon `[16,0] [52,0] [68,12] [52,24] [16,24] [0,12]` (unit
1 mm, height 8 mm) with one square and two circular through holes. The two
edges are the vertical edges at the **acute vertices** `(68, 12)`
(`gen20-outline-1`/`gen20-outline-2`) and `(0, 12)`
(`gen20-outline-4`/`gen20-outline-5`); interior angle `2 atan(3/4) ≈ 73.7°`.

| Quantity | Vertex (68, 12) | Vertex (0, 12) |
|---|---|---|
| Preparation route | collar over a three-cell source fan | collar over a three-cell source fan |
| Source fan, boundary side of the first cell | `(0,0)`–`(-7/96, 7/128)`: 35/384 ≈ 0.091 mm | `(0,0)`–`(7/96, 7/128)`: 0.091 mm |
| Allocated fold, outer rails (exact) | 35/1536 ≈ 0.0228 mm and 5/2 mm | 35/1536 ≈ 0.0228 mm and 5/2 mm |
| Collar scale on the short rail | 1/4 of the first cell side | 1/4 |
| Straight design face beyond the vertex | 20 mm (to `(52, 24)` / `(16, 0)`) | 20 mm |
| Certified at `unit/64` = 1/64 mm | chamfer (s, s) and the orientation with 2s on the long rail accepted; fillet and chamfer (s, 2s) refused, `SizeExceedsLocalLimit` | chamfer (s, s) and (s, 2s) accepted; fillet and chamfer (2s, s) refused, `SizeExceedsLocalLimit` |

Exact sections: `EDGE_TIMING_CASE=20 cargo test --profile iter --test
edge_generality_sweep print_exact_fold_sections -- --ignored --nocapture`;
source fans: `print_source_fan_at_vertex` with `EDGE_VERTEX=68,12` or
`0,12`.

**Why the fold is small.** The source partition contains sliver cells
along the horizontal line `y = 12`, which ends exactly at both acute
vertices; the circular holes are centred on that line, so it is most
likely a guide line of the planner's arrangement through their centres
(inferred from the cells, not read in the planner code). Near each vertex it produces
sliver cells along that line: each cell meets the outline over only
35/384 ≈ 0.091 mm (`face136`, then `face139`, … at `(68, 12)`; `face1`,
`face3`, … at `(0, 12)`), while extending several millimetres inward.

The fold's outer rails lie on the material-boundary rays `E–R0` and
`E–Rq` of the source fan, and stop at the first planner junction `R0` on
the outline. The collar then takes a fraction of `|E R0|`. **The rule that
produces the small fold is that the allocation is measured on the planner
partition (the first junction on the boundary ray), although `R0` is not a
design vertex: the outline continues straight for 20 mm.** The capacity
limit is the support, not the geometry.

**What limits the treatments.** At this vertex the fillet contacts lie at
`r / tan(θ/2) = 4r/3` from the corner: 0.0208 mm for `r = 1/64`, just
inside the 0.0228 mm rail; the fillet is refused with
`SizeExceedsLocalLimit` (contact, tail-monotonicity or contact-triangle
limits of `nurbs_fold_edit`; the exact sub-reason was not isolated). A
chamfer with 2s = 1/32 mm on the short rail exceeds it. Refusal class (CdC table): **limit of the
prepared support**, not a physical obstacle.

**Physical clearance.** Along both boundary rays the outline is a straight
design face of 20 mm; the nearest other boundary feature is the circular
hole centred at `(43, 12)` or `(25, 12)`, radius 3 mm, about 22 mm from the
vertex. The available room is therefore two to three orders of magnitude
larger than the allocated rail. This is a measured statement for these two
vertices, not yet a certified clearance bound (section 3).

## 3. Proposed correction: extend the fold along straight boundary rays

1. **Clearance along a boundary ray.** For each boundary ray `E–R0` of a
   fan, if `R0` lies strictly inside a straight design face (collinear with
   `E` and with the next boundary vertex `P` of the neighbouring cell `N`
   across the edge `R0–S0`), the ray can be prolonged to `P`. The physical
   clearance used for allocation is `d = |E P|` (repeatable cell by cell up
   to the end of the straight face or an obstacle; a first version stops at
   one neighbour).
2. **Allocation.** The free-collar construction already accepts an
   arbitrary outer chain and certifies the union: the fold cells become
   `[E, A, A+Y, Y]`, `[E, Y, Y+B, B]` with `A = E + λ (P - E)`, `λ = c, c/2,
   ..` (`c` the collar clearance fraction), the source region is the fan
   plus `N`, and `R0` disappears from the straight boundary. `N` and its
   axial column are rebuilt with the fan; its other sides stay exact. `N`
   must not belong to another prepared fan (protected cells refuse the
   extension, which then falls back to the current route).
3. **Trigger.** A geometric, scale-invariant predicate: extend a side when
   its rail is below a fixed fraction (for example 1/4) of the prolonged
   clearance `|E P|`. No coordinate, size or name from gen20.
4. **Proof.** Unchanged template certificate on the union (strict corner
   determinants, exact oriented boundary, simple boundary, area), plus the
   existing parent certificates. The fold scale and the clearance are
   reported per edge.

Expected effect on gen20: rails of about `λ |E P|` with `|E P| ≥ 0.18 mm`
after one neighbour, larger with more; enough for all four operations at
`unit/64`. To be measured.

## 4. Blocking decision: replay of existing operands

`embedded_nurbs_operand_v1` replays by re-running
`prepare_embedded_edges(source_model, preparation)` and comparing the
result with the stored body (`src/embedded_edge_edit/history.rs`). The
`preparation` object has a fixed key set. The earlier collar changes kept
old operands valid because they only changed fans that were refused
before. This correction changes fans that **already prepared**: an operand
stored on such a body before the change would no longer replay identically
and its audit would refuse it.

Options:

- **A. Versioned preparation policy (recommended).** Add an optional key to
  the `preparation` object (for example `"fold_allocation":
  "boundary_clearance_v1"`). Present: new rule. Absent: current rule, so
  every existing operand replays byte-identically. New operands always
  write the key. This is a persistent-format evolution: decision record
  draft in `docs/decisions/2026-12-05-preparation-policy-version.md`,
  owner approval required (AGENTS.md section 3.2).
- **B. Planner-side fix.** Avoid partition junctions on a sharp design face
  close to a sharp vertex in `sketch_quads`. Stored operands keep their
  `source_model`, so replay is unaffected; but the change is outside the
  embedded-edge modules, alters the partition of every new body and does
  not help sources built by other planners.
- **C. Accept the limit.** Document gen20-like vertices as support-limited
  and lower no obligation; P3 stays open.

## 5. Next steps after the decision

With A: implement the extension in `embedded_edge_prepare` and
`embedded_edge_templates/free_collar.rs`; regression on the exact gen20 fan
(fails at `4c37dd3`); variants (other angle, obstacle close to the ray,
poses, homothety); per-edge report of clearance, allocation and certified
sizes; a stored `4c37dd3` operand of an affected body replayed by the new
code; T2, then a fresh full sweep.
