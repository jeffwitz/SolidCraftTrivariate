# Host presentation size and projection budget

Kind: Capability (host integration). Found by the SolidCraft acceptance of
the P3 kernel on 2026-12-05 (package and CLI built from `da8cf7a`,
SolidCraft 0.52.0, default 30 s guest ceiling).

## Observation

The desktop workflow (`scripts/check_solidcraft_embedded_edges.py`, generic
`--recipe/--plan` mode) passes on the rectangular plate and on the L profile
`gen03` (reentrant and convex vertices, replacement through a contact,
undo/redo of every edit, save and reopen, atomic refusal, continuation;
volumes equal the closed forms within 0.005 mm³). On `gen20` the first
call, Build Recipe, is refused by the host: `plugin limit exceeded: file
write size`. SolidCraft limits one plugin file write (and command payloads)
to 1 MiB.

Sizes over the generality corpus (kernel CLI at `da8cf7a`):

| Bodies | Source STEP (`build-recipe`) | Prepared operand + host STEP (first treatment) |
|---|---|---|
| gen00-gen05, gen08, gen09 (1-5 blocks) | 13-42 KiB | 54-317 KiB |
| gen07, gen12, gen14-gen17 (48-135 blocks) | 265-737 KiB | 473-937 KiB |
| gen18, gen22, gen23 | 936-1003 KiB | 1224-1346 KiB (over) |
| gen13, gen19, gen20, gen21 | 1024-1177 KiB (over) | over |
| gen06, gen10, gen11, gen13 | | host STEP refused: temporary conforming view budget (4096 cells) |

Ten of 24 bodies cannot be used in SolidCraft today; the planner corner
supports increase the block count of the bodies they serve (gen20: 205
blocks), so P3 makes this limit reachable on usual parts.

## Causes

1. `build-recipe` exports one STEP face per block boundary face (gen20:
   492 faces); coplanar patches of a design face are not grouped.
2. The grouped host STEP keeps every block junction as a boundary edge and
   writes every face as a rational B-spline net (gen20: 66 faces, 1056 edge
   curves, 686 KiB).
3. The native operand is embedded in a STEP comment (gen20 prepared:
   452 KiB), against owner decision D3 (sidecar keyed by feature identity
   and content hash).
4. The host projection builds a temporary conforming view limited to 4096
   cells.

## Options

- A. Persist the operand in a sidecar as decided in D3 (STEP keeps key and
  hash). Removes the operand from the STEP and from `timeline.add`.
- B. Compact host presentation: one STEP face per design face, its wires
  made of maximal design edges (junctions merged), planar faces as planes.
  Shrinks both the source and the treated STEP.
- C. Direct multispan projection instead of the conforming view (lifts the
  4096-cell budget).

Recommended order: A and B (both needed for gen18-gen23), then C. None
needs a new decision except the sidecar layout and its deletion policy (D3
says where, not how files are named, chunked or cleaned).
