# An exact local collar for the allegedly impossible fan

This is a mathematical audit witness for `bad7788`, not production code, a
general algorithm, or a qualification of treatment radii.

## The input and the construction

Use the exact input of
`embedded_edge_templates::collar::wide_reentrant_fan_tests::nearly_flat_corner_cell_refuses`.
Let `E=(0,0)` and, in boundary order,

\[
\begin{aligned}
R_0&=(1,0),&R_1&=(0,1),&R_2&=(-1,3/2),\\
R_3&=(8/13,-19/13),&R_4&=(25/13,-48/13),\\
R_5&=(434/39,-128/13),&R_6&=(192/13,-144/13).
\end{aligned}
\]

The original three quads are `[E,R0,R1,R2]`, `[E,R2,R3,R4]`,
`[E,R4,R5,R6]`. For a positive scalar `l`, set

\[
A=lR_0,\qquad Y=l(-2,1),\qquad Z=A+Y,\qquad
B=lR_6,\qquad Z'=Y+B.
\]

Replace the fan by these seven quads, in counterclockwise order:

| Cell | Vertices |
|---|---|
| F0 | E, A, Z, Y |
| F1 | E, Y, Z', B |
| Q0 | R0, R1, Z, A |
| Q1 | R1, R2, Y, Z |
| Q2 | R2, R3, R4, Y |
| Q3 | R4, R5, Z', Y |
| Q4 | R5, R6, B, Z' |

Only `F0` and `F1` contain `E`, so the prepared valence is exactly two.
Both are parallelograms. Every old outer edge `Ri--R(i+1)` remains one
unchanged affine edge, with the same endpoint parametrization. The two
material-boundary rays `E--R0` and `E--R6` acquire A and B, as in ordinary
collar preparation. No neighbour across an outer fan edge is modified.
The internal connectivity is changed: the middle residual has one quad,
not the fixed two residual quads per source cell in the current template.

## Exact positivity for an interval, not one sample

For a counterclockwise quad `[p0,p1,p2,p3]`, define the four corner
determinants `D_i = det(p_(i+1)-p_i, p_(i+2)-p_i)` with cyclic indices.
These are the four corner values of its bilinear-map Jacobian, up to
their order. The Jacobian is affine in the two parameters; positivity of
all four therefore implies strict positivity on the whole closed square.

The determinants for the seven cells factor exactly as follows:

| Cell | D0 | D1 | D2 | D3 |
|---|---|---|---|---|
| F0 | l² | l² | l² | l² |
| F1 | 96l²/13 | 96l²/13 | 96l²/13 | 96l²/13 |
| Q0 | 1 | l(2-l) | l(1-l) | 1-l |
| Q1 | 1 | l(3-2l)/2 | l(1-l) | (2-l)/2 |
| Q2 | 7/26 | (7-41l)/13 | (21-194l)/26 | 7(1-8l)/13 |
| Q3 | (864-553l)/39 | 96l(3-l)/13 | 48l(9-2l)/13 | (864-121l)/39 |
| Q4 | 288(1-l)/13 | 96l(1-l)/13 | 2l(167-144l)/39 | 2(432-409l)/39 |

All 28 values are strictly positive exactly on the connected interval

\[
0<l<\frac{21}{194}
\]

containing the small positive values of l. No claim concerns the degenerate
endpoint l=0 or the endpoint l=21/194. The explicit witness uses l=1/100.

## Independent exact coverage checks

The companion Python script uses only `fractions.Fraction` and the standard
library. At l=1/100 it verifies:

1. Both the source and result boundary polygon are simple, by exact segment
   intersection predicates, including collinear contacts and adjacent reversal.
2. Every source and result cell is strictly convex, with positive bilinear
   Jacobian on the entire parameter square.
3. Every pair of source cells, and every pair of result cells, has zero
   area of intersection, using exact convex clipping.
4. The oriented interior edge chain cancels, leaving exactly the source
   material boundary with A and B inserted in the two boundary rays.
5. For each new cell, its exact intersections with the three old cells sum
   to its full area. Conversely, for each old cell, its intersections with
   the seven new cells sum to its full area. Thus coverage is checked in
   both directions; equal total area alone is not being used as a proof.
6. Twice the source and result area is exactly 616/13.

Together, strict convexity, bidirectional cellwise coverage and pairwise
nonoverlap prove that the seven cells describe exactly the old material,
without a fold, a hole, or an overlap. Extrusion by any positive affine
height gives trilinear volumes with strictly positive Jacobian, and exact
shared interfaces.

For the continuous family, the fixed combinatorics is a disk with the same
simple oriented external boundary. The corner determinant table stays
strictly positive. A degree-one boundary argument gives coverage with
multiplicity one throughout the stated interval. The executable witness
also checks the particular rational instance directly, without relying on
this family argument.

## What this establishes, and what it does not

It disproves the blanket claim that this input admits no local collar
keeping its outside edges fixed. The obstruction can only concern a more
restricted ansatz, such as the current prescribed residual connectivity.

It does not establish that the current default `PreparationPolicy` is met,
that a specified physical fillet radius fits, that this connectivity works
for all fans, or that the NURBS assembler accepts it without change. A
production implementation must discover constructions from geometric
predicates and must not hard-code these witness coordinates.

The general design direction suggested by the witness is to construct the
two editable cells first from geometry, then quadrangulate the remaining
transition region subject to fixed external traces. Choosing a geometry
because it is valid is distinct from forcing every old cell to contribute
exactly two residual cells.

Run the exact witness with:

```bash
python3 collar_counterexample.py
```
