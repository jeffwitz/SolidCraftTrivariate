# Claim · where the conforming hex partition enables direct cubic assembly

[Protocol](spline-protocol.md) frozen at `6e73c3b86`, [checker](spline.py)
at `0c8fc6aad` before the reserved run. [Full results](spline.csv).
The same public synthetic histories include repeated geometries.

| Set | Matching whole interface records | Matching face rectangles | Fully matching multiparent histories |
|---|---:|---:|---:|
| Development | 152 / 170 | 636 / 752 | 0 / 2 |
| Reserved | 376 / 482 | 499 / 665 | 4 / 16 |
| Together | 528 / 652 | 1,135 / 1,417 | 4 / 18 |

The nineteenth history has a single parent and no interface to test.
A whole record passes when every subdivided rectangle passes. These are
counts of incidences, without area or cost weighting. No solve was run.

## Construction

Retain the original homogeneous trivariates. Use the exact parameter marks
after oriented closure, before FE sizing. On this conservative test partition,
elevate to degree three in every direction and use multiplicity three at
internal marks. This gives a C0 assembly of cubic Bernstein pieces. Adjacent
pieces of one continuous parent already agree in homogeneous coordinates.
The restrictions are computed without writing any new parent.

On a clamped face, extract the tangential control array. Evaluate its
homogeneous B-spline polynomial at four distinct rational interior parameters
per direction on each oriented knot-free rectangle. The tensor inverse of the
cubic Bernstein interpolation matrix recovers the exact coefficients by
unisolvence. SymPy supplies independent B-splines and rational arithmetic.
Cross-check against SciPy evaluation of the original 3D parent at an interior
point per side. The largest numerical difference divided by the control
bounding box diagonal was below 3.36e-16.

Two tests have different meanings.

1. For each physical component, the cross product of its numerator with
   the opposite denominator has degree at most six per variable. Equality
   of both products on a 7 by 7 rational grid proves equality throughout.
   All 1,417 oriented pairs agree. Positive homogeneous weights were checked.
2. One positive constant relating both homogeneous arrays on a rectangle
   gives identical rational basis functions in the paired order. One global
   displacement coefficient per paired basis function then suffices for C0.
   On 282 rectangles the arrays are nonproportional. A common refinement or
   ordinary degree elevation preserves the two denominator functions, so it
   cannot make a nonconstant ratio constant on a subrectangle with interior.

## Exact example from the plate

The plate passes 88 of 92 interface records, the flange 64 of 78.
For a worked example take zero-based interface 34 of the pinned plate.
The first oriented rectangle has local intervals [0,1/4] and [0,1/2] on
the first parent and [1,3/4] and [0,1/2] on the other. On its lower edge
the same physical line is (10t,25,0), 0 ≤ t ≤ 1. Normalizing the first
weight to one gives these cubic Bernstein weights.

| Side | w0 | w1 | w2 | w3 | Denominator |
|---|---:|---:|---:|---:|---|
| A | 1 | 23/24 | 11/12 | 7/8 | 1 − t/8 |
| B | 1 | 13/12 | 7/6 | 5/4 | 1 + t/4 |

Set the first scalar displacement coefficient to one and the others to zero.
At t = 1/2 its rational value is (1/8)/W, hence 2/15 and 1/9. Blind index
sharing gives a jump of 1/45 even though the geometry is identical.
This is a basis counterexample, not a loaded result of the existing solver.
The line alone also admits unit weights and cubic controls at thirds.
Extending a new representation into both volumes while preserving all other
interfaces is a separate problem.

## Consequences

Use the partition to choose common tangential degrees and oriented knot
locations, including height. A knot boundary need not become a C0 break on
every axis. Retain simple internal refinement knots where smoothness and
the boundary supports permit it. The conservative construction here can
lose smoothness and savings. A smoother version needs a new check of the
actual basis supports across windows, including vertices and edges.
Optimize compatible homogeneous weights at construction or on a disposable
analysis copy. Keep the existing shared trace solver available until a
global solution, affine reproduction, conditioning and load convergence
are checked. No FE node fitting, CAD edit, solver change or H0 admission.

## Replay

Follow the [hex input rebuild](README.md#reproduce) through SHA256 verification.
Use the same Python environment with SymPy 1.12. FieldCraft is unnecessary
for this diagnostic. From this directory run

```sh
python3 -B spline.py development "$work" > "$work/dev.csv"
python3 -B spline.py reserved "$work" > "$work/reserved.csv"
cat "$work/dev.csv"
tail -n +2 "$work/reserved.csv"
```

Check every failure column. The rational verdict is independent of the last
digits of the SciPy check.
