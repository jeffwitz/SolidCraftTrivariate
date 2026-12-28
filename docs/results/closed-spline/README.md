# Closed spline cuts through a raised pad

**24 December 2026 · Offline comparison.** Seven of eight parts passed
the initial study, including the reserved concave crossing. The interior
concavity required a second face check and missed the FEM stress stability
limit. Keep that case open. All eight solids passed the material and
regularity checks. No change to production, the host or the default solver.

[Protocol](protocol.md) · [Recipes and probes](../../../scripts/experiments/strong_fem/spline_cases.py)
· [Geometry](geometry.csv) · [Face audit](faces.csv) · [Fields](fields.csv)
· [Criteria](criteria.csv) · [Paired sites](sites.csv)

![Interior and crossing concave cuts on the two levels](profiles.svg)

## What transfers across profiles

SolidCraft and the native experiment read the same two boxes, XY sketch
and through extrusion. The circle and axis-aligned ellipse yield rational
quadratics. The periodic uniform cubic yields one polynomial Bézier span
per knot interval. Both feed the [same annulus construction](../../../scripts/experiments/strong_fem/spline_geometry.py).
A positive angular derivative bound and one turn about the frame centre
certify a simple star-shaped loop. Controls must lie inside the frame.
Ordered spokes connect knots to a rectangle. A control half-plane check
classifies the pad sectors. Closed-span regularity, opposite oriented
interfaces and the closed shell are checked on the actual native parents.
The asymmetric cubic changes signed curvature. Its dent remains in the
extrusion. The illustration samples curves for display only.

Each design has 20 lower parents and 8 or 4 upper parents. The parent
faces already align geometrically here. **Analysis grids differ**.
Each lower face has 3 × 3 final elements. Every connected upper face
has 5 × 5. Strong C⁰ elimination expresses 1,200 of 1,920 interior-case
trace values or 606 of 976 crossing-case values by interpolation. Each
scalar row uses at most 16 masters in one step. The lower grid stays
fixed. There is no mortar, penalty or Nitsche term.

The field uses rational Q3 in plane and Q2 axially. On each common
interval, seven exact points suffice for cross-multiplied edge identities
of degree at most six. For each linked face, verify proportional
homogeneous maps on a unisolvent tensor grid, reproduce polynomial moments
through degree three, restrict the weighted numerator and compare duplicate
rows exactly. The final rigid residual is at most 1.63e-17 and the largest
affine energy error is 4.82e-11 across the eight solves.

## Independent comparison

Every STEP pair gave two valid single solids, matching boxes, and zero
measured extra and missing volume under FreeCAD Boolean differences.
The default FreeCAD volume on the host STEP differs from the history
by up to 19.55 mm³. We keep it in `freecad_raw`. Netgen OCC integration
of the same STEP agrees within 3.32e-10 relative. The SolidCraft volume,
native STEP and Green integrals of the input profile also agree within
the prescribed 1e-6. Boolean agreement is a numerical observation.

Clamp the left end and apply 1 MPa on the remaining pad top. Percentages
compare the final IGA to the finer of two cubic tetrahedral FEMs of the
**SolidCraft** STEP. Field columns show the largest relative norm over
three groups of six physical sites. Work is the load-displacement product.
Peak stresses are outside this comparison.

| Profile | Position | Work % | Displacement % | Stress tensor % | von Mises % | Outcome |
|---|---|---:|---:|---:|---:|---|
| Circle | Interior | 0.277 | 0.296 | 5.576 | 3.232 | Pass |
| Circle | Crossing | 0.171 | 0.190 | 5.508 | 3.882 | Pass |
| Ellipse | Interior | 0.269 | 0.291 | 4.664 | 2.794 | Pass |
| Ellipse | Crossing | 0.173 | 0.189 | 4.200 | 2.383 | Pass |
| Convex cubic | Interior | 0.260 | 0.314 | 3.291 | 1.538 | Pass |
| Convex cubic | Crossing | 0.173 | 0.194 | 3.688 | 3.522 | Pass |
| Concave cubic | Interior | 0.241 | 0.282 | 3.484 | 1.926 | Follow-up, FEM unstable |
| Concave cubic | Crossing | 0.199 | 0.221 | 3.149 | 2.914 | Pass |

The last IGA work change was at most 0.542%. Increasing quadrature
changed work by at most 2.61e-7%. Two refinements do not establish an
asymptotic convergence rate.

### Why the interior concavity stays open

1. The original upper-face selector refused the reported centre before
   FEM assembly. Its discrepancy was 9.71e-7 mm. The [follow-up](face-check.md)
   integrated the STEP wires directly. All eight areas and centres passed
   the same 1e-7 limits and all seven previous selections were unchanged.
   The interior concavity centre discrepancy became 1.14e-14 mm.
2. With that selection, 231 of 232 mechanical checks passed across the
   eight cases. The initial FEM pair differed by **9.122%** in shoulder
   stress on this part (limit 5%). The [additional reference](reference.md)
   used 228,252 free unknowns. The two finest FEMs differ by 1.228% there.
   The same IGA is 3.824% from that third FEM in shoulder stress and
   0.312% in work. [Supplementary values](reference.csv).

## Limits and replay

The construction uses an integral XY stock frame, a rectangular pad,
a strictly internal through cut or a transverse crossing of the left
pad edge at existing profile knots. A general intersection inside a
span, tangency, non-star-shaped outlines, blind pockets and arbitrary
NURBS remain open. Next isolate and share one certified split inside a
span across both levels. Keep the below-joint and shoulder probes.

From the repository root with the solver environment active, pass a fresh
directory and the Python interpreter whose prefix contains FreeCAD.

```sh
bash scripts/experiments/strong_fem/closed_spline.sh /tmp/closed-rim-run "$FREECAD_PYTHON"
```

Local tools included SolidCraft CLI 0.63.0, NGSolve 6.2.2608, NumPy 2.4.4,
SciPy 1.17.1 and CVXOPT 1.3.3. The script replays the follow-up selector
and retains the original centre diagnostic. The first seven FEM pairs
were computed with the original selector. See `faces.csv` for both checks.
The 50 seeded cubic extractions were compared to SciPy de Boor evaluations
as an engineering test only. They are outside the eight-part study.
