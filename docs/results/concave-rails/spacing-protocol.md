# Claim · Replicate the proposed graded contact mesh

Freeze before any candidate solve. Baseline 370835dcb. Keep both prior
protocols, CAD, loads, material, supports, strong equations, T6 references
and their gates. The external review ZIP has SHA256
3f1e7b461858c046de687335b6db18e4401ccfa3803d50c200f09fd6e133f982.
Its three expected results are known. This is replication on those cases.
Reserve the prior annular boss (axial pressure only) for a transfer check
of this spacing. No calibration on it. No lateral or terminating fillet claim.

Apply (t+19t^4)/20 at t=i/m with exact fractions on both clustered
directions of the strip and the adjacent clustered intervals. Keep the
uniform region. Run m=16 and m=20 with background 8, two cells per rail
span, quadrature 6. The 20 case alone determines the verdict. Also run
order 9 at 20 on the uniform step. No replacement upon failure.
Compare to the saved quadratic-spacing 36 levels, including the previous
boss quarter sector (background 6). Repeat the prior probe recipe with the
union of old knots and candidate knots for 8,16,20, including both sides.
Use the boss meridian from Rainure-et-pied-IGA-20261226.zip. Use the same
13 longitudinal positions per span and the dense wall distances from the
step protocol. Retain the component, VM and signed tangent maxima, arc
and neighbour errors including the neighbour at the worst wall point.
Recheck the .025/.0125 FEM stability. Require all numeric gates in the
[decision](../../decisions/2026-12-26-concave-fillet-stress.md) per case.
Report actual counts and the same scaled condition estimate. Require fewer
unknowns per case for a cost improvement. Report any accuracy regressions.
Check the three reviewer counts and report differences from the supplied
values without modifying the grid. This does not change any product default.
