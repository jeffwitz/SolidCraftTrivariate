# 26 December 2026 · Stress qualification of concave fillets

**Capability · Decision under delegated authority.** Apply these acceptance
criteria to the future column mechanics extension. The current Rust column
solver remains restricted to affine height. No geometry, field, file format
or default changes here.

## Separate geometry, energy and local stress

Keep [D4](2026-11-30-cad-first-singular-geometry.md). A valid body may have
unqualified mechanics. For this test profile, certify the material, closed
shell, injection, orientation and exact updated interfaces. Declare each
singular rail and its order and prove strict positivity elsewhere on the
closed spans. Qualify integrability, quadrature and conditioning for the
actual displacement space. Keep the original parents where feasible.
Insertion can localize a control edit but does not change shape by itself.

Require a strongly shared displacement trace on the changed interface.
Check rigid and affine reproduction, one-sided trace agreement, force and
moment balance, and quadrature sensitivity. Finite stiffness alone does
not establish bounded surface stress.

## Local gate

Apply each limit separately to every specimen, load, fillet and observable.
Before solving, freeze the independent CAD construction, loads, material,
support, probe coordinates, refinement sequences and stress extraction.
Use signed stress tangent to the cross-sectional arc and, in 3D, also
von Mises stress. Compare raw one-sided stresses at common physical
positions. Retain both traces at field breaks. Record peak locations and
signs. No post hoc smoothing or averaging across a discontinuity.

Let P be the maximum absolute fine reference value for the observable.
A zero or unresolved peak makes a relative test indeterminate.

| Quantity | Requirement |
|---|---|
| Change between the two finest independent FEM levels | Below 1% of P for the peak and the largest pointwise change |
| Absolute peak magnitude difference | At most 2% of P |
| Largest absolute pointwise difference, including peak locations | At most 5% of P |
| Strain energy and vector displacement | Each within 0.5% of its fine reference, using relative energy and the relative Euclidean norm over frozen probes |

Use at least three FEM levels and two IGA levels. Record actual force,
volume, quadrature, degrees of freedom, condition estimates and changes
on refinement. Check stability of the reference for each global quantity
relative to its tolerance. An unstable reference or unresolved extremum
is indeterminate. Keep every failure visible.

## Contact convention

Exclude only the exact singular line from direct inverse-Jacobian evaluation.
For a smooth physical fillet, no positive-width strip can hide a divergent
stress. Report the first 5 degrees separately. Measure physical arc distance
from contact, with stations at 5, 1, 0.5, 0.1, 0.01, 0.001 and 0.0001 degrees
(distance R times angle in radians), in addition to the complete surface
grid, knot sides and refined extrema. Include these stations in the gate.
Resolve variation along the rail as well. A moving first sample defined by
element size is insufficient.

Establish boundedness of the recovered physical gradient up to the rail
and check the relevant one-sided limits against FEM. When the map loses
one direction, test whether the displacement derivative annihilates the
map kernel there. This is a candidate compatibility condition. It needs a
proof for the chosen map and field, including variation along the rail.
Never advertise a whole-fillet peak from a finite probe set alone. If a
physical load or corner creates a true singular stress, define a separate
distance-based observable before testing and withhold peak qualification.

## Before product integration

Freeze and run three concave 3D cases under loads that stress the radius:
a straight step foot, a circular boss foot, and a pocket floor. Verify the
lower column rising along the adjoining wall and the changed interface
coverage. Require automatic near-rail refinement and repeat the local and
global gates. Convex controls and plane strain are diagnostic only.
Until then, do not enable the new treatments in the product. Refuse
unsupported meeting fillets explicitly and retain existing general curve,
sweep and treatment capabilities. No owner decision is pending on these limits.
