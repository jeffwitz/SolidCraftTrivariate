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
Use signed stress tangent to the cross-sectional arc, all six independent
stress components in a frozen physical frame and von Mises stress. Include
the out-of-plane normal stress in plane strain. Compare raw one-sided
stresses at common physical positions. Retain both traces at field breaks. Record peak locations and
signs. No post hoc smoothing or averaging across a discontinuity.

Let P be the maximum absolute fine reference value for the observable.
For the tensor use the largest absolute reference component over the
frozen set as a shared scale, including for errors in nominally zero
components. Apply the peak test to the tensor maximum and report each
component extremum. Tangential and von Mises stresses each use their
own peak. A zero or unresolved scale makes a relative test indeterminate.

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

Probe the material on every incident side, including neighbouring regular
blocks and both sides of their artificial seams. Record actual distances
to the rail. A fraction of an element or a parameter increment is not a
physical distance. Include several approach paths within the narrowing
fillet strip, separate paths through adjacent material, and stations
along the rail. Report the directional spread, the worst one-sided gap
and its location. Check the end sections separately.

For a smooth load and a single homogeneous material require a bounded,
direction-independent gradient limit within each incident smooth piece.
Compare the limits across artificial seams and demonstrate convergence
to the same physical limit. A common displacement alone does not ensure
this. Do not prescribe global C1 continuity across material interfaces.

## Joint geometry and field check

The first target is a strip whose rail has rank two and a first-order
Jacobian zero. Let u run along it and a,b point into its transverse
parameter square. For this restricted profile, certify X_a = q X_b on
the entire rail with constant nonzero q, no X_u contribution and
independent X_u and X_b. Verify rational identities by clearing positive
denominators and checking coefficients. This is a sufficient construction
restriction, not a necessity for every conceivable IGA space. A failed
strip may be rebuilt with renewed material, interface, regularity and
lineage checks. Otherwise refuse this analysis profile.

Let D = d/da - q d/db, X the physical map and f one displacement
component. Require Df = 0 on the rail. For a common gradient limit g
also require the following equations there.

    g . X_u = f_u                    g . X_b = f_b
    g . (D X)_a = (D f)_a            g . (D X)_b = (D f)_b

The first pair fixes the tangential gradient. Eliminating the remaining
normal component from the second pair supplies one more linear constraint
when the projected derivatives are nondegenerate. For smooth rational
pieces with a determinant bounded below in magnitude by c(a+b), c > 0,
the residual in the D direction after subtracting g is O((a+b)^2).
The other two residuals are O(a+b). In the basis (u,b,D), the last
geometry column is O(a+b), so inversion leaves an O(a+b) gradient
error within that piece. This local argument requires the identities
along the rail and gives no agreement between different pieces by itself.

Require exact coefficient and rank checks before numerical assembly.
For a tensor strip with n independent rail functions per scalar field,
expect n independent kernel rows and 2n rows in total. Check the actual
trace space, pivots, affine reproduction and compatibility with boundary
conditions. Eliminate free arc and interior coefficients while protecting
the shared trace. No tolerance-based rank decision in the product.
Recheck after refinement. Ends, symmetry restrictions and corners need
their own rank accounting.

The 2011 [stiffness paper](https://ag.jku.at/pubs/2011tj.pdf) and the
2012 [regularity paper](https://www.ag.jku.at/pubs/2012tj.pdf) by Takacs
and Jüttler motivate separate checks. The latter explicitly excludes the
zero-angle fillet case in section 4 after Example 4.7. Its sweep argument
does not certify these circular strips or pointwise stresses.

## Discontinuous traction

If a load stops at the contact, withhold this smooth-load qualification.
Do not enforce a unique gradient there without a physical justification.
Retain finite-energy checks, define one-sided or distance-based observables
and require a separate reference and refinement study. Do not claim a
whole-fillet peak from a finite probe set or assume the kernel row alone
suffices for a physical stress singularity.

## Refinement and neighbours

Follow [U0-M](2026-12-26-iga-treatment-cells.md). Grade the incident
neighbours as well as the strip. Keep the two strip equations. Do not
add joint gradient rows between volumes by default. Check both one-sided
values along the shared wall, including element corners, and distances
up to 1 mm in the public 2 mm radius foot benchmark. Retain the maximum
even when only a few points fail. Include one geometry with oblique
internal walls in the loaded concave set.

## Before product integration

Freeze and run three concave 3D cases under loads that stress the radius:
a straight step foot, a circular boss foot, and a pocket floor. Verify the
lower column rising along the adjoining wall and the changed interface
coverage. Require automatic near-rail refinement and repeat the local and
global gates. Convex controls and plane strain are diagnostic only.
Until then, do not enable the new treatments in the product. Refuse
unsupported meeting fillets explicitly and retain existing general curve,
sweep and treatment capabilities. No owner decision is pending on these limits.
