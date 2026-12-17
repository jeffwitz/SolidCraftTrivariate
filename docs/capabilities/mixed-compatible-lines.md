# Compatible cubic lines in a mixed sweep

**Capability · experimental modeler.** Use an unmodified
[direct plan](direct-uspline.md) for two orthogonal removals, with or
without the perimeter round. The returned volume is a standalone rational
cubic spline on the same cells. It uses no deformation layer. The
[earlier extraction](post-uspline.md) remains available for reproducing
the fixed parameterization. This extends the cubic string algorithm with
a sufficient local test for intersecting strings. We do not assume the
full admissibility conditions of another U-spline implementation.

## Physical contract

Reuse the direct sketch fits, their exact ordering, the positive rational
weights, both triangular closures and the complete rectangular incidence
closure with its element budget. Retain the same analytic volume. The
source approximation envelope remains APPROX/2 per coordinate on quantized
profiles. All operations below use rational arithmetic on those fits.
Element windows record the same material regions. A point between the
endpoints no longer necessarily corresponds to its old affine parameter.

Only straight transverse fibres can change speed. A sheet groups the
intervals connected across material joins tangent to the chosen direction.
Use a sheet only if all its cells are boxes and every homogeneous cubic
line has constant positive weight, exact affine control spacing and
positive width along the same frame unit vector. Leave all other sheets
alone. In particular a prism or a curved ramp can prevent a change. Check
the oriented homogeneous traces before and after the operation.

## Moving handles without moving the solid

Start with depth, then height. The min of the Euclidean widths of the
parallel control lines of a sheet is a positive lower bound on every
physical width. Indeed, at fixed tangential parameters the endpoints
are convex combinations with identical normalized weights. Write h for
one third of this minimum. On a segment [L,H] of width w in its own
coordinate, choose the two inner Bézier ordinates as follows.

| Incident material joins in the sheet | First handle | Second handle |
|---|---|---|
| More at the low end | L + h | L + 2h |
| More at the high end | H − 2h | H − h |
| Same number at both ends | L + h | H − h |

A uniform-width sheet needs no change for these rules. On the favoured
side the derivative is 3h and the second derivative vanishes. The tie
gives equal first derivatives on both ends. Strict increase follows
from w ≥ 3h. The choices use the sheet incidences, never a face name.
Near the contact with the rational upper band an additional constraint
takes priority over these rules.

The round has weight W(t) = 1 − t + t²/2 and physical height speed R at
its base. Infer g = −W′(0)/(W(0)R) from the homogeneous tangent. With
unit direction e and endpoint weight W₀ on the straight interval, put
the first handle at L + he with unchanged weight. For the other handle use

    B₂ = (1 + gh) B₃ − h W₀ (e,0)

in homogeneous coordinates. The physical setback is h/(1+gh), hence
positive and at most h. Cubic derivative ratios match the rational gauge
as well as the Cartesian velocity. Check all coefficients on each face.
A difference in gauge rates within a sheet refuses.

At fixed tangential parameters these formulae also hold on the physical
line because the multiplier on each weight is shared across the sheet.
For positive weights and strictly ordered ordinates a rational Bézier
segment has positive derivative in the interior (pair terms of the
quotient derivative by increasing control index) and at both ends.
It covers exactly the original segment once. Holding the other parameters
fixed thus gives a triangular change of variables with positive determinant.
Composing two such changes preserves the material, boundary, orientation
and regularity class, including the declared singular contacts. No claim
is made for subsequent arbitrary movements of the spline controls.

## Several directions on the same cell

The extraction order is height, depth, then sweep. It first handles the
common cap tangent, then the depth ramps that change second derivative
along the height, and finally the nonuniform sketch events. This is a
deterministic policy, without an optimality guarantee.

1. Start with the shared C⁰ indices. For each eligible box face solve for
   one positive length ratio and verify it exactly on all sixteen sites
   and four components. Impose equal lengths along tangential joins.
   Reject a smooth candidate if any weighted cycle disagrees.
2. On each of the five layers A, B, F, D, E about the knot, read every
   active scalar column as its sixteen tangential Bernstein coefficients.
   Require sixteen distinct columns on each layer and match columns by
   their full coefficient vectors. At the first pass the columns are
   unit vectors. Later passes can meet an already smooth direction.
3. For each matched line require equal element supports on A and B, and
   on D and E. Require the support of F to be the disjoint union of those
   of B and D. This excludes a returning corner with an unpaired quadrant.
   Inconsistent lines or metrics retain C⁰. Use the strongest compatible
   order on a shared line. Prism sides retain C⁰.
4. Apply the same one-dimensional [cubic blossom substitutions](post-uspline.md)
   to the current controls. Compose the previous sparse extraction with
   this nonnegative matrix on its right. Any derivative identity of the
   previous rows therefore remains an identity. For the new direction
   the identical transverse columns factor out of the one-dimensional
   identities. On each element the substitution acts by invertible
   restrictions of cubic strings on its active rows. The support rule
   ensures that the endpoint does not introduce an additional column
   from an unpaired side. Recheck active counts, dimension reduction,
   positive weights, coefficient signs, unit sums and exact recovery of
   every homogeneous Bézier point. A failed invariant refuses the result.

The reported C¹ and C² are **parametric spline orders** under the checked
interval ratios. No mechanical field, physical stress, singular inverse
or globally optimal knot arrangement is qualified. A C⁰ report is a lower
guarantee on the whole face and does not imply a visible exterior crease.

## Reproduction

Use the two [direct history prefixes](direct-uspline.md) and their
unchanged inputs. The old modes and the optional jet example remain
separate. For the new mode, the timing column compatible_net includes
closure, changes of coordinates, extraction and checks.

    cargo run --release --locked --example post_uspline -- "$model" --compatible
    cargo test --release --test mixed_sweep --locked -- post::lines:: --include-ignored --nocapture

The [protocol](../results/mixed-compatible-lines-protocol.md) and
[results](../results/mixed-compatible-lines.md) distinguish the named
cases, 50 transformed development pairs and ten reserved pairs.
Checks include the unchanged material incidence, rational point recovery
at interior points, exact rail ordinates, independent column differences,
invalid weights, invalid incidence and an insufficient budget. Extraction
is derived only. The original plan and the production CAD path are unchanged.
