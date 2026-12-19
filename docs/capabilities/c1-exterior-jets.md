# Extending a physical C¹ star to a face ring

Capability · opt-in fitted patch, not an insertion or a comparison claim.
[Exact assembly](../../scripts/experiments/mixed_c1/exterior.py) ·
[mechanics](../../scripts/experiments/mixed_c1/ring_elastic.py) ·
[tests](../../scripts/experiments/mixed_c1/test_exterior.py).

## Domain and geometry

Start with the audited conforming working cells of the [protected turn
star](c1-turn-star.md). Collect **distinct** exterior neighbors by face
incidence. Match all 17 cut faces, not one cell per trace. Retain all
contacts between those neighbors and record their cuts against the rest of
the material. On isolated test inputs the caller may mark additional shell
faces as artificial ends. Membership never depends on old displacements,
parent names, loads, or mesh indices. Only the original central turn changes
partition; its outer cuts keep their parameterizations.

Use the star's normalized orthogonal physical frame and exact restrictions
on recorded rational controls. Check the two homogeneous face maps after
orientation transport by cross multiplication. Require axial physical
planes for the attachments and ring-to-ring faces. End cuts may also be
curved polynomial charts. Require a positive closed-box Bernstein lower
bound on the determinant of each new polynomial neighbor or the same
first-order contact-rail certificate as the star on protected extrusions.
Global coverage and injectivity outside the changed turn are inherited
from the audited operand, not inferred from the determinant. No geometric
tolerance or additional CAD approximation. Refuse missing links, wrong
orientation, incompatible maps or rails, unsupported cuts, or failure of
the requested lift. This is a class of fitted neighborhoods, not arbitrary
3D remeshing or conversion of the old NURBS displacement coefficients.

## Two different questions

On each new cell choose physical polynomials of total degree at most p.
For each face `s=h` form sparse coefficient rows for the difference of
values and derivatives in the **same positive s direction**. Equal values
as polynomials give both tangential derivatives. There is one vector of
unknowns per cell even when it meets the star twice. In `extend`, order
exterior coefficients first and star coefficients last. Eliminate over QQ:

    [ exterior attachment rows  −star attachment rows ] [ b ]
    [ exterior mutual rows                0           ] [ a ] = 0.

Free star variables parameterize the projection onto compatible `a`;
`allowed` stores the resulting linear combinations, `lifts` one extension
per combination. The ring-only nullity is separate, not a count of star
modes. Recheck the constructed lifts by polynomial divisibility by `(s−h)²`.
For a common P4 column take its common extension, not an arbitrary solution
modulo the ring-only kernel. This preserves physical P2 in particular.

* **Transmission:** no condition yet on the far cuts. On the named replay
  41/42 original scalar columns extend through P4 or P5 (37/38 nonzero
  outgoing traces). The missing right-core function `g² z² (1−y)²`,
  `g=x−αy`, has a nonzero `α² y⁴ z²` term on x=1. A total-degree-five
  polynomial cannot even carry that value. P6 suffices. Instead of adding
  all P6, allow the actual high-degree polynomial on incident cells with
  nonzero first jet only. The replay needs it on four cells. All 42 lift.
* **Localization:** also impose zero first jets on every end. On a curved
  polynomial end evaluate the value and all three physical derivatives
  symbolically on the face. The replay at P4, P6 and P7 leaves just the
  original four zero-trace columns in the projection. Ring-only degrees of
  freedom cannot change this. This is not an impossibility result for
  different stars, more layers or unrestricted degrees.

## Four additional crossing modes

Add `x^k y² z²`, k=0..3, on core and collar, zero on the bottom. These are
new **inside** columns, not just extra exterior freedom. Their double zeros
allow termination on the y=0 and z=0 cuts. Add the same masked axial cubic
space on axial neighbors of the core and collar (k=0 already in P4). Solve
with zero far jets. For straight end planes the mechanism is cubic Hermite
interpolation of value and slope at the inside and two zeros at the far end.
Check every contact algebraically; no assumption that a ramp fits an arbitrary
end. In particular k=0 gives the independent displacement oracle below.

The selected patch retains one lift per original column and the four new
ones, not the full nullspace. The added columns are independent of the old
ones: restriction to the foot forces a common P4 cancellation there to be
at most a multiple of z² plus the compact foot terms, which have higher
independent degrees. On the left core no such multiple can give a nonzero
axial polynomial times y²z²; the old compact collar factors have a double
zero at each axial end, requiring axial degree at least four. The constructed
46-column space has outgoing trace rank 38 on the named 30 cuts. The eight
compact columns are zero there, including first derivatives. This does not
make the other 38 compact or compatible with the next ring. Nor is the
basis nonnegative, a global U-spline construction or a THB hierarchy.

## Analysis and reproduction

Physical derivatives use the constant frame inverse only. The star's
bounded-gradient, finite stiffness and quadrature argument applies on
each added chart, including the two additional simple rails. Assemble a
local Neumann problem on the true exterior of the **patch**, including
artificial end loads, with six rigid modes projected out. Test traction,
linear bending stress, and `u = d H(x) max(y,0)² max(z,0)²` where d is the
unit extrusion direction, H=1 on the central interval, and H=1−3t²+2t³
along each outward normalized interval. Its body and surface forces use
independent analytic derivatives. Verify nonzero stress on each rail,
full equilibrium, sampled analytical tensors and paired traces for position,
displacement, gradient and stress. These checks use 1e−8 numerical guards,
not geometry tolerances. Manufactured loads do not validate service stress.

Use the star replay dependencies and its hash-checked `W` directory:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$PWD/scripts/experiments:$PWD/scripts
D=scripts/experiments/mixed_c1
/usr/bin/python3 -s "$D/test_exterior.py" -v
/usr/bin/python3 -s "$D/replay_exterior.py" "$W"
```

[Generator](../../scripts/experiments/mixed_c1/generate_ring.py): 50 seeds,
varying collar sections, depths, gauges, outward widths, incidence order,
translations, cyclic rotations and scale-two copies. Test q16 in binary64,
energy scaling, trace ranks, support via exact Bernstein signs, C⁰ defects,
missing or repeated cuts, map mismatch, wrong orientation and missing rail.
Named replay and transformed copy: q16/q20 with extended accumulation,
energy sensitivity and the same stress checks. Local engineering tests only.
