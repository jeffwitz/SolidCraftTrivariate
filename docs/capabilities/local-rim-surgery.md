# U1R — Local rim replacement on a compiled volume

Kind: Capability. Opt-in extension of [U1](canonical-sweeps.md). No change
to host routing, defaults, tolerances or wire formats. No performance,
accuracy or unrestricted minimality claim.

Input: an admitted compiled straight stock with one round through opening
or blind top pocket. Select the complete upper physical lip by the contour
ID, not by a parent number. Require a common exact rational circle on the
extracted native arcs. One positive rational fillet radius or positive
radial and axial chamfer setbacks. Must fit strictly inside the terminal
opening span, with proved clearance to the existing outer join. No fitted
offset, floor migration, remote propagation, singular rails or search for
a global replacement on failure. Refuse on failed proof, insufficient
storage or ambiguous selection; leave the last revision unchanged.

Replace only the last span at each incident wall. Preserve the two full
protected faces (bottom and radial outer), and all other original cells,
without knots on any neighbouring parent. Keep the entire footprint below
the join and every other parent unchanged. Accept only with oriented exact
incidence, design lineage, complete material cover and strict det J > 0,
κ₂ ≤ 50 on closed unit cubes. Verify mechanical conformity separately;
a product sweep field may never be used on a nonproduct cap.

Qualification: 50 seeded admitted geometries and their translated,
quarter-turned and scaled controls, off-centre holes, blind and through,
negative controls, atomic edit/replay, selected face lineage, independent
material and force oracles, STEP readback and fitted elasticity controls.

## Native geometry and edit contract

`NativeFeature::set_sweep_rim(contour, op)` applies one full upper rim,
replaces that treatment, or removes it with `None`. The contour and source
operation must still exist on recompilation. The exposed lip is
`feature/<id>/upper_rim`, not a parent index. Keep the existing wall,
land and floor identities and the source sketch clocks. Two treatment
faces per sector carry **one physical contact each**. Their mutual seam
is not another design edge. Resizing or deleting a treatment replays the
bare base; geometric locality does not imply incremental execution time.
A snapshot cycle is not a host undo test.

Use the terminal meridian with the contact on the wall and on the land
inside it. A bevel has two quadrilaterals meeting on a segment from an
interior bevel station to the far bottom corner. A round has two curved
quadrilaterals and three transitions; use an exact rational quarter circle
in meridian coordinates times the original rational angular support. Never
project the contact rails to the back or the floor. Search only the three
fixed dimensionless guide sets in `compiled_sweep/collar.rs`, one choice
for the **whole** cycle. Normalise both ends of each arc to unit weight
by multiplying by a positive linear factor; the two straight connectors
then keep their original parametrization. Retain the lower part of each
wall parent on its original knot domain. A back link can be divided at an
existing station, not the neighbouring control net. All joins close by
exact oriented native incidence. The floor is never moved.

**Cover.** The original U1 annulus encloses the circular opening; the
outer join is certified strictly outside the enlarged radius, and the
wall contact strictly above the retained cut plane. The inner cap and
untouched exterior together bound the prescribed trimmed solid. The
remaining planar annular strips are oriented: the transverse Jacobian
at the land has the induced positive sign by the positive spatial
Jacobian and inward connecting edges. Interior meridian and sector faces
cancel in opposite pairs. Thus the oriented boundary has degree one in
the desired material and zero outside. Additivity over the closed cell
complex and positive local degree of every chart imply one cover of
regular interior points, no overlap and no gap (continuity and closure at
the joins). A local determinant without the boundary and incidence checks
would not prove this.

**Regularity.** With homogeneous controls H and denominator W, enclose
D = det[Hᵤ,Hᵥ,Hw,H] and N = W²J by exact Bernstein hulls. Then det J = D/W⁴
and det N = W²D. Bound the inverse of N by the three cofactor lengths,
each bounded by the product of the other column lengths. Use both
Frobenius bounds to majorize the spectral condition number. Exact dyadic
subdivision of these **proof polynomials**, not knots of the body, tightens
a bound. Inconclusive at depth 21 or the 2,048 split budget is refusal.
It is not proof of an invalid fillet. These statements concern the new unit
cubes, not an arbitrary global parent coordinate system.

## Reproduction

Build the [U1 helpers and OCCT reader](canonical-sweeps.md#reproduction), then:

```sh
cargo test --release --locked --offline --test local_rim --test canonical_sweeps
cargo test --release --locked --offline --lib dyadic_matches_rational_on_each_axis
SCT_RIM_FULL=1 SCT_SWEEP_OCCT="$PWD/build/sweep-occt" OPENBLAS_NUM_THREADS=1 \
  python3 -m unittest discover -s tests -p test_local_rim.py
PYTHONPATH=scripts/experiments/recipe_hex python3 scripts/manual_atlas/local_rim.py build/rim
```

The full generator retains all 56 original rectangles including the
initial failed round (index 8), with transformed copies. It checks untouched
parents, prefix controls, interfaces, contact surfaces by polynomial
identity, tangencies, and an independent volume integral. The four named
parts add OCCT readbacks and small-radius controls. Retain all failed map
proofs: R0.25 on all four, R0.5 on the deep and historical parts, and the
0.25 × 0.25 historical bevel. The other tested sizes are not a guarantee
for arbitrary dimensions. No local insertion of the opening itself, outer
stock edge, partial chain, corner blend or spline offset is qualified.

## Volumetric field on the edited native body

A treated opening is no longer a product sweep. For the existing h0 recipe
problem (one full start clamp and one constant end traction), extract the
actual spans of every parent. Use the same homogeneous controls elevated
exactly to the maximum chart degree, at least three, in all three directions.
Refuse above degree five or 4,000,000 scalar element matrix entries in total.
Apply the job budget to the extracted span count, never to the geometry.
Canonicalise face orientation by the four distinct corners. Then require
**all** oriented homogeneous trace coefficients to agree and every non-design
face to have exactly one partner. Exact coefficient agreement gives identical
rational traces. Failure is not a new free surface. Assemble full spatial
Jacobians and gradients and integrate only the `end` regions for loading.
Archive the field, its basis tag and the digest of the extraction, not geometry.

This qualification uses C0 throughout, **not** the axial C1 space of a bare
sweep. It checks affine displacement and stress reproduction, opposite force
and reaction, independent removed volumes, 2U = external work, quadrature
orders 8 and 12, refusal of a damaged join and result readback. It is not
a local accuracy, stress continuity or efficiency comparison. Run with
`PYTHONPATH=scripts:scripts/experiments SCT_RIM_FULL=1 OPENBLAS_NUM_THREADS=1
python3 -m unittest discover -s tests -p test_rim_field.py` after building
the helpers above. The full qualification used `SCT_THB_DIRECT=mkl`.

For the separate offline alternative with one right triangular prism
between the same two protected joins, see [U1T](prism-insert.md).
No U1T output is written as a U1R revision.
