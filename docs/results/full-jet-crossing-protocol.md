# Claim freeze: whole-body fitted first-jet spline vs immersed THB

Freeze before mechanical measurement on `d9189bb0`. One known full CAD case,
`Ouverture-chanfrein-025.sc`, companion `5d015001…` from opening-bevel-fit,
including both spline cuts, outside R2 and 0.25 mm front opening bevel.
Require native source audit and retiled-hybrid 105-parent analysis copy
(feature ae8c9096…, auto 9b05d8d2…, job e9de39e8…; full digests in
mixed_c1/replay_star.py). Same material, base fixed and top traction. Keep
the 990-cell partition, 100 protected cells and all 2190 original contacts.
Do not insert the oblique geometry: the eight compact fields from the
first ring coincide across the changed split or vanish on its attachments;
pull them back to the original partition by their physical polynomials.

Test a signed physical tensor cubic per native cell, requiring the identical
polynomial across non-coordinate interfaces, and exact value and first-jet
conditions on axis-plane interfaces. Use the same physical axes as the CAD
export. Restriction via composition with the native rational geometry;
no external grid, cut leaves, MLS, Nitsche or stress recovery. Add the eight
compact crossing functions of the identified turn and ring, not 46 copies
of common polynomials. Check that they remain independent and clamp-free.
The space is fixed before scoring. Require pre-clamp physical quadratic
reproduction, positive integration determinants, zero base trace, finite
outputs and full free equilibrium. Rank deficiency or unresolved conditioning
is a failure, not license to tune the degree against stresses. Tensor Gauss
orders 10 and 14 on native cells; end loading order 16. Higher order primary.

Use the previously committed opening_bevel/check.py and independent STEP
NGSolve P5, archived immersed THB q6/q8 and FEM P4 control, metrics SHA256
c6a121c763e0617ee97f0910f9a5e1153793442dfc56f14214639b237c0d87f1 and
stress archive eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5.
Keep all 8896 XYZ and tensors held out of extraction, solve and parameter
selection; previous scores known, not a blind design. No missing probes.
Keep the retiled-hybrid gates: volume and area relative errors ≤0.1%,
half-work ≤1%, free relative residual and net imbalance <1e−8; relative VM
L² and peak discrepancy ≤5% on all four lines; correct dominant ends and
motion ≤0.75 mm on both half-mm lines. A 1 mm location reserved. Sample both
traces of every native contact at 4×4 Gauss points: position and displacement
gaps ≤1e−7 mm, tensor and traction jumps ≤1e−5 MPa. Require order sensitivity
<0.2% energy and <2% VM lines. Score both orders, retain failures. No claim
about global maxima, ideal unquantized geometry, bevel lip or other parts.

## Pre-solve rank finding and second freeze

The literal independent-addition arm above fails its required independence
check before stiffness assembly. The four masked axial cubics are themselves
piecewise Q3 (including their computed extensions). Test membership against
the actual contact constraints and prove independence of the other four
modulo Q3. The second arm uses a basis of **the same span**, dropping only
exact duplicates, not requiring a direct sum. Keep all other gates and orders
unchanged. This amendment follows polynomial inspection, before any full
mechanical measurement. Report the first failure regardless of the outcome.
