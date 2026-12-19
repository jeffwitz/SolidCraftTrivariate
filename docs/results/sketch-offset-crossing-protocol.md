# Claim freeze — full service load, paired sketch-offset enrichment

Before measurement on 39789273. Single previously studied opening-bevel-fit
case, no blind-design or other-part inference. Reuse its inputs.zip, feature
5d015001… and job e9de39e8… (full hashes in inputs.sha256). Geometry from
section and edits only. Integrate the ideal polynomial extrusions by disjoint
material intervals: subtract the bore, blind side sweep to its floor, full
entrance chamfer via tangent offsets and outside top round via nested inset
rectangles. No previous cell partition. Compare to the archived independent
STEP P5, not a new FEM of these ideal tools. Require positive intervals,
finite outputs and check the chamfer volume separately (within 0.1% of the
archived ideal). This is numerical geometry, not a new certified CAD body.

Use the job's full bottom clamp, top vector traction and isotropic material.
Compare the SAME C1 physical quadratic tensor spline cut bulk, alone and
with additive fitted cubic offset splines around both lateral projection
turns. This is a hybrid, not pure fitted IGA. Bulk uniform intervals per
axis = ceil(length / 3 mm); double resolution on intervals whose midpoint
lies within 5 mm of either lateral extremum coordinate on X or Z. Remove
zero/tiny support functions by relative diagonal <1e-11, same active set
for both arms. Turn sections use the prior radial construction with 1 mm
normal guide limit, 16 angular intervals per flank, 8 radial. Adapt right
turn by half turn in section, terminate before the next projection event.
Use compact modes on the first four radial rows, zero value and first jet
at angular ports including the authored kink. Cubic depth splines from end
of chamfer to first safe bore hull depth on the crossing side or blind floor
on clear side, ceil(length / 3 mm) intervals, zero first jets on both ends.
No external loads on the added field. Same bulk operator for both arms,
Galerkin cross and self terms integrated on the added supports only. No
MLS, coefficient fitting to FEM, stress recovery or THB. Orders 6 and 9,
higher primary, exact polynomial line integration allowed; subdivide at
knots and geometry events, oversample the cross terms. No retuning after
scores. If numerical failures, record them before any separate amendment.

Use opening-bevel-fit/metrics.json c6a121c7… and stresses.npz eacd1565…
(full-jet-crossing-protocol hashes), all 8896 XYZ/P5 tensors, four original
profiles with no missing stations. Prior results, positions and energy
already known, not blind. Do not use station arrays or reference field to
construct or solve. A 1 mm peak location remains reserved. Use unchanged
wall_fem/compare.score and opening_bevel sensitivity. Recheck raw values
from principal stresses. Keep both orders and failed gates: volume and area
relative error <=0.1%, half-work <=1%, free relative residual and net
force imbalance <1e-8, VM line L2 and peak errors <=5%, correct end and
motion <=0.75 mm at both 0.5 mm lines. Sensitivity <0.2% energy and <2%
VM lines. On the new spline contacts require sampled displacement gaps
<=1e-7 mm and tensor/traction jumps <=1e-5 MPa; sample all angular, radial
and axial breaks of each fitted support including zero extensions. The
bulk is one global C1 field. Compare absolute half-work error and each VM
line error to paired bulk, plus archived immersed THB q8 and fitted jets
q14 as context only, NOT equal cost. Report any regressions. No continuum
peak or service qualification follows from a known-case pass.
