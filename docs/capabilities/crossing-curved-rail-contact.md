# Exact moving contact of a lateral profile and a cylindrical wall

In the orthonormal frame of a pocket, take a radius R, center (cx,cy),
and two rational Bézier spans with homogeneous section controls (Y,Z,W).
The cutter extrudes along x. The spans must increase in height and remain
in strict left-to-right order inside |Y/W−cy|<R. Opposite degrees may
differ. The normalized Z and W controls must agree after degree elevation
and constant gauge normalization. Positive Bernstein bounds certify height
monotonicity, separation, the open semicircle, and positive output weights.

`circular_crossing_rails` lifts each span to a shared 3D curve. In the
input parameter it checks whether S=(RW)²−(Y−cyW)² is a polynomial square.
For S=H² with certified positive H, the output control functions represent
(cxW−H,Y,Z,W). Thus the cylinder and the swept cutter evaluate to exactly
the same physical point at each parameter. This identity is algebraic on the
whole span. No additional error tolerance or numerical root fit is used.
Frame rotation and translation transport the homogeneous vectors; units
are millimeters on quantized inputs. Each span is regular since z increases
strictly. No volume regularity or analysis status is implied by this curve
certificate. Separate spans need independent endpoint/interface checks.

A failed square or positivity certificate leaves a prototype refusal. Some
curves may become rational under a different common parameter. This
predicate concerns the supplied parameter; it does not prove a global
impossibility.

## Native floor and fillet witness

The stock sidecar has SHA-256
`387969dc689b57855d63afab5b46a23c69ef919e1697262d19ff4b6b07350eae`.
It carries the original native radius-1 pocket, centered at (4,4),
flat floor z=3.75, and its opening fillet on the upper face z=5.25.
The closed [cutter section](../../tests/regressions/transverse_profile/crossing_curved_rails.json)
uses a pair of rational cubics and two closing segments. It lies on the
x=0 stock face in the original (−y,+z) sketch frame. For 0≤u≤1, set

    t = 1/4 + u/12,  z = 3.5 + 0.75 u
    y = 4 ± 2t/(1+t²),  x_contact = 4 − (1−t²)/(1+t²).

The requested depth is 4 mm. The ideal crossing, including its endpoint at
the old floor u=1/3, is rational in the *original cutter parameter*. The
original floor and fillet are kept. Running the actual profile against the
unchanged sidecar with `set_transverse_profile` on the A/B body implementation
at `f40e88c1` returns `transverse_profile_no_certified_separator`.
No curved Boolean or GUI capability is published from this rail experiment.
Run `cargo test --profile iter --locked --offline --test transverse_curved_rails`
for both rail identities, 50 transformed/parameter-varied curves and refusals.

## Why monotone rails alone do not ensure a rational seam

In the same height interval take a side whose offset from cy is
q(u)=3/8+(u+u²)/16. This strictly increasing quadratic stays strictly inside
the radius-1 cylinder. A rational parametrization of the intersection would
parametrize w²=1−q(u)² because z is affine in u. The quartic has four simple
complex roots: q−1 and q+1 have no shared root, and the sole critical value
q(−1/2)=23/64 differs from ±1. The smooth projective double cover thus has
genus one. It admits no nonconstant rational parametrization even after a
rational change of parameter. The straight closing sections and synchronized
monotone opposing rails do not remove this obstruction. A certified 3D
approximation over the full seam is a separate capability.

## Next volumetric construction

The historical `nurbs_cross::build_cross` synchronizes four full graph
profiles along one ordinate; it degree-elevates/restricts them to common
intervals and requires equal homogeneous ordinate/weight coefficients.
Its chart rows describe the supplied full extrusions. It does not import an
active floor at an intermediate height or a filleted native operand.

The A/B wall-and-floor constructor instead builds one planar partition and
extrudes its same sectors between event heights. A rectangle has stationary
circle contacts in this stack. Here both circle contacts move before and
after reaching the old floor. Below z=3.75 the disk within the cylinder
contains material except where the lateral tool has removed it; immediately
above z=3.75 that disk is void. At the floor, the changing circle traces
must end on the same restricted floor arcs as the surviving disk sectors.

The primitive supplies those moving end curves. The missing cells require
arc-swept **volumes**, including the disk portions below the old floor and
outer sectors above and below it. A stack of independently extruded planar
slices cannot yield that geometry. At the cut roof the new arrangement must
reconnect *exactly* to the intact native upper wall and opening fillet.
Interfaces, volume coverage and Jacobians of these new volumes are still
unqualified. Until they pass, the CAD operation retains its existing atomic
refusal for the witness.
