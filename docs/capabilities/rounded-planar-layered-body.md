# Capability · Lift a certified rounded section into a native body

## Admitted class

The operator accepts a nonempty connected rounded planar section that passes
`certify_rounded_planar_section`, a strictly increasing exact rational height
vector, and one material-occupancy bit for every block and adjacent height
interval. Each maximal contiguous run of occupied intervals in a planar block
becomes one trivariate parent. The current body format remains
`native_nurbs_body_v1`.

The section is expressed in its own XY frame and extruded in the positive Z
direction. The input may be translated, quarter-turned in plane, and uniformly
rescaled as long as exact controls remain in the current body storage range.
Axes may not be oblique in this version.

## Inputs and construction

`nurbs_body::layered_section::build` accepts typed rational blocks, rational
physical heights and the occupancy matrix. It reuses the whole-section proof
and merges consecutive occupied intervals within each planar block. The
resulting degree-one height spline retains every input height break as an
internal knot, so the geometry and all material transitions remain exact. The
axial knots are the exact affine normalization of each run's physical heights
to `[0, 1]`; the control points retain the physical z coordinates. This changes
the parameter scale, not the represented body.
Different blocks may have runs with different height ranges. Incidence is
derived from the extracted span faces: each shared patch must match exactly,
and unmatched span patches remain explicit boundary regions. The occupied-run
graph must be connected through those exact face patches; edge-only contact is
refused. Planar blocks are never merged or repartitioned.

`examples/build_rounded_layered_body.rs` reads the existing `blocks` and
`layers` audit documents exactly and writes current-format body JSON. It does
not emit STEP until the host import path is qualified for every admitted
boundary surface. The example's output label is `BODY_ASSEMBLED`; it does not
print a history-equivalence claim.

Free parent sides receive explicit generated section-cell provenance, including
the source interval range for each run. They do
not yet carry a verified one-to-one SolidCraft feature or B-rep face identity.
The constructor therefore does not certify that the supplied occupancy and
section match a SolidCraft history, and its result is not yet eligible for a
host-native CAD claim or automatic analysis admission. The archived histories
are references for the next history-correspondence capability, not trusted
inputs to this operator.

## Refusals

Refuse empty or malformed occupancy, mismatched matrix dimensions, nonpositive
height intervals, an uncertified planar section, a storage overflow, a
repeated or trace-incompatible interface patch, or a structurally invalid
assembled body. Partial coverage of a longer parent side is allowed only when
its extracted span patches are each classified exactly as interface or
boundary. Input is immutable on refusal. A removed block that leaves a valid
section is not detected as a history mismatch in this capability; that check
is still open and must not be reported as passed.

## Tolerance and regularity

No geometric tolerance or repair is used. Section coordinates and heights are
exact rationals. Each occupied run has positive height and inherits the
section block's strict planar Jacobian proof, giving a strict positive
trivariate Jacobian on every closed span. Every parent uses `[0, 1]` parameter
domains; its physical z coordinates remain exact in the controls and are
affine in the normalized axial knots. The assembled body proves exact trace
agreement on each shared span patch and structural side coverage. No
source-history correspondence, host B-rep agreement or solver admission is
implied. The current standalone column solver rejects exact partial-height
interface traces that do not cover the full common interval of their parent
pair; see
[`parent-run analysis admission`](../blockers/2027-01-01-parent-run-analysis-admission.md).

## Qualification

Qualify with at least 50 seeded one- and two-block sections containing single
and separated occupied runs, under translation, quarter-turn and uniform
scale, plus near-miss malformed, trace-mismatched or disconnected layer
inputs. Replay
the six public rounded-section fixtures and compare each resulting body volume
to the independent SolidCore values in the fixture README. Keep this as an
engineering regression; it is not a scientific convergence claim.

## Open continuation

The next capability must bind the generated body boundary regions and every
material cell to SolidCraft history. It must prove both directions of curve
coverage and cell occupancy, enforce the relative `APPROX` budget, and refuse
wrong histories, omitted holes, displaced holes and missing interior cells.
Until that exists, the current result is an assembled native body from a
supplied section, not a reconstruction certificate for the design.
