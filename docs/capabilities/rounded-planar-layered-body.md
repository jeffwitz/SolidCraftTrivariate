# Capability · Lift a certified rounded section into a native body

## Admitted class

The operator accepts a nonempty connected rounded planar section that passes
`certify_rounded_planar_section`, a strictly increasing exact rational height
vector, and one material-occupancy bit for every block and adjacent height
interval. Each occupied block-height pair becomes one trivariate parent.
The current body format remains `native_nurbs_body_v1`.

The section is expressed in its own XY frame and extruded in the positive Z
direction. The input may be translated, quarter-turned in plane, and uniformly
rescaled as long as exact controls remain in the current body storage range.
Axes may not be oblique in this version.

## Inputs and construction

`nurbs_body::layered_section::build` accepts typed rational blocks, rational
physical heights and the occupancy matrix. It reuses the whole-section proof,
lifts each occupied block over its interval, derives exact complete-face
incidence, and validates the resulting body structure and interface
coorientation. The occupied-cell graph must be connected by complete faces;
edge-only or disconnected contact is refused. It does not merge or repartition
cells.

`examples/build_rounded_layered_body.rs` reads the existing `blocks` and
`layers` audit documents exactly and writes current-format body JSON. It does
not emit STEP until the host import path is qualified for every admitted
boundary surface. The example's output label is `BODY_ASSEMBLED`; it does not
print a history-equivalence claim.

Free parent sides receive explicit generated section-cell provenance. They do
not yet carry a verified one-to-one SolidCraft feature or B-rep face identity.
The constructor therefore does not certify that the supplied occupancy and
section match a SolidCraft history, and its result is not yet eligible for a
host-native CAD claim or automatic analysis admission. The archived histories
are references for the next history-correspondence capability, not trusted
inputs to this operator.

## Refusals

Refuse empty or malformed occupancy, mismatched matrix dimensions, nonpositive
height intervals, an uncertified planar section, a storage overflow, a
partial/repeated parent interface, or a structurally invalid assembled body.
Input is immutable on refusal. A removed block that leaves a valid section is
not detected as a history mismatch in this capability; that check is still
open and must not be reported as passed.

## Tolerance and regularity

No geometric tolerance or repair is used. Section coordinates and heights are
exact rationals. Each extrusion has a positive Z interval and inherits the
section block's strict planar Jacobian proof, giving a strict positive
trivariate Jacobian on the closed cell. The assembled body proves exact
complete-face traces and structural side coverage. No source-history
correspondence or host B-rep agreement is implied.

## Qualification

Qualify with at least 50 seeded one- and two-block sections under translation,
quarter-turn and uniform scale, plus near-miss malformed or disconnected layer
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
