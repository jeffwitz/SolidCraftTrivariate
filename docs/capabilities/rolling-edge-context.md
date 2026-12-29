# Rolling edge contexts

Capability. Use the existing rolling operator on an audited wide complex.
Track the related native analysis adapters in this same ledger. Examples and their
similarity copies exercise predicates, they do not measure coverage.

| Public situation | Verdict | Reason |
|---|---|---|
| Long plate edge, R1, interior 2/5 to 3/5 | Accepted | Exact straight specialization and a common scaled injectivity witness |
| Same plate, entire edge | Accepted | Original end planes and owner lineages retained |
| Five-volume pocket stock, four exterior edges separately | Accepted | Two parents changed, three untouched, all eight interface records retained |
| Recess wall meeting the partial floor on the selected seam | Refused by the two-prism path | Requires the floor-chain path |
| Obround recess, one straight seed | Accepted | Line and arc continuation gives the same native body as the full floor operation |
| Three intersecting interior edges, common R1 | Accepted | Two incident straight floor chains identify one upright and a spherical return |
| R2 then R1 on incident floor chains | Accepted | One toroidal transition and an upright continuation |
| R1 then R2, disjoint vertex seeds or stale witnesses | Refused | Insufficient setback, absent incidence or wrong support |
| Three bevels on a box | Accepted | Identical native result to the trihedral constructor |
| Reloaded native R2 with verified prefix, then R1 | Accepted | Result identical to the ordered construction from the original complex |
| Reloaded prefix with edited face identity | Refused | Original replay differs from the active operand |
| Radius reaches opposite face | Refused | Insufficient clearance |
| Floor-rounded recess, two fixed walls, two pressures, total pull and gravity | Accepted | Reopening the embedded study preserves the active conditions and the summed reactions balance |
| No driving data, pressure on a fully fixed face or inconsistent translations | Refused | The native static study requires independent restraints and positive work |
| Box with a transverse through hole, including signed and scaled variants | Accepted | Parallel cylinder axes permit a common construction frame and world-space analysis |
| Transverse drill with two clamps, two pressures, pull and gravity | Accepted | Analytic volume, all force components and summed reactions checked in the design frame |
| Joined angle bracket with a transverse hole, reopened in FieldCraft | Accepted | Single output identity retained, clamped bore balances the end load |
| Changed or multiple output names in a regenerated join | Refused | Cannot verify a unique unchanged output |
| Named upper stock edge, four pocket uprights, then a bottom round | Accepted | Paired replay checks the world-frame support, pressure and reaction |
| Connected recess across two cap owners, separate recess depths and a cylindrical boss foot | Accepted | Exact support continuation, signed radial offset and common physical band heights |
| Two separated Cartesian bore directions on a block or bracket | Accepted | A clear planar stock section and exact rational trace coverage join the two complexes |
| Two perpendicular intersecting through cylinders inside a box | Accepted by [operation dispatch](operation-dispatch.md) | Exact equal-radius partition or synchronized profile graphs with distinct extrema |
| Oblique drill or terminal edge edit across frames | Refused | No qualified spatial construction for this combination |
| STEP alone as IGA input | Refused | Missing constructive history and trivariate maps |

The earlier rolling, loading and frame branches were integrated in
[kernel PR 385](https://github.com/jeffwitz/SolidCraftTrivariate/pull/385)
and [personal fork PR 5](https://github.com/jeffwitz/fieldcraft/pull/5).
For later capabilities use the sibling revision in the fork build script.
These command checks use the native parent solver. They establish neither
stress convergence nor host editing of the standalone rolling examples.

## Straight reduction

Use the section constructor on an interior interval and the whole constructor
on the entire edge. For a single trilinear box with constant weights, verify
all eight points, orthogonal chords and rational transverse lengths. Require
strictly positive radius smaller than both lengths. In the inward unit frame
the contact arc has normalized coordinates ((1-t)²,2t²)/(1+t²) relative to
the corner. Subtracting (1,1) gives squared norm one. The homogeneous factor
1-t/2 keeps endpoint gauges equal. Both trims are exact on the input.
Other stocks continue through the existing certified rolling equations.

For the section charts keep the original global proof or its composition with
one positive diagonal output scaling in the dual frame. The factors are upper
rational bounds for the three source chord lengths. Require one witness to
satisfy all strict inequalities across all cells and spans. A positive
diagonal scaling is invertible. No sampling or tolerance change is involved.
Require regular closed spans and verified seams. Analysis accuracy requires
separate evidence.

Run `cargo test --test rolling_context` and `cargo test --test whole_rolling -- --skip generated`.
The long plate variants include all three station axes, both signs, a cyclic
rotation, translation, scale change and an extended aspect ratio.

## Two parents incident on a straight edge

The same whole-edge call now follows an explicit, full interface at the
selection. Require two straight, normal, unit-domain, trilinear prisms,
complete exterior ends and walls, a convex right angle, rational lengths
and positive clearance. Reject ambiguous incidence, embedded edits,
insufficient setbacks and unproved maps. Additional unrelated parents and
partial interfaces away from the contact are allowed.

In the normal section let O be the corner, A and B the two far wall
endpoints, D the far end of the interior diagonal. The regular bilinear
sections are convex. Require both lengths and both inward projections of
D to exceed the radius. The two triangles OAD and ODB contain the setback
square together. The new arc lies inside that square. Split its homogeneous
polygon exactly and move the common seam endpoint to the split point.
The opposite rail is multiplied by the same denominator. This keeps its
parameterization unchanged, including any partial contacts. The untargeted
volumes and all interface records are unchanged. Only the two touched
parents acquire a new span, with a design label on each half of the arc.

Both regular extrusions are certified on closed spans. In section the two
new boundaries cancel on the shared seam and the positively oriented
outer loop bounds exactly the old region minus the corner. Winding number
one and positive local degree give a single cover of the retained section.
Extrusion preserves the two end planes. This local replacement assumes an
originally valid complex. Exact trace and orientation checks apply to the
entire result. No new analysis qualification is implied.

Reproduce with the rolling_context test. For a separate material check run
the wide_columns example on tests/regressions/rectangular_floor.export.json with output
prefix pocket and --placed. Then use the whole_fillets example with
`--step pocket.body.json column1/patch0_layer0 2 00 1 1 8 roll`. Against an
OCCT box minus the open recess, filleted independently at the outer edge,
STEP reimport yielded one valid solid and zero measured difference in each
direction. This check is diagnostic.

## Common selection API

Use `edge_ops::rolling::apply` on an immutable body. Choose Whole for a
complete edge, Chains for ordered floor treatments, Vertex for three
incident edges of a recess, BevelVertex for the existing three planar
setbacks, or History for persisted SolidCraft finishes. The host now calls
this same entry point. The specialized certificates and constructors remain
in place. No new recipe or serialized selection type is introduced.

A native chain starts with a floor feature, an index into the original
body's boundary list and an exact witness in world coordinates. Membership
and orientation are verified on the original supported spans. The chain
continues by matching position and oriented normal and stops at sharp
turns. Vertex requests additionally require a shared upright, perpendicular
terminal walls, full supported strips and a single right-angle meeting.
They create one operation and never expose an intermediate two-edge cut.
Intersecting ordered edits retain the original setback and cannot enlarge
the second radius. The existing compact-floor regularity checks include
declared isolated vertex zeros. No blanket IGA eligibility follows.

The rolling_context tests compare native output directly to round_floor
and trihedral. The existing compact_floor public_rolling_corner check
evaluates the sphere and torus independently in two poses. A separate OCCT
check on the public rectangular pocket applied all three R1 treatments
simultaneously, then tested an independent R2 followed by an incident R1.
Both native STEP files reloaded as one valid solid with no measured
material difference in either direction. A spherical convex exterior cap
on a general curved triple is outside this proof.

## Continue on an existing round

Pass the already rounded native body to `apply` with `Request::Continue`,
the original supported complex, its ordered strokes and the next stroke.
Wall indices and witnesses are relative to that original revision. Replay
constructs each prefix once. Immediately before the final stroke, require
exact equality with the supplied operand, including knots, parent data,
interfaces, ownership and metadata. No match by spatial proximity and no
recovery from the last successful prefix. On disagreement the call fails
without modifying any operand. The full-edge example also uses this
selection API.

The public case restores an R2 prefix from JSON, applies the neighboring R1
and compares against direct sequential construction. A changed label, a
reused operation or an oversized return must fail. The supported intersection
uses the existing exact compact floor construction. A lone rounded STEP
without the original complex and ordered strokes is insufficient.
