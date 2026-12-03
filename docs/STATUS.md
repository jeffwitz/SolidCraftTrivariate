# Project status

## Side sketch on edited NURBS stock (2026-12-03)

On the twelve-parent stock, sketch F5 is attached to F3:face:18. Its cubic
fit spline and closing line form a valid contour across two parent faces.
The plugin identifies this operand before rectangular-stock reconstruction
and reports the requested depth and attachment. The native side pocket
remains open. Independent CAD subtraction on a copy gives 143.94334299 mm³
removed at 1 mm and 1660.98082699 mm³ at 12 mm. At the latter depth the
new pocket meets the existing opening. These are reference results only.
A native 1 mm pocket using the captured profile on rectangular comparison
stock exports as one closed, valid solid with a measured loss of
143.943342985 mm³. On the actual stock the sector seam shifts by 0.495 mm
between the entrance and pocket floor, requiring a new shared floor chart.
Desktop calls at both depths retained the selection, Undo state, timeline and
operand. The [reproduction and missing construction](blockers/2026-12-03-spline-pocket-on-treated-side.md) describe the two intersected parent faces.

## Adjacent exterior chamfers (2026-12-03)

The picked lower side edge ends at a preceding 0.25 mm front chamfer.
A 1 mm native chamfer now trims both bevel planes at their intersection.
The additional removal is exactly 7669/384 mm³. All twelve NURBS parents
and the earlier spline treatments survive. Independent STEP readback gives
one valid solid and agrees with a separate half-space cut of the original
STEP. The SolidCraft 0.52 desktop transaction took 88 s and passed 636
material probes, undo/redo and save/reopen. The replacement regression
resizes the first chamfer to 0.5 mm and verifies the incremental volume
including the changed overlap with the following treatment.

## Native straight stock edge after two aperture treatments (2026-12-03)

On the captured stock, two contiguous lower exterior coedges project to the
same cap/lateral design edge. Its full length is 40 mm. Native symmetric
chamfer and fillet operations at 1 mm preserve the upper spline fillet and
lower spline chamfer, all twelve parent identities, and oriented interfaces.
Independent STEP readback finds one valid solid in each case, with volumes of
17114.61743168 and 17126.03335812 mm³ respectively. The 2 mm native fillet
removes 34.33629386 mm³. On two independent copies in SolidCraft 0.52,
the 1 mm operations each passed 85 material probes, undo/redo and
save/reopen. The fillet took 64.36 s and the chamfer 63.81 s. Scope
and admission criteria are in the
[embedded-edge contract](capabilities/embedded-edge-treatments.md).

## Desktop selection after a native treatment (2026-12-03)

SolidCraft 0.52 retained an old aperture click at index 14 after replacing
the import. That index then referred to an exterior edge. A successful
edge treatment now clears the transient selection after the timeline edit.
In the earlier upper-perimeter selection, the two exterior spans belong to
the intersection of two distinct perimeter fillets. A further native
treatment of this junction remains unsupported. Its [reference geometry and
endpoint decision](blockers/2026-12-03-perimeter-fillet-junction.md) are recorded.

## Native symmetric chamfer on a spline opening (2026-12-03)

On the captured stock with an existing 1 mm upper fillet, the six lower
rim picks now admit a native symmetric 1 mm chamfer. The desktop operation
took 63 seconds, retained the twelve parent identities, and reproduced the
expected removal of 23.87552366 mm³ from the stored controls. The 48 material
probes, unchanged bounding box, undo/redo and save/reopen passed in
SolidCraft 0.52. The same six picks at 2 mm took 65 seconds and removed
99.69094701 mm³. Independent OCCT read the upper-fillet/lower-chamfer
1 mm STEP as one valid solid of volume 17134.61743168 mm³.
The profile uses equal setbacks and a straight meridian.
The [opening treatment contract](capabilities/embedded-edge-treatments.md)
specifies the admissible parent layout.

## Opposing spline opening rims (2026-12-03)

On the captured stock, the six selected bottom edges resolve to one closed
cap/through-wall crease on the already edited native body. With the upper
fillet at 1 mm, adding a lower fillet at 1 or 2 mm keeps the twelve parent
identities and all six upper parents byte-identical. Independent OCCT
readback gives one valid solid at each radius, with volumes of
17148.39377605 and 17116.89148136 mm³ respectively. In SolidCraft 0.52,
selecting the six bottom segments and applying 2 mm took 83 seconds.
The 48 material probes, bounding box, undo/redo and save/reopen passed.
The two treatments
operate on disjoint parent layers; interacting edits within a single parent
are outside this construction.

## Native upper spline-opening fillet on previously rounded stock (2026-12-03)

On the captured stock, one verified host edge selects the entire upper spline
opening. At 0.25 mm the native operation keeps all twelve NURBS parent IDs
and edits six parents. Independent stored-contour integration predicts a
loss of 0.61708844665 mm³. SolidCraft 0.52 measured 17168.592134631956 mm³
before and 17167.975046185307 mm³ after the edit. The exported STEP passed
an independent OCCT check (one valid solid, 17167.975046183987 mm³).
Twenty-four material probes distinguished the two rims. Desktop undo, redo
and save/reopen reproduced the measured states and the remaining native
import. Application and first measurement took 27.48 s in the standard
30-second guest profile on this machine. Geometric evidence is limited
to this through-opening workflow. Intersecting blends, arbitrary subsequent
edits to this layout and analysis admission remain open. See the
[embedded-edge contract](capabilities/embedded-edge-treatments.md).

The same upper rim accepts 1 and 2 mm. At 2 mm the contact reaches the
lower interface exactly; the twelve parent identities are preserved.
SolidCraft measured 17158.49295530 and 17126.99066039 mm³ respectively.
At both sizes the desktop material probes, undo/redo and save/reopen passed.
The 1→2 mm replacement via the upper contact and 2→1 mm via the lower
contact each took about 49 seconds in SolidCraft with the isolated 120 s /
500 billion instruction profile. Both reproduced the direct construction's
volume and passed desktop undo/redo. Selection verifies the tessellated
curve against the coedge of the exact imported face pair.
OCCT read the 2 mm STEP as one valid solid (17126.99066018 mm³).
A 3 mm request still needs cross-layer support on this part.

## Native-only SolidCraft plugin (2026-12-03)

The desktop chamfer-foot repair and the host fillets and chamfers on the
user's test parallelepiped were B-rep operations. They supply no evidence
for a trivariate treatment. The plugin refuses host-derived bodies and
operations for which the kernel cannot construct the complete solid.
Every solid publication checks the embedded volume against the STEP DATA
sent to the host. The manifest, package check and guarded command adapter
enforce the kernel boundary. External historical documents may still contain
host features. The mixed curved junction remains open in the native kernel.

The SolidCraft 0.52 desktop guard exercised a native vertical chamfer,
replacement by a fillet, undo/redo and reopen. Independent replay reproduced
the saved displayed boundary. Substituting sharp geometry under a genuine
fillet payload failed the guard. On a derived body both ribbon commands
refused without changing history or volume. The saved-file check also refused
the previous chamfer-foot repair (nine contributing features on Bloc test).
The archived package and the guarded build share four outstanding case failures:
two older bracket treatments lack lineage; two older sketch/extrusion scenarios
reject the current host sketch fields. These cases are outside this validation.

## Picking an intersection between two blend faces (2026-12-03)

On the captured host body the edge table returned chord metrics for a
curved intersection. The host derivative query reported nonzero curvature.
The plugin now checks straight-line distance when the two incident faces
establish a transverse plane intersection. Blend face names containing
nested edge pairs are resolved as complete names.

## Desktop undo and redo (2026-12-03)

On the reported host Boolean cut, the corrected upper opening fillet had
been opened as a finished document with an empty geometry undo history.
Applying the 2 mm fillet from the preceding geometry in the visible session
restored 21292.451503 mm³ on undo and 21255.918617 mm³ on redo, with both
feature histories restored exactly. The desktop edge workflow now checks
undo and redo around each accepted blend or extrusion it exercises.

## SolidCraft through-cut rim selection (2026-12-03)

Host fillet and chamfer picks now check the click against each named incident
planar face before submitting the edge index. This catches disagreement between
the two rims of an extruded spline even when they coincide in plan view.
The host timeline on the reported body recorded the lower rim. The original
click was unavailable from that timeline.

## Successive native and host edge treatments (2026-12-03)

On a rectangular plate with a previous full-cap round or bevel, the opposite
Cartesian cap can be treated while the prior band and its lineage are retained.
The far cap must have a single affine support isolated from the other cells
by its back plane. The support depth and in-plane clearance bound the size.
The stored-net rectangular-band certificate recognizes regular interior
sections and their single boundary Jacobian zero after transverse cuts.

SolidCraft reopened a plate with a 2 mm top round followed by a 0.25 mm
bottom perimeter chamfer, and another with a 0.25 mm bottom single-edge
fillet. Both preserved the first history entry and matched the independent
volume calculation. The native route stores successive edits on the same
timeline import. On a derived body, an active SolidCraft chamfer or fillet
at its tip identifies its existing host-only status on reopen.

A through-cut from an attached sketch now preserves an audited rectangular
stock with a previous full-cap round. SolidCraft 0.52.0 reopened the native
result with the original import and sketch preserved. On the desktop spline
example the resulting volume was 17121.833319 mm³. Selecting the complete
opposite outer rim of the perforated plate then applies a native fillet or
chamfer. The desktop regression reopened the 0.25 mm chamfer and verified
all three chronological history entries, the original sketch, and the final
volume against the independent bevel integral.

On a smooth cubic through-cut in previously rounded stock, six per-span
offset certificates passed. The coupled rim volume remains open on both caps.
See the [kernel reproduction](blockers/2026-12-03-rounded-stock-spline-cut-lip.md).

## SolidCraft rectangular cap treatments (2026-12-03)

On a sharp native single-cell Cartesian extrusion, selecting the complete
four-edge perimeter of a rectangular cap applies a symmetric chamfer or
constant-radius fillet with four mitres in one transaction. Each resulting
face has explicit lineage.
This uses the block-complex compatibility representation; the operation
history retains the source and reconstructs the two cap spans on replay.
Partial perimeters and multiblock rims remain outside this route.
Vertical embedded-parent edits retain their existing construction.

SolidCraft 0.52.0 reopened all three workflows on separate copies of
the 40 × 40 × 12 mm plate. The four-edge 2 mm chamfer gave 18,890.6667 mm³.
The four-edge 2 mm fillet matched its analytic volume of 19,065.7227 mm³
within 0.001 mm³ after reopening.
A 0.25 mm chamfer followed by an opposite 2 mm chamfer gave 19,118.75 mm³.
The opposite chamfer crosses one existing axial support interface. The desktop
regression checks each volume and persisted operand, and verifies that a
partial perimeter refusal leaves the timeline import unchanged.

## SolidCraft ribbon selection correction (2026-12-03)

Native single-edge requests use the selected semantic chain for legacy and
persistent-parent bodies. The host blend's default tangent-follow option
previously reached the native cap-edge path and refused a single straight
top edge. Multiple host segments may identify one complete design edge;
a selection spanning separate design edges normally asks for individual picks.
The four edges of one rectangular cap on a sharp single-cell Cartesian import
now resolve to one native perimeter chamfer. The checked 40 × 40 × 12 mm
upper cap at 2 mm retains 18,890⅔ mm³, all retained face lineages and
four distinct treatment faces. The opposite cap remains classifiable.
This is the legacy block-complex serialization with two spans.
The complete plugin unit suite passed (25 tests). With the default tangent
box checked, SolidCraft 0.52.0 chamfered and filleted the selected 40 mm
top edge on separate copies of the original 40 × 40 × 12 mm plate. After
reopening, the host volumes were 19,198.75 and 19,199.463495408476 mm³ at
0.25 mm. Both matched the analytic volumes. The rectangular vertical
edit, replacement, save/reopen and refusal sequence also passed.

On a previously treated block-complex operand, a symmetric straight cap
chamfer can cross one existing rectangular support layer. The two affected
cells retain their identities. The earlier opposite bevel remains untouched.
The wall depth and available cap width still bound the requested size.

## Persistent vertical edges and pocket-floor termination (2026-12-03)

On a prepared straight extrusion edge, the requested setbacks determine the
chamfer contacts. Replacement reconstructs the affected parents from their
reference while preserving their identities, protected maps and neighboring
operations. The knot vectors may adapt. The reduced integration sweep ran
in 49.25 seconds; the complete seven-size sweep also passed.

A straight orthogonal reentrant edge can now terminate at the planar floor
of the qualified rectangular blind pocket. Chamfer and fillet transfer the
face traces on a common exact knot partition, including breakpoints supplied
by either side. The two-radius fillet test compares replacement against
direct construction and replays the saved operand. The chamfer test also
checks an oversized request leaves the previous operand intact. Both
check signed material volume independently. The branch-B exploratory run accepted six of twelve composed pockets;
the six two-hole variants refused atomically with `LineageUnavailable`.
Its public plate corpus accepted 200 transactions on 50 bodies.

The knot-closure counter measures insertions propagated outside the selected
fold parents. The affected-parent list includes the fold and its edited
supports. The preparation tests compare the six rational boundary maps of
each floor parent and its material volume. Subsequent independent exterior
edits must preserve the prepared floor-parent bytes.

## SolidCraft vertical-edge trial (2026-12-03)

The plugin routes one exact
extrusion-parallel crease from a strict-lineage source to native preparation
and `treat_edges`. It replays the authoritative native parent body before
serving the grouped host view and reconciling its current STEP import. The
two live import-face handles constrain the physical edge verification. A
treated contact resolves the same original face-pair key, including after
replacement. The existing STEP-in-feature comments carry the audited operand.
See the [SolidCraft adapter contract](capabilities/solidcraft-embedded-vertical-edges.md).

SolidCraft 0.52.0, installed component, default 30 s guest ceiling:
the rectangular plate passes the desktop command sequence through chamfer,
an independent fillet, replacement, exact save/reopen, unchanged state on a
100 mm refusal, and a valid edit after reopen. The five native parent IDs
stay constant and the independently edited parent compares byte-for-byte.
A separate hands-on viewport run used the actual ribbon to select a sharp
edge, chamfer, select a current contact edge and replace it by a fillet on
the same two original walls. The initial (through-bored) stress case hit
the default 30 s guest ceiling before publishing an edit. On the final
integration component at `df5997c`, installed SolidCraft completes the
same through-bore sequence at a 120 s guest ceiling in its dedicated
profile, with 44 stable parents and exact refusal/reopen state. A separate
launch opens that treated operand and confirms the effective host budget
and the installed component SHA-256. A direct click on the rounded
contact after reopening the rectangular ribbon example also resolves its
current exact host edge. The separate L-profile example is qualified
through Build Recipe and save, at 4,000 mm³. The workstation packages,
profiles, source and edited examples, launch scripts and French notice
are delivered. The standard SolidCraft profile remains open on the
editable sharp rectangle at 30 s. CI remains manual.

### Integration checks

All four affected release test files passed on the combined kernel. The
complete public suite accepted all 200 transactions on 50 perforated plates.
The separate exploratory pocket run within that suite recorded six accepted
and six atomic `LineageUnavailable` refusals. The prepared, untargeted floor
parents compare byte-for-byte before and after independent exterior edits.

| Local command | Measured result |
|---|---|
| `cargo test --release --locked --offline --test embedded_edge_multilayer` (target in a multi-target invocation) | 4 passed in 192.96 s of test execution |
| `cargo test --release --locked --offline --no-fail-fast --test embedded_edge_operations --test embedded_edge_terminations --test nurbs_fold_edit` | 13 + 8 + 5 passed, 1 manual sweep skipped; 1,453.46 s wall |
| `cargo test --locked --offline --manifest-path plugins/solidcraft-trivariate/Cargo.toml` | 24 passed in 0.08 s; 88.10 s including compilation |
| `make check-integration CARGO_DEV_TARGET_DIR=/tmp/sct-reentrant-chamfer/target` at `14d3862` | Passed in 509.56 s including the cold build; reduced sweep 49.25 s |
| `cargo test --release --locked --offline --test embedded_edge_operations vertical_edge_operation_sweep_full -- --ignored --exact` at `14d3862` | Passed in 908.28 s of test execution |

The root format check passes. The separate plugin format check reports a
pre-existing line wrap in the unchanged FieldCraft bridge. The packaged
component was built from `df5997c`; its kernel, plugin and Cargo inputs
match this delivery. See the [desktop trial](cad/embedded-edge-operations/essai-solidcraft.fr.md)
and [desktop evidence](cad/embedded-edge-operations/solidcraft-desktop-rectangle.json).

## Current integrated state: persistent NURBS parents (2026-12-02)

The owner-approved persistent-parent and embedded-edge implementation from
`codex/nurbs-curved-edge-treatments` at
`5d088b499e4a7d591685c03d26475d7d3e3aaede` is integrated into `main`. The
canonical editable representation for this route is `native_nurbs_body_v1`
with exact knot vectors, parent controls, interfaces and design-boundary
lineage; `embedded_nurbs_operand_v1` records the preparation source and replays
edits. Bezier cells are temporary views for construction, audit, evaluation
and STEP interchange. Knot insertion and treatment edits do not persist a
growing cell partition.

The integrated treatment class is prepared straight extrusion-parallel design
edges on the qualified prism families, including repeated edits and
replacement while preserving the persistent parent set. The current rectangular floor termination uses
coupled support edits as
described above. Curved terminations, multiply connected floor caps and
intersecting treatments remain outside this class.

Verified during integration: `cargo fmt --all -- --check` passes, and
`make check-embedded-edges` passes with 407 library tests and 54 targeted
integration tests. `make check-published-geometry` passes: 68 gallery models,
38 parity checks and 240 recipe replays. The full `make check` was stopped at
the owner's request while `tests/curved_skeleton.rs` was running; it has no
final pass/fail result in this integration. CI remains manual.

## Validation cadence (2026-12-02)

Routine development now uses four explicit levels: `make check-dev` (T0,
under 15 seconds warm), `make check-fast` (T1, under 60 seconds warm),
`make check-integration` (T2, under three minutes warm) and the explicit
`make check-full` (T3 qualification). `make check` is the T2 compatibility
alias. Large generated corpora, 50-case families, long transaction sequences,
240 historical recipe replays, exhaustive STEP oracles and mechanical
convergence remain available at T3; they are not routine commit gates.

The recorded integration evidence above remains valid for its exact tree and
configuration. The later full `make check` was interrupted by the owner and
has no result. Successful command receipts are shared by linked worktrees
only when the source content, command, toolchain, dependency/configuration
fingerprint and relevant environment are identical. Each geometric
operation still runs its own kernel validity checks; the new cadence changes
software test frequency, not geometric acceptance criteria. See
[`docs/validation.md`](validation.md) for targets, cache behavior and timing
evidence. The final local measurement sums to 14.39 seconds across successful
T0–T2 steps (warm receipts); `cargo-nextest` is unavailable here, so per-test
top-20 profiling remains open for a future T3 refresh. No owner decision is
needed for routine development.

## Construction reference guide (2026-12-03)

The illustrated [construction philosophy](rtd/reference/kernel-philosophy.rst)
introduces the native model. The reference chapters cover persistent parents,
exact interfaces, embedded-edge preparation and editing, pocket-floor
coupling, rational arithmetic, proof obligations and figure maintenance.

Branch `codex/night-kernel-guide` preserves the guide and local documentation
tooling from `codex/kernel-construction-guide` at `b19c2db`. Nine figures are
generated from tracked sources. Use `make docs-figures` to regenerate them,
`make check-docs-figures` to check freshness, and `make docs` to build the
manual and API reference. With prepared inputs, `make docs-html` provides the
short Sphinx and navigation check loop.

The guide describes the adaptive vertical edits and rectangular floor fillet
from the combined review at `b78ea3c` and the propagation-only knot counter
from `cd185bd`. See [embedded edges](rtd/reference/embedded-edges.rst) and
[pocket-floor terminations](rtd/reference/pocket-terminations.rst) for the
geometry contract and refusal scope, and the
[SolidCraft reference](rtd/reference/solidcraft-plugin.rst) for the host
adapter contract. It explains the exact oriented common knot partition
from the trace candidate at `96a7c35`, where the named rectangular
chamfer passes the public coverage, exact interfaces, material-volume,
replay and atomic oversize refusal checks. Its two-radius fillet test
compares replacement with the exact direct-edit parents and independently
checks the signed volume delta. The plugin section includes the
single-edge route and desktop smoke procedure from `9744236`. SolidCraft
0.52.0 viewport picks on the sharp through-bored plate identified the
vertical edge and both incident import faces. The integrated WASM from
`df5997c` passes the complete rectangular desktop flow, including
replacement, save/reopen, byte-identical oversize refusal and an edit after
reopen. The isolated desktop command run took 19.40 seconds. Separate
native ribbon clicks applied a chamfer and replaced it by a fillet with
the same edge key and five parent IDs.

On the guide worktree, `make check-docs-figures` verified all nine generated
figures. `make docs` with Sphinx 9.1.0 built the CLI catalogue and strict
Rust API reference and checked 33 manual pages, 162 local targets and the
internal anchors. The cold local build took 360.36 seconds. CI remains
manual.



## Integrated capability record: embedded edges (2026-12-01)

The owner authorized the supplied embedded-edge specification on
`codex/nurbs-curved-edge-treatments`, continuing published `1139d70`, and the
result is now integrated into `main` as recorded above.
Read the [decision](decisions/2026-12-01-embedded-sharp-edges.md),
[embedded-edge capability](capabilities/embedded-edge-treatments.md) and
[native-parent contract](capabilities/native-nurbs-volumes.md). The first
treatment gate concerns prepared extrusion-parallel edges. Authoritative
NURBS parents, exact knot operations, partial-interface comparison, semantic
census, regular folded templates, axial preparation and parent-preserving
public treatments are implemented in `main`. Read the
[integration report](cad/embedded-edge-operations/validation.md) for the exact
admitted class, evidence, reproduction commands and repository gate results.

The census covers 80 sources. Native preparation passes 50 generated plates,
all 30 named sources and 50 generated pocket columns. Fifty public plate
workflows pass 200 transactions (three distinct edges followed by replacement).
The named plate keeps 44 prepared parents throughout; its canonical envelope
grows from 95,636 to 99,418 bytes. The single-cell rectangle keeps five parents.
Fifteen independent STEP rereads cover the five named workflow states.

The 12 public pocket witnesses admit exterior through-layer edits, retain
their actual floor endpoint and refuse uncoupled concave floor terminations
as `InteractionWithFeature`. Coordinated preparation is not a termination
operator. The [L6/Q12 design note](plans/2026-12-01-embedded-edge-terminations.md)
compares regular corner parents with prepared singular-boundary layouts. On
2026-12-02 the owner approved the W/F/R disposition for a straight orthogonal
concave edge terminating at a planar pocket floor. This approves that local
construction candidate; the isolated branch now also has a first public
transaction for one rectangular blind-pocket class, described below.
The focused L6a pocket-floor termination exploration starts from
`c95d74d14050c5906b950b5f3009fde872c738b8`. Jalon A is limited to a local
W+F+R witness and certified lower connection. A four-parent synthetic
orthogonal witness now constructs a degree-one chamfer, proves the section
partition throughout the lower blend, preserves the lower union volume exactly
and verifies the upper stored-volume gain. The shared fillet profile is split
exactly into two rational conic spans and passes a polynomial circle-identity
check. A synthetic fillet W/F/R parent now also passes exact interface and
section-separation proofs; its stored upper-parent controls prove the quarter
circle and bound the analytic volume change with a rational Machin interval.
The focused witness checks exact adjacent-rail orientation and Bernstein
cones, vertex fans, a fixed simple rectangular boundary and the complete W/F/R
partition. Q12 approval is limited to this W/F/R layout and edge class. The
branch adds a geometry-neutral basis pass to the two support parents and their
pocket-floor parent when one unique cap side is linked by exact interfaces to
the matching `pocket_floor` lineage. It elevates tangent degrees and inserts
exact contact knots `1/2` and `3/2` in the support parents, propagating each
knot through a partial support-floor interface only when it lies strictly
inside that interface domain. On the focused rectangular pocket, contact knot
`1/2` maps through partial floor trace `[3/4,1]` to `7/8`; the reciprocal map
and all eight interface orientations are tested. The real-pocket public test
now passes one fillet transaction on a single rectangular blind pocket without
holes: unchanged persistent parent IDs/count, exact fold-to-floor co-edge,
independent volume oracle, exact operand replay, 11 persistent knot insertions
observed in the run report, and an order-one boundary singular stratum with
its extracted Bezier span domain. Runtime coverage is limited to this one-loop
polygonal case;
replacement, radius changes and disjoint concurrent edits remain open. This
branch result is not yet integrated into `main` and does not qualify the
SolidCraft plugin. Three chamfer formulations tested on the fixed symmetric
blind-pocket witness are refused by the strict Jacobian certificate with a
negative corner determinant; only the fillet currently passes the public
floor-termination path. Chamfer construction remains WIP and is not admitted.
The 12-pocket T3 workflow now checks accepted floor transactions or atomic
typed refusals rather than assuming every floor edit is unsupported; that
workflow has not been rerun on this branch.
The active development gates are
`make check-dev`, `make check-fast`, `make check-integration` (`make check` is
its compatibility alias), and `make check-full`; routine work runs only the
relevant short checks. Per-operation certificates and exact interface checks
remain mandatory. See
[`docs/cad/embedded-edge-operations/termination-l6a.md`](cad/embedded-edge-operations/termination-l6a.md).
The native operand and STEP view have an explicit
[format record](decisions/2026-12-01-native-nurbs-body-format.md).

Variant B is the default for folded inner sides; exact knot removal supplies
variant A when the entire parent permits it. Chamfers use degree two. D4
remains in force; this new regular-map construction has an empty singular set.
Top/bottom edges, arbitrary curved chains, vertex templates and host replacement
follow their own gates. Initial pocket preparation is not compactness-optimal
(9 source cells to 65 parents; 62 to 190 on the two-hole pocket). The L8
thin-triangle/radius objective is not claimed. Existing persisted-Bezier paths
are frozen for extension and retained for compatibility. CI remains manual.

Archived source-branch verification snapshot (2026-12-01): this task started from `main` at
`300e68466ef76283363688890370446d31a38464`, including the published multiblock
J1 repair. At that time the owner requested the NURBS edge extension on an
accessible remote branch, `codex/nurbs-curved-edge-treatments`; it has since
been integrated. The source-branch run reported
`make check-published-geometry` passing: 68 gallery models, 38 parity
checks and 240 recipe replays. `make check` remains red on the legacy
two-treatment replay; the identical failure is reproduced in a clean tracked
checkout of `main` at `300e684`. The new native capability is not used to
hide that baseline failure. Full CI and desktop/plugin tests were not run.
Final native verification covers **407 library tests and 54 integration tests**.
The combined run stopped on an obsolete singleton-provenance assertion in a
template test, after all public and preparation workflows passed. A stronger
independent exact coverage test replaces it; that test and all remaining
native suites pass in the focused follow-up. No construction algorithm or
tolerance changed in that correction. The complete target was not repeated
after the test-only correction; both run results remain in
[the verification record](cad/embedded-edge-operations/integration-results.json).

## Architecture correction: preserve NURBS parents (2026-12-01)

The owner requires retaining the useful knot-placement strategy while stopping
persistent volume subdivision without a strong geometric or topological reason.
This is now D6 below. Read the
[decision](decisions/2026-12-01-native-nurbs-parents.md) and
[native-parent migration contract](capabilities/native-nurbs-volumes.md) before
continuing edge construction. Legacy operands retain their `BracketBlock`
request path. The new `embedded_nurbs_operand_v1` route uses authoritative
`NurbsVolume` parents and exact body replay. `ColumnNurbs`, `TensorSupport`
and legacy knot reduction remain compatibility/research representations;
they are not substituted for the new canonical editable parent body.

The earlier curved-edge work is a preserved experimental checkpoint. A 50-case
circular-rim corpus and 397 library tests passed; the named circular operations
also pass independent stored-map volumes and exact replay. Full noncircular
PH construction encounters a primitive coefficient-storage overflow in the
residual volumes. A more compact projective representation has been identified
in a diagnostic, but its complete public-operation integration is not qualified.
These are geometric construction results, not completion of a native NURBS
parent kernel. Further extension of the persistent Bezier-partition path is
paused in favor of the migration gates N1–N5. Full CI has not been run.

The decisive unilateral-insertion gate now passes: unchanged parent count
and identities, the other parent byte-identical, and exact common-refinement
face comparison. Extracted Bezier cells remain derived audit views. Repeated
straight-edge edits and replacement also pass their native-parent gate;
retargeting the earlier curved construction remains a separate task.
The parent edge-treatment specification was inspected at
`87ab5416aba3d353201a53cda9f9df59e1cf5c5a`; its original execution base was
`24ab67bad1e953c1d6587b2f7bb139b7b9e6552a`. The design-B-rep/SolidCraft
addendum starts at `864f15264b9c5b29455b871a0974663866f1c1eb`. Luna branches
start from the current `origin/main`; the coordinator reviews branch ancestry
and the complete diff before authorizing each agent commit.

## Previous NURBS treatment campaign (legacy operands)

Base cea5fd6. Plan: docs/cad/edge-treatments-nurbs-plan.md.
Three Luna roles cover the offset operator, independent oracle, and lineage
inventory. Coordinator owns arithmetic policy and integration. Phases 1 and 2
remain active; the owner has now authorized geometry-first volume construction
without an IGA-regularity gate. Existing bracket treatment paths remain
frozen demonstrators until replaced. CI remains manual. Owner review of
`154bddf` authorized offset, validity, provenance and frozen-API preflight.
The expanded plan describes ring/band sweeps, vertical edits, junctions,
degree limits and independent geometric oracles; analysis qualification is
explicitly deferred.
BigInt dependencies already introduced in `154bddf` are retained; no change
to integer homogeneous storage or tolerance policy is proposed.

The expanded offset corpus has 88 entries: 66 exact, 19 certified approximate
and three typed refusals. The independent oracle passes all records; its dense
samples are diagnostics, not certificates. Endpoint degeneracy, positivity
subdivision, stored-control bounds, local curvature statuses and band/obstacle
clearance are covered by focused tests. See
[the progress report](results/edge-treatments-nurbs/README.md).

The frozen request API now has lineage-based orthogonal-extrusion preflight,
exact semantic selection-to-block-edge-span resolution, and atomic refusal.
The exact planar fillet profile supports convex angles with rational unit rail
directions. The 2026-11-30 baseline still refused other metric frames and did
not assemble a complete treatment. The 2026-12-01 night branch added an
audited one-block class-C cap-edge constructor through `treat_edges`, replay
history, and a certified dyadic contact path for orthogonal non-Pythagorean
frames. The constructor also supports single-block orthogonal class-V
extrusion edges in exact and dyadic frames. This legacy Bezier capability is documented in
[`edge-treatments.md`](capabilities/edge-treatments.md); the plugin desktop
qualification so far covers the exact axis-aligned witness.
An audit of the first closed circular bore-rim target found that exact chain
resolution and parametric cut propagation do not provide physical-setback
inversion, replacement-net assembly, or whole-solid coverage certification;
see [`circular-rim-volume-construction.md`](blockers/2026-11-30-circular-rim-volume-construction.md).
No demonstrator or host fallback is called. Supplied curve entity IDs reach
standalone convex rational
profile-tool faces and replay audits; a circle profile resolves to its two
semantic cap/wall chains. Stock add/cut lineage and curved layered arrangements
remain unsupported. Polygonal NURBS assembly preserves source lineage but is
not rational contour input. The owner explicitly requests actual NURBS intake;
the shared exact knot extractor, bounded NURBS offset adapter and v2
curved-profile replay are implemented. The new `outer.nurbs_entities` input
retains source knots, positive homogeneous weights, entity IDs and oriented
rational source intervals. A closed convex outline (source degrees 1–5,
no cut operations) uses the existing certified profile extrusion; no source
polygonization is performed. Endpoint gauge alignment preserves the source
curve exactly. Internal degree-six certification can still return unresolved.
Multi-loop, concave and layered NURBS arrangement remain open.
Independent actual-NURBS checks pass for 12 offset sources (plus one typed
invalid-knot refusal), and 192 exact comparisons identify the eight lateral
faces of the source-circle solid with its original curve. Five new profile
integration tests and ten NURBS Python oracle tests pass.
Neither phase 1 nor phase 2 is declared complete. No volume constructor or
plugin behavior is enabled by this slice. No full campaign or CI was run.

## Collapsed-corner construction (2026-11-30)

The owner approved boundary-parametric singularities as a CAD construction
tool. The active Luna branch `luna/collapsed-corners` starts at `506b525`.
The owner also approved D12: serialize `topology.collapsed_faces` only for
models that contain such faces, with the existing schema tag and unchanged
JSON for all noncollapsed models. Existing curve-image entries retain their
approved field shape; point-image entries add a canonical homogeneous point.
Its scope is exact collapsed-face incidence/certification, prepared corner
maps and propagated cuts, polar fillet/chamfer tiles, and a complete equal-size
orthogonal mitre witness. L1/L2 and the prepared-corner/cut-propagation
primitives have focused passing tests. The L5 translation-tile primitive now
constructs exact profile sweeps; focused tests cover the generated circular
conic and chamfer section, orientation, collapsed-face incidence, and the
local quotient certificate. The L6 test witness now builds four rational
sectors for equal orthogonal chamfers and fillets, passes `audit_complex` with
four collapsed faces, four exact interfaces, twelve exterior faces and one
shell, and compares stored-map volume against independent analytic formulas.
The chamfer also passes the local quotient certificate. For the rational
fillet the default strict quotient certificate is indeterminate; the test uses
the exact monotone-section and coverage argument instead, as D4 permits. This
is a construction witness, not a production solid operator for collapsed
multi-edge mitres: this witness does not pass through `treat_edges` or the
plugin. Focused checks on that branch:
`cargo test --test mitre_corner` (2 passed),
`cargo test --test collapsed_tile_smoke` (1 passed),
`cargo test --lib edge_ops::local_edge_span::tile::tests` (4 passed),
`cargo test --lib incidence::tests` (9 passed),
`cargo test --lib complex_audit::tests` (5 passed),
`cargo test --lib point_face` (4 passed),
`cargo test --lib collapsed_topology_tests` (3 passed),
`cargo test --test point_collapsed_face` (1 passed), and
`cargo test --lib collapsed` (16 passed). No CI or full suite was run.
This is kernel geometry work, not plugin wiring. The collapsed-corner witness
and point-collapsed-face support are integrated into `main`; a complete
production constructor is still not wired through `treat_edges` or the plugin.

Geometric admission requires certified treatment error, exact common traces,
closed shell, material coverage, and no fold, reversal, self-intersection or
volumetric overlap. A singular boundary may be a collapsed control row, rail,
edge, vertex or full parameter face. Such a singularity is recorded, but is
not rejected merely because the Jacobian vanishes there or a strict
closed-domain positive-Jacobian certificate is unavailable. Analysis
qualification is deferred and cannot block this CAD construction work.
Incidence now records collapsed faces whose image is a positive-weight curve
or a single point. Point-image faces are omitted from shell topology, recorded
with their canonical homogeneous control, and checked by a second-order
boundary-factor certificate. A higher-order zero or other unresolved boundary
singularity is indeterminate, not labeled a physical geometry failure. A
square-cone witness has an exact inverse away from its unique apex, a closed
shell, and a locally oriented map. This does not qualify arbitrary point-collapsed maps or
make the generic treatment operator available. Focused checks cover point
incidence, the cone audit, the quotient certificate, point-image serialization,
the unchanged curve-image JSON shape, and omission of the field for models
without collapsed faces.

## Multiblock straight cap-edge repair (2026-12-01)

The `luna/edge-multiblock` attempt at `95c9313`/`8786848` correctly refused an
interior fold. The repair branch `codex/fix-edge-multiblock-j1`, based on
`8786848`, preserves central longitudinal planes and constructs exact terminal
fans through the existing public operator. Fan preparation extends through
supporting prism layers. The terminal-wedge proof is recomputed from stored
controls and also qualifies radial descendants cut by later operations; the
original folded child remains invalid. No strict-certificate threshold,
request schema, homogeneous storage width, or analysis policy is changed.

The real 40 x 40 x 12 mm perforated plate now accepts both a 0.25 mm fillet and
symmetric chamfer. A second 0.05 mm fillet on the opposite edge of the same
accepted multiblock body passes exact replay, independent stored-map volumes,
and tamper rejection. The source has 38 blocks; the first result has 146, and
the two-operation result 353. These are geometric constructions, not claims
of optimal partition size or analysis admissibility.

Independent STEP checks cover the source, a placed/scaled source, both first
operations, and the two-operation result: one valid closed solid per state,
opposite edge uses, preserved exported poles and weights, and material probes
including both terminations. The local setback must remain inside the source
cells; the generated positive corpus measures that bound independently and
retains its original oversized case as an explicit refusal. See the
[correction and validation report](cad/edge-multiblock-j1-validation.md),
[historical blocker and resolution](blockers/2026-12-01-multiblock-j1-endpoint.md),
and [campaign journal](plans/2026-12-01-edge-multiblock.md).
Validation: 381 library tests, 33 targeted integration tests, the complete
50-case generated corpus, and all five STEP states pass. Published-geometry
checks pass, including 38 parity comparisons and 239 recipe replays. The
legacy replay failure was independently reproduced on an untouched `8786848`
checkout. The optimized global run completed with 819 passes, 2 baseline
failures and 10 ignored tests. The obsolete closed-profile message assertion
was corrected and passed a focused rerun, leaving the legacy replay failure.
Exact integer storage can still refuse a request inside the geometric
local bound; this has its own atomic `ArithmeticOverflow` regression.
SolidCraft desktop/MCP qualification was unavailable in this environment.
The repair is integrated in the current `main` base (`300e684`). Its original
qualification did not cover circular rims, vertex blends, or multiblock class V.

## Curved sketch sections (2026-11-30)

`sketch_layers_v2` recipes with Boolean operations now accept rational NURBS
loops ([capability](capabilities/curved-sketch-sections.md),
[decision](decisions/2026-11-30-v2-nurbs-operation-loops.md)). The outer loop
may be any closed chain of rational spans (degree 1 to 5, convex or concave)
or an exact polygon; curved operation loops are full-height removals (bores,
slots, cut-outs of any shape); exact polygon operations keep every Boolean
form, including blind pockets. The existing polygon planner partitions the
material bounded by exact polygons (offset polygons for curved loops); an
exact collar of `[p,1,1]` rational blocks joins each curve to its offset
polygon. Boundary certificates (hull separation, offset clearance, exact
nesting), positive Jacobian bounds and conforming incidence are required;
this is the current planner's conservative admission rule, not a universal D4
requirement for geometry-first edge-treatment constructions. Geometry is exact
on the quantized input. Lineage and source domains reach
the design faces, and `edge_ops::request::classify_model` classifies curved
bore rims as `C`.

Tests: `tests/curved_skeleton.rs` (7 tests, 60-case seeded corpus in random
rational poses; volume oracle by 24-point Gauss quadrature against analytic
areas, relative 1e-9). The full `cargo test --release` passes except
`audited_native_operand_replays_two_independent_treatments`, which already
fails at `623fe0e`.

Open:
- curved loops with material on both sides (curved blind pockets,
  partial-height cuts, curved bosses) are refused with
  `curved_skeleton_two_sided_curved_loop_unsupported`; analysis and options in
  [2026-11-30-two-sided-curved-loops](blockers/2026-11-30-two-sided-curved-loops.md);
- outer-only NURBS recipes still use the convex profile route; moving them to
  the collar route requires porting its tests;
- the planner limits (coordinates within 4096 grid units after scaling, at
  most 12 operations, 64 spans per loop) bound the admitted sizes.

Owner decision needed: planner extension with imposed boundary vertices
(general) or an island mesher for simple floors (intermediate).

## Bore selection after a limiting end fillet

The three-operation live bracket exposed two independent defects. Collapsed
tensor sides had been removed from the shell without retaining their parameter
side ordinal. Shell faces now retain this mapping for crease detection.
Planar owner detection also inspected only a singular corner. It now searches
the exact control grid for a nondegenerate planar frame. The complete y=0
face includes the circular inner loop, replacing the square construction seam.

The host exporter retains individual boundary segments because merging them
caused three SolidCraft p-curve failures on this model. The face grouping
imports as a closed solid with 66 faces and volume 31130.142985971477 mm³.
The original root launcher has 22 design faces and remains closed.
Bore-mouth edits at 1 mm remain refused. See docs/blockers/2026-11-29-bore-offset.md for the excluded prototype and reproduced obstruction.

## Interactive CAD development

The matched bracket's live host export groups connected planar patches whose
construction owner and supporting plane can be verified. On the replayed bracket
(4 mm chamfer followed by a 2 mm fillet), the five patches at the arm end
become one selectable face (311.14159265 mm²). OCCT reads one valid closed
solid before and after grouping. Partition STEP remains independently available.
Curved patches without a qualified common carrier retain their individual faces.

The root bracket launcher fixture is regenerated from the committed native source model. Its host STEP groups connected, exactly coplanar design faces while preserving the native model in the STEP comments. Linear edge coalescing is currently disabled for grouped presentations: it caused three SolidCraft p-curve failures on the edited three-operation bracket, while exact edge spans import as one closed solid. The versioned root fixture reopens in SolidCraft as one closed solid with 22 faces and volume 32144.778925388662 mm³. Its perimeter may still contain segmented edges, and SolidCraft reports 14 faces whose loop orientation disagrees with `same_sense`; closure and volume nevertheless pass.

At a 2 mm end chamfer the inward offset of the prior 2 mm circular fillet
terminates at a point. The end-band builder accepts that exact limit with
a factored certificate and emits a triangular boundary face at the pole.
In SolidCraft, a single selection of the grouped end face at 2 mm reduced
the measured volume from 31207.03018657 to 31031.07015738 mm³. Undo restored
the original timeline and volume. The captured partition-level request is in
`tests/regressions/bracket_top_rails/end-face-polar-limit.json`.

On the edited matched bracket, both native 0.25 mm end-face treatments
accept the 12-piece contour left by a 4 mm outside chamfer and a 2 mm
fillet. The kernel offsets straight segments and the tangent circular arc
in their common section and sweeps just the end band. The partition retains
the earlier fillet's stationary parameter boundary. Independent STEP
readback gives one valid closed solid in each case and volume losses of
2.88112954 mm³ (chamfer) and 1.23925668 mm³ (fillet). The replay and
analytic section integral are in
[the bracket regression](../tests/regressions/bracket_top_rails/README.md#end-face-after-successive-treatments).
The qualified case is an axis-aligned extrusion with an integral end plane
and a convex line-and-arc contour. Arbitrary spline offsets remain open.

In SolidCraft 0.52, picking just one of the two inner 45-degree arcs with
tangent propagation enabled now applies the 0.25 mm native chamfer after
the 4 mm outside chamfer. The desktop measured both lower arcs at radius
6 mm and height 39.75 mm, and both upper arcs at radius 6.25 mm and height
40 mm. Each measured arc subtended 45 degrees.

SolidCraft 0.52 desktop replay on the matched bracket: a 4 mm outside chamfer
followed by a 0.25 mm chamfer on the ten selected inner rail segments changes
the closed body volume from 31286.112258722 to 31283.2511437953 mm³. Undo
restored the previous volume and exported timeline exactly. Subsequent ribbon
selections address the current block spans. Existing unmarked histories retain
their root-relative replay. The inherited return requires exact matching rails.

The eight GitHub Actions workflows run on manual dispatch. During plugin
development, use a disposable SolidCraft document for the affected ribbon
operation. On SolidCraft 0.52 the dialog scratch run defers document and
companion changes until Apply. In the desktop, applying Fillet to the matched
bracket edge 48 at 0.25 mm returned a native feature edit; Undo restored the
previous timeline state.

## Current goal

Complete the generic native chamfer and fillet path in the Rust trivariate
kernel. The immediate goal is an audited geometric construction on NURBS block
complexes, using knot insertion, degree elevation, knot multiplicity and
control-net edits. CAD validity, not future simulation convenience, drives
the construction. Requests act on audited geometry, not recipe names or
fixture dimensions; refusals are typed and atomic. SolidCraft wiring follows
the kernel operator as a separate adapter task.

The V-rep block partition remains internal to the kernel. SolidCraft receives
the design B-rep: faces and edges are grouped by explicit feature and sketch
entity lineage, with exact maps back to V-rep patches. The partition is shown
only in an opt-in diagnostic view. Knot insertion and spans used for geometry
or integration are not new design solids. Report any necessary topology
change explicitly.

## Unmerged native chamfer correction

Branch `codex/adaptive-parent-replacement` uses each rail's own physical
setback fraction. The replacement contract permits the contact basis to vary.
The affected parents must equal a direct edit from the prepared source, with
exact protected maps, the requested metric profile and deterministic replay.
The inner-contact half-plane construction passes the 36-request L matrix,
a direct-reference replacement and resize sequence, and the reduced
four-prism sweep (264 requests, each accepted or refused on size).
The two public tests together took 205.52 s after a 2 min 55 s build.
The reduced sweep exceeds its 60 s target. The five fold tests passed in
6.93 s and the named perforated-plate public workflow in 31.91 s.
The seven-size sweep and generated 50-plate workflow remain outstanding.
The fixed-knot experiment remains archived at `2b3a975`.

Read the normative [edge-treatment capability contract](capabilities/edge-treatments.md),
the [design-B-rep capability contract](capabilities/design-brep.md), the
[ordered implementation plan](cad/edge-treatments-plan.md) and the
[design-B-rep/SolidCraft addendum](cad/design-brep-solidcraft-addendum.md).

## Fixed owner decisions

| ID | Decision |
|---|---|
| D1 — ownership | The kernel owns native bodies. The plugin refuses host construction, including host Booleans with native tools. Mechanical solves require a native body. |
| D2 — approximation | Certified approximation defaults to `APPROX = 1 µm`. It is configurable per request. A value above 10 µm requires an explicit request field. |
| D3 — persistence | Store the native operand in a sidecar in the document companion directory, keyed by host feature identity and content hash. STEP carries only the key and hash. Continue reading legacy STEP-comment operands. |
| D4 — geometry before analysis | Boundary-parametric singularities, including collapsed rows, rails, edges, vertices and complete faces, are admissible when physical geometry is certified: target error, exact interfaces, closed shell, full material coverage, and no fold, reversal, self-intersection or overlap. No strict positive Jacobian is required on the entire closed parameter domain and singularities are not limited to contact rails. Record their locus. IGA qualification is deferred and is not a CAD-construction gate. Prefer existing supports and fewer logical volumes; do not repartition solely for deferred simulation. See [decision](decisions/2026-11-30-cad-first-singular-geometry.md). |
| D5 — order | Qualify lines and circular arcs first, certified offsets of general rational curves next, and vertex junctions last. |
| D6 — persistent NURBS parents | Preserve the useful knot-placement strategy. Knot refinement and Bezier extraction must not split logical volumes. Make NURBS parents authoritative; compare differently refined faces through temporary common refinement. A persistent split requires an explicit geometric/topological reason and lineage. See [decision](decisions/2026-12-01-native-nurbs-parents.md) and [migration contract](capabilities/native-nurbs-volumes.md). |

## Capability matrix

| Capability | Status at baseline | Campaign target |
|---|---|---|
| Affine cell edge edit | Local cell construction exists | Use only as a kernel primitive behind audited-complex admission |
| Bracket cap rails and inner return | Fixture-specific paths exist | Route through generic edge-span construction and remove special paths |
| FieldCraft bore mouths | Fixture-specific path exists | Route through generic operator |
| Annulus rims | Family-specific paths exist | Qualify through generic operator with declared boundary singular sets and geometric no-fold/coverage proofs |
| S3 stock rim and offset rail | Family-specific path exists | Use certified curve/frame construction or typed refusal |
| Design B-rep export | `export_step` serializes the audited V-rep partition shell and labels faces `feature:block:side` | Separate design-B-rep export grouped only by exact operation/role/sketch-entity lineage, with bidirectional maps to V-rep patches; typed refusal when lineage or exact carriers are missing |
| SolidCraft selection and persistence | SolidCraft 0.51.2 drops semantic STEP face labels. STEP-free `ImportRecords` probes now pass for a cube, rectangular through-hole, blind pocket, cylinder and circular bore; none exposes semantic face/edge identity. See `docs/cad/solidcraft-records-vocabulary.md` | Connect a kernel-produced design B-rep and `DesignTopologyMap`; qualify semantic identity through topology-changing edits. STEP remains portable export |
| General 3D junctions | No campaign-wide coverage | Support the declared junction set; typed refusal for the rest |
| Native NURBS volume editing | Integrated in `main`: authoritative parent volumes, exact knot operations, partial-interface comparison and temporary audit/STEP views; legacy operands retain their previous route | Extend source-builder admission and SolidCraft persistence/selection; preserve parent identity. Persistent subdivision needs an explicit geometric or topological reason. |
| Embedded extrusion-edge preparation | 50 generated plates, 30 named sources and 50 generated axial pocket columns pass; source floor parents and actual selection endpoints preserved | Improve initial compactness and allocated depth without changing material or introducing fixture-specific admission. |
| Embedded native edge treatments | Prepared vertical fillet and symmetric/asymmetric chamfer, reference-based replacement, exact replay and stable parent IDs. The qualified rectangular pocket supports a straight orthogonal edge terminating at its planar floor. | Extend to additional terminations and interactions. |
| SolidCraft native vertical-edge ribbon | Host 0.52.0 preserves five rectangular or 44 perforated-plate parents through treatment, replacement, save/reopen and refusal. The perforated example uses a dedicated 120 s guest limit. | Extend host selection as further design-edge classes qualify. |
| Collapsed-corner constructions | Exact collapsed-face incidence and serialization, prepared orthogonal corner cells, cut propagation, and swept polar tiles are available. `main` supports one class-C cap edge or class-V extrusion edge on a single affine unit-weight prism block, including orthogonal non-Pythagorean frames via certified dyadic contacts. | The repair branch qualifies straight class-C multiblock edits with convex prism terminal fans, including a second nonadjacent treatment on the same perforated body. Exact wedge certificates admit only proved boundary singularities. The two-edge mitre and circular-rim tasks remain separate. See `docs/cad/edge-multiblock-j1-validation.md` and `docs/blockers/2026-12-01-two-edge-mitre.md`. |

## Team and branches

The coordinator owns frozen APIs, schema decisions, `lib.rs`, CLI dispatch,
Makefile, `docs/STATUS.md`, integration and reports. The direct-record probe
was first committed to `main` at `864f152`; its synthetic scope and limits are
recorded in the capability contract. The current host used for extended probes
is SolidCraft 0.52.0 (`/usr/bin/solidcraft-cli`, SHA-256
`b1bab82ffd952a23f734dd68b52d8768fc26aa051249bc91219c7b89327c6cb9`).

The addendum is active on `main` after coordinator commit `145d6d1`
(design-B-rep and direct-record contract). The earlier `73bd582` contact-rail
regularity rule is historical and superseded by the owner's geometry-first D4
decision. The polygon-lineage blocker note was reviewed and integrated as
`1dbb260`; Luna-G's independent analytic oracle was reviewed and integrated as
`e793067`.

The owner approved strict sketch-lineage input v2 in
`docs/decisions/2026-11-29-sketch-lineage-input-v2.md`. The contract requires
explicit operation and segment IDs and adds no generated IDs or migration
shim.

Agents use isolated branches based on current `origin/main` and do not update
this file. The coordinator reviews ancestry and the full diff before every
agent commit. Strict `sketch_layers_v2` now requires `base_operation_id`, an
`operation_id` for every cut and an `entity_ids` entry for every directed
outline/cut segment. The polygon planner threads these explicit IDs through
arrangement splits to each exterior V-rep patch. V1 geometry remains a valid
V-rep, but receives no synthetic semantic IDs and is not eligible for design
export.

The independent black-box CLI campaign has replayed four v2 recipes and five
invariance variants each (24 positive build/audit runs), plus an atomic
`LineageUnavailable` refusal when an entity ID is missing. Its exact control-
net volume oracle agrees with the CLI audit and recipe volume. This qualifies
V-rep build/audit and patch lineage only; it does not qualify design faces,
design edges, a `DesignTopologyMap` or design-B-rep export. The replayable
evidence is in `tests/solidcraft_direct_records/vrep_evidence/` and
`docs/cad/design-brep-v2-cli-vrep-results.md`.

SolidCraft 0.52.0 direct-record probes have qualified R1.1-R1.8 and R1.13-R1.14
to their recorded scopes. R1.6 and R1.8 are accepted by direct records but
their STEP readbacks show measured geometric change; R1.7's rational circular
prism is within the exact-carrier threshold. R1.9-R1.12 and reference-lifecycle
scenarios R2 S2-S7 remain unmeasured. R2 S1 is exploratory and reports that a
downstream immutable import-face certificate no longer exists after the
record edit; it is not a qualified identity mechanism. `face_origin` remains
an index, not a semantic identity. This historical host-reference proposal
remains unapproved; it is distinct from the current D6 parent-storage decision.

The SolidCraft 0.52.0 history reader accepts `solidcraft/75` metadata and
validates optional per-curve profile-side records when present. Both observed
0.52 forms are covered: explicit `left` records and omission of the default
left-side selection. Other side values and malformed or inconsistent records
are refused. Replayed 0.52 histories are compared to frozen 0.51 histories by
their imported native geometry, since the host now rewrites version metadata.

## Open blockers

- SolidCraft drops semantic STEP face labels on import, so STEP remains a
  portable exchange path and is not the live identity transport. Direct
  `ImportRecords` geometry is now measured through R1.8 on SolidCraft 0.52.0,
  but no kernel-produced design map has been connected and no topology-changing
  reference lifecycle has been qualified. See
  `docs/blockers/2026-11-29-edge-step-label-persistence.md` and
  `docs/cad/solidcraft-direct-records-probe.md`. Do not use host-generated
  display names or geometric-only matching as semantic kernel provenance.
- The current STEP writer exports one face per V-rep boundary patch and uses
  coarse labels such as `feature:block:side`; it is not the host design B-rep.
  The kernel needs a separate exact export using explicit
  `(operation, role, sketch entity)` lineage. Existing builders do not
  consistently preserve that tuple to the audited boundary, so missing
  provenance remains a typed export/selection blocker.
- The polygon builder threads explicit v2 operation/entity IDs into exterior
  V-rep patches, but the design-B-rep grouping/export and bidirectional
  `DesignTopologyMap` are not implemented. Do not derive identity from
  coordinates or normalized vertex order. V1 recipes receive no generated IDs
  and are not eligible for semantic design export.
- The existing parametric NURBS constructor is an unintegrated, restricted
  port. Its certificate, circle admission, sampled frame and tolerance
  mismatch must be addressed before it can be reused.
- A locally valid treated map does not prove a valid edited solid. Every
  accepted result still needs exact interface conformity, shell closure,
  family-appropriate material coverage and independent geometry checks.
- The campaign does not claim universal arbitrary-3D rolling-ball blends.
  Any unadmitted edge or junction receives a typed refusal and is counted in
  coverage.

## Current campaign stage

P1 remains active. The host direct-record vocabulary has positive cases for
R1.1-R1.8 and R1.13-R1.14; R1.9-R1.12 and R2 S2-S7 remain open. Strict polygon
lineage is threaded and replayed, but the design B-rep exporter, record writer,
sidecar map and plugin selection route are not implemented. `make
check-design-brep` replays all 17 bounded analytic, lineage, and CLI-evidence
checks and is included in `make check`. The SolidCraft ribbon's treatment
entrypoint calls the native `treat_edges` API. The night branch has live-plugin
qualification for the axis-aligned class-C witness and kernel/replay
qualification for non-Pythagorean class-C and class-V frames. The plugin
timeline round trip for rotated and vertical cases and broader coverage remain
open. No coverage is claimed outside
the constructor's documented admitted class. Existing family paths remain
historical evidence until individually admitted by the generic request and
audit path.

M7 on `luna/edge-treatments-night` is blocked by the missing common
parameter-space corner tile for two cap-edge treatments. M8 is also blocked:
the circular through-bore's closed class-C rims are identified and audited,
but the production request path refuses them because it only constructs one
open, straight span. The planar exact NURBS offset primitive passes its
rational-circle test; a 3D closed-chain treatment constructor is still
missing. M9 now has focused public-API tests confirming that concave
pocket-floor edges, a face expanding to several cap edges and cross-entity
tangent-chain expansion return typed refusals with the operand unchanged.
These are coverage of the refusal boundary, not treatment support. The final
full release suite passes every target except the reproduced legacy two-treatment
replay. The higher-order point-collapse case now classifies an exact zero
boundary plane of the twice-divided Jacobian quotient as indeterminate before
subdivision; the first-order positive quotient and reversed-orientation negative
case remain unchanged. The stale profile-preflight expectation has been updated
to the current typed refusal and now passes. The campaign was fast-forwarded to
`main` at `3163bb4` after the owner clarified the integration priority; no
history was rewritten. The remaining known failure is visible; see
[`edge-treatment-night/README.md`](results/edge-treatment-night/README.md).

## Deferred work

T-splines, THB convergence campaigns and broader multipatch-analysis studies
are out of scope for this edge-treatment campaign.

## Night integration of vertical edits

The T2 sweep selects distinct convexity and orthogonality classes in the L and
triangle profiles. Each selected edge exercises both asymmetric setback orders,
the symmetric chamfer and the fillet at 1/8 and 1 mm. The seven-size sweep keeps
all four profiles and every edge and runs in the manual check-full target.
