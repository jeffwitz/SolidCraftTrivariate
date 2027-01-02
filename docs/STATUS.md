# Project status

**2 January 2027 · Capability · Exact strong traces over height-tiled vertical interfaces.**
Work branch `capability/column-elasticity-partial-height-traces`, stacked on
PR #428, now groups exact interface records by planar side relation and checks
that their height spans cover the complete common interval once. Fifty seeded
cases pass across translations, planar quarter-turns, and uniform scales from
1e-6 to 1e6; gap and duplicate spans refuse. `rod_tangent` and
`lever_tangent_top` solve with relative residual and sampled trace jump below
1e-8. Focused offline checks pass. No FieldCraft integration, T2, T3 or host
qualification has run. See the
[column-elasticity contract](capabilities/column-elasticity.md#exact-trace-coverage-split-into-height-spans).

**1 January 2027 · Capability · Rounded planar cells lifted to a native body.**
PR #423 merged as `50110de2c`. `nurbs_body::layered_section::build` lifts a
certified rational section and ordered material intervals into exact NURBS
parents, derives complete-face interfaces and refuses face-disconnected
material. Six public sections (52–307 cells) match the published SolidCore
volumes within 1e-6; 50 seeded one/two-block pose-and-scale cases pass, and
all six fixtures pass translation, quarter-turn and 1e-6/1e6 scale variants.
JSON round-trips preserve each body. The audit example emits native body JSON;
it withholds STEP output because host import is not qualified for every fixture.
This does **not** certify correspondence to the source SolidCraft history or
map output faces to persistent host faces. A SolidCraft CLI replay found an
indeterminate local boundary comparison and two unimportable body STEP exports.
See the [capability contract](capabilities/rounded-planar-layered-body.md) and
[history/host correspondence blocker](blockers/2027-01-01-layered-history-correspondence.md).

**31 December 2026 · Capability · Rounded planar orientation, relative rounding and contour boundaries.**
PRs 421 and 422 are merged as `a1726f45`. The local verifier proves
strict Jacobian sign for one rounded rational patch. The follow-up rounds
rational controls on a local-size dyadic grid and certifies movement and
circle residuals with exact proof-only bisection. Region certification now
requires exact projective closure at every span joint and refuses gaps without
repair, then checks one oriented outer loop and disjoint holes. The rounding
entry point certifies the rounded candidate and can close source openings
smaller than its movement budget; the direct checker refuses them. Seeded
pose/scale variants, broad arcs, open contours and topology near-misses are
covered. These remain component certificates: no block-incidence or host
route composes them into a complete body's non-overlap certificate yet. See
[the capability contract](capabilities/rounded-planar-cell-certificate.md).

**31 December 2026 · Capability · Mandatory turns in tangent layouts.**
The [placement check](capabilities/solidcraft-column-timeline.md#mandatory-turns-before-layout)
now identifies a transverse vertex which by itself cannot fit the
section or world frame. This includes a straight closing side with
an additional weight factor. A rejection names its two source curves
and preserves the other proposals. The [crossing web](blockers/2026-12-31-crossing-tangent-webs.md)
remains open. No change in precision or owner decision is needed for
this diagnostic.

**31 December 2026 · Capability · Material source of a sketch guide.**
The [guide record](capabilities/solidcraft-column-timeline.md#material-ownership-of-a-sketch-guide)
now pairs the finite line with the operation that built the selected
disk. Consumers can verify the two analytic supports separately from
the auxiliary sketch circle, including the local allowance, with no
change to the solid. Actual B-rep face verification belongs to the host.
No owner decision is pending.

**31 December 2026 · Capability · Transverse contact on a fitted arc.**
[One line crossing a corrected support](capabilities/solidcraft-column-timeline.md#transverse-trim-through-a-radial-enclosure)
now has an interval and movement budget for the full input enclosure.
Surviving sketch tangents keep their directions. A removed joint
remains in the source history. The tiler can keep short residual
arcs whole when a forced midpoint would give a poor cell. Unresolved order, a second event or
poor transversality still refuses. No owner decision is pending.

**31 December 2026 · Capability · Tangent guide inside a finite line.**
A [covered circular support](capabilities/solidcraft-column-timeline.md#circular-support-at-a-rounded-interior-contact)
can take its orientation from a verified sketch guide. On a rounded
input, one added disk may recover the contact at fixed centre. The
review records its radial bound separately from every endpoint and
arc correction. The two vertices and every lateral wall need the same
certificates. Separators rank both angular clearance and the
larger child boundary count. No owner decision is pending.

**31 December 2026 · Capability · Openings between tangent supports.**
[Visible connections](capabilities/solidcraft-column-timeline.md#through-opening-in-a-tangent-carrier)
between existing contour stations avoid extra trim parameters on
one compound opening in a temporary contact column. The final body
still needs complete oriented walls and certified restored spans.
No owner decision is pending.

**31 December 2026 · Capability · Cost of mixed sketch contacts.**
[Directed side clocks](capabilities/solidcraft-column-timeline.md#directed-side-clocks-during-layout)
are local to one regular section face. Exact corner signs remove
impossible choices and factored Coons rows reuse rational work.
The ordinary and strict plugin tests now include a rounded boundary
meeting an independent cut. No owner decision is pending.

**31 December 2026 · Capability · Interior sketch contact at a height step.**
A [covered boundary](capabilities/solidcraft-column-timeline.md#interior-tangent-on-a-covered-boundary)
can keep both tangent circuits at one shared station. The disk must
fill the whole adjacent height and continue beyond it. An explicit
guide identifies the exact foot inside the segment. Two verified
vertices at each exposed end carry the map singularity. Blind and
through holes without this covering neighbour remain refused.
No owner decision is pending.

**31 December 2026 · Capability · Cost of sketch-guided placement.**
A [temporary wall](capabilities/solidcraft-column-timeline.md#temporary-walls-and-restored-spans)
can retain the first strictly certified carrier if only its temporary
dyadic grid fails. An unresolved grid on a guided circle can try a new
seam before rotating the section. Failed proposals keep the complete
search. This saves repeated layout work before the host instruction
limit, with no change in final certificates or trust status.
No owner decision is pending.

**31 December 2026 · Capability · Storage of tangent sections.**
[Local joint weights](capabilities/solidcraft-column-timeline.md#local-weights-after-a-storage-refusal)
can shorten a wide planar net after a failed column layout. The retry
keeps all boundary curves, intervals and clocks and certifies the new
interior again. It leaves the global alignment request unchanged.
An [intersection of two flanks](blockers/2026-12-31-crossing-tangent-webs.md)
can itself exceed the storage width.
No owner decision is pending.

**31 December 2026 · Capability · Construction order from sketch joints.**
[Verified closing contacts and guide circles](capabilities/solidcraft-column-timeline.md#construction-order-from-a-saved-sketch)
can determine the section before unrelated retries. Equal endpoint
radii no longer mask a direction lost in rounding. An enclosed change
must retain both endpoints, every active joint and the full radial
certificate. Smooth joints alone leave the regular layout in place.
No owner decision is pending.

**31 December 2026 · Capability · Tangent intervals at cuts.**
[Separate profile and trim certificates](capabilities/solidcraft-column-timeline.md#independent-profile-and-trim-corrections)
protect the declared end of a straight segment while its other end
meets a cut. A corrected arc and a trim can coexist after swept-hull
separation. See the later transverse trim entry for coupled movement
on one arc. Design, tolerances and qualification requirements are unchanged.
No owner decision is pending.

**31 December 2026 · Capability · Tangent sketch outlines.**
[Selected adjacent arc contacts](capabilities/solidcraft-column-timeline.md#closing-angles-in-saved-sketches)
guide the fitted circle while preserving its two endpoints. The common
construction accepts a closing exterior angle only after the restored
spans pass the exact contact certificate. The companion displays rail
intervals and distinguishes endpoint motion from an enclosed profile.
Combination with moved intersections requires a separate check.
No owner decision is pending.

**31 December 2026 · Capability · Simple tangent rails.**
[The native analysis](capabilities/parent-spline-analysis.md#simple-exterior-tangent-rails)
separates simple extruded zero sets from isolated corners. Check every
closed span, use two integration sectors and keep displacement available
where stress is undefined. Unverified zeros, complete zero faces and
inter-parent rails stay outside this profile. Sketch placement and host
receipts are separate steps. No owner decision is pending.

**31 December 2026 · Capability · Restored contact walls.**
[The physical determinant](capabilities/solidcraft-column-timeline.md#temporary-walls-and-restored-spans)
is checked after restoring a wall. Temporary placement can use a strict
unrefined section only where the wall is identified by its two owners.
Unrelated columns keep their physical grid checks. An extruded cusp
requires separate qualification. No owner decision is pending.

**31 December 2026 · Capability · Authored sketch contacts.**
[Verified guides](capabilities/solidcraft-column-timeline.md#authored-tangent-guides)
pair selected web lines with complete circular supports. Exact common
tangents take precedence over bounded endpoint placement. Record
orthogonality separately from point movement. Recheck partial walls at
both ends. Tangencies inside arc profiles and extended singular rails
need their own checks. No change to owner decisions.

**31 December 2026 · Capability · Shared timeline construction.**
[One command](capabilities/solidcraft-column-timeline.md#one-placement-command)
selects an ordinary layout, bounded intersections or a height transition
for SolidCraft and the paired FieldCraft adapter. Keep movement records
with the saved source. Host agreement, face coverage and solver checks
remain separate. No owner decision is pending.

**30 December 2026 · Capability · Replay from the installed command line.**
[Saved studies](capabilities/fieldcraft-study-replay.md) can run against
a supplied FieldCraft executable. Keep the two-solver measurement pinned.
The command checks opening, selection integrity and Solve on both CAD
revisions. Edited shapes still require separate stress qualification.
No geometry or solver defaults change. No owner decision is pending.

**30 December 2026 · Capability · Review of sharp height transitions.**
[SolidCraft contact review](capabilities/solidcraft-column-timeline.md#sharp-transitions-in-the-contact-review)
can export restored height transitions, moved endpoints and isolated
vertices separately from normal candidates. The strict route keeps its
refusals. No change to a host operand or automatic analysis admission.
The initial FieldCraft experiment used an explicit build feature.

**30 December 2026 · Capability · Recorded companion intersections.**
[Explicit review](capabilities/solidcraft-column-timeline.md#explicit-review-of-displaced-intersections)
exports the original contact records and sharp world-frame geometry
from the same construction. A moved candidate stays separate from the
normal snapshot. Strict calls retain their refusals. The source remains
editable. Combining a moved contact with a second enclosure or edge
finish is outside this review. A host solve still needs its own checks.


**30 December 2026 · Capability · Section predicates.**
[Exact comparisons](capabilities/section-layout-predicates.md) clear
denominators once along an arc. A ring reuses the angular data of each
candidate. The replay compares previously reviewed bodies, contacts,
refusals and STEP data. Construction thresholds and host limits stay fixed.

**30 December 2026 · Claim · Placement and strain energy.**
The [paired replay of an eight-hole flange](results/turned-section-work/README.md)
retains the initial and held-out comparisons. The orientation difference
in the native uniform field decreases at 8 mm. The three placements
still need different analysis sizes. All three edge refinement requests
exceed the stiffness budget and three tetrahedral grids exceed the
unknown limit. Local stress convergence is untested here.

**30 December 2026 · Capability · Archive publication.**
[Routine replay checks](capabilities/benchmark-publication.md) cover the
public ZIP inventory and every member of the three benchmark archives.
The published geometry check still covers the entire results directory.
The turned input archive and numerical observations remain unchanged.

**30 December 2026 · Capability · Rounded tangent endpoints.**
[Offline profile review](capabilities/solidcraft-column-timeline.md#bounded-endpoints-of-tangent-segments)
shares a verified endpoint across incident columns and evaluates the step
motion at the physical height of every knot. The combined replay retains
ordinary refusals, limits endpoint movements locally, checks exposed faces
and records both STEP comparisons. This does not change the default CAD
or solver path. Direct Boolean subtraction can still be inconclusive on
nearly coincident trimmed surfaces. No earlier layout operator was removed.

**30 December 2026 · Capability · Height transition review.**
[Recover an exposed circular wall](capabilities/solidcraft-column-timeline.md#closing-angles-at-an-exposed-height-step)
when its internal continuation would close a planar sector. The offline
operator preserves the original boundary, checks shared traces and
lists simple point singularities separately. It rejects a true
zero-angle exterior edge. A material comparison and qualification of
the basis are still required before any CAD or analysis default changes.

**30 December 2026 · Capability · Visible cross-section boundaries.**
[Continue an erased crossing](capabilities/solidcraft-column-timeline.md#continuation-and-cross-section-partition)
by its paired support addresses. A regular section can now try common
normals and a planar triangulation with local pairing. A whole-face view
uses the existing exact propagation separately from design parents.
Visible off-support intersections still require an explicit placement
record. The strict snapshot refuses these. The FieldCraft parent route
retains the record for host comparison. A zero material angle at a change
in height needs separate treatment. The older layout operators are retained.

**30 December 2026 · Capability · Independently rounded sketch arcs.**
[Indexed arcs](capabilities/solidcraft-column-timeline.md#rounded-sketch-radii)
may retain their two endpoints under a certified full-sweep relative radial
enclosure. Keep the saved centre in the editable timeline. Report the bound
in millimetres. Reject an unproved sweep, a tighter cap or a request for an
exact-only recipe. The open topic is the partition of the remaining
line and circle profiles, including tangencies across heights.
The rule for placing displaced Boolean contacts is unchanged.

**30 December 2026 · Claim · Editable public reference parts.**
The [pinned comparison](results/public-fem-replay/README.md) includes
the author's nine cases, full and half lug, two editable revisions of
each drawing, paired FieldCraft studies, and a [replay command](../benchmarks/fem-reference-parts/README.md).
The two coordinate-only probe checks failed. The actual host parent
and parameters reproduce all 54 shoulder readings. At the smooth
junction three regular sectors meet. The submitted solution still fails
the local stress gates. Additional field knots pass the sampled checks
for that case. No solver or CAD setting changes. No owner decision is pending.

**30 December 2026 · Capability · Explicit stock names.**
[Name validation](capabilities/solidcraft-column-timeline.md#requested-and-resolved-stock-names)
accepts a redundant stock name from SolidCraft 0.63 after checking it
against the evaluated output. It does not infer a body from geometry.
The same timeline reaches the finish layer operator as with an implicit
stock name. Named and unnamed inputs share the existing analysis gates.
[Kernel 392](https://github.com/jeffwitz/SolidCraftTrivariate/pull/392)
and [FieldCraft 10](https://github.com/jeffwitz/fieldcraft/pull/10)
merged at `ea54329da` and `a6dfdec9` after
[T2](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52768752591),
57 layer tests, two metric tests and the nine targeted pressure solves.
The paired checks cover named regions and force balance. The accuracy of
local stress in a concave fillet remains an independent question.
No owner decision is pending.

**30 December 2026 · Capability · Selecting the bevel itself.**
[Bounded offsets](capabilities/edge-layers.md#finishes-supported-by-a-previous-bevel)
extend the exact terminal treatment merged in [391](https://github.com/jeffwitz/SolidCraftTrivariate/pull/391)
and [FieldCraft 9](https://github.com/jeffwitz/fieldcraft/pull/9).
Only the selected profile on an irrational length needs an enclosure.
The host sees its limit and the boundary carries the strip certificate.
A generated support needs the previous operation and both original
faces. Keep rejecting a non-perpendicular active crease, a third edit
over that enclosure and ambiguous ancestry. No owner decision is pending.

**30 December 2026 · Capability · Ends on earlier bevels.**
[Planar terminations](capabilities/edge-layers.md#finishes-ending-on-an-oblique-plane)
extend the existing layer operator. An unselected diagonal is an exact
trimming plane even when its Euclidean unit normal is irrational. A
shared tangent projector releases the previously frozen stations.
Both the boss and the blind pocket in the [blocker](blockers/2026-12-30-oblique-end-supports.md)
now admit a later round or bevel, including the open entry of a pocket.
No new design volume, schema or tolerance. The selected diagonal now uses the separate
metric proof above. Keep both profile and
incidence checks on the active faces. No owner decision is pending.

**30 December 2026 · Capability · Material removal.**
[FieldCraft 7](https://github.com/jeffwitz/fieldcraft/pull/7) merged at
`960b37dd` after the engine test on a finished step, a rib and a
convex bevel. Only the bevel produced the redundant-grading warning.
[389](https://github.com/jeffwitz/SolidCraftTrivariate/pull/389) records
the oblique termination blocker without changing geometry.

[Stock layers](capabilities/operation-dispatch.md#material-removal-by-stock-layers)
allow independent groups of cuts to use different constructors in a
single native body. An intact stock section is required between groups.
A general inset around an intersecting tool remains open. Retain the
legacy constructors and the existing sharp-edge and trace checks.

**30 December 2026 · Capability · Successive finishes.**
The [kernel grading change](https://github.com/jeffwitz/SolidCraftTrivariate/pull/388)
merged at `287170a39` after [T2](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52742746677),
59 solver library tests and 11 integration tests. A direct load on the
finished step and rib changed the grids and preserved the resultants.
This does not certify local stress or reproduce the reviewer's stiffness gap.
Track the command warning in [FieldCraft 7](https://github.com/jeffwitz/fieldcraft/pull/7).

[Oblique end supports](blockers/2026-12-30-oblique-end-supports.md)
were refused at this stage. Both experimental end treatments failed
geometric checks. The exact terminal treatment above supersedes this blocker.
No owner action is needed.

**30 December 2026 · Capability · Native edge grading.**
[Full T3 and paired T4](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52715697347)
passed on kernel `836792f5` and FieldCraft `35e32b29`. With owner approval,
kernel [387](https://github.com/jeffwitz/SolidCraftTrivariate/pull/387)
and FieldCraft [6](https://github.com/jeffwitz/fieldcraft/pull/6) merged
in order, preserving both histories and tested trees. Those verdicts
predate the following work.

[Native grading](capabilities/parent-spline-analysis.md#grading-at-shoulders-and-supported-sheets)
also inspects concave edges between boundary knot spans. Report
whether the resulting plans match support-only grading at the same pitch.
Nonmatching subdivisions still rely on the partial-contact rule.

The [first paired run](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52701433177)
passed all 18 T3 suites. T4 stopped at the compilation of an existing
thermal test. The next FieldCraft revision uses the model's tabulated
amplitude conversion in that test. Its load and assertions are unchanged.
The [second run](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52711468520)
used FieldCraft at `671d532a`. The workspace preflight reproduced five
further failures. The grid probe regression now checks the full solver
name in all three refusals. Two existing commands use distinct SolidCraft
icons. The hover test fits the complete panel in its virtual window.
The status line joins diagnostic lines while preserving the original in
the error log. No solver code or numerical threshold changed. The final paired run passed.

The [operator audit](capabilities/finish-routing.md) reviewed 267 changes.
All 37 initial public histories replayed on the default route, including
the three meeting bevels with no extra vertex cut. The native solver
passed 57 library and 11 integration tests locally. These engineering
checks do not establish coverage of arbitrary models. The independent
review still reports refusals of successive finishes with non-rational
support normals, ineffective reentrant-edge grading on finished solids,
and combination cuts with crossing tools.

Review operator retirement only after checking replacement coverage.
No additional result viewer work, deletion or merge is authorised here.

**30 December 2026 · Capability · Terminal edge selection across hosts.**
The owner requested an [audit of existing operators](capabilities/finish-routing.md),
recovery of outstanding selections, default use in SolidCraft and FieldCraft,
broader engineering regressions and a full T3 at integration. Keep the two
PRs in draft. No merge or deletion was requested. Extra cells in the
[edge planner](capabilities/edge-layers.md) remain transient.

| Operation | Verified path | Boundary of the result |
|---|---|---|
| Classify edges and joints | Rational transport, exact dihedral signs, region ownership, landing constraints | Requires verified selected chains. A mixed-turn end requires a verified terminal sector |
| Insert a layer | Least outer support closure or a joint minimum cut for outstanding caps, with vertex-link and separation checks | Creases follow both region IDs and the copy map. No new persistent CAD volumes |
| Joined tool ends | [Signed stock frame](capabilities/finish-routing.md) for selections between an axial plane and lateral planes, including a contour crossing an erased Boolean seam | The stock incidence must pick one common axis. Each named side and witness remains mandatory. |
| Cylinders and successive edits | [Angular sweeps](capabilities/edge-layers.md#cylindrical-support-and-ordered-edits) with split prisms, mixed meridians and staggered contact stations. Prove clearance on the sharp source or resolve on the changed boundary | No operation reordering. Non-ruled supports and inconsistent landing constraints can refuse |
| Free margins | Transfer contact guides on common clocks or projected fibres. Opposite entries and independent rails share guides while retaining each operation, size and contact profile | Full verified supports, positive free depth, exact traces and strict orientation. Approximation bounds carry through the dilation |
| Intersecting bands | Directed stations on orthogonal chambers, both sides of the material, rational mitres and spherical joints. Three bevels keep their common tip | Positive remaining core, compatible contact widths and verified chamber layout. The separately requested vertex cap still removes additional material |
| Finish against a prior bevel | [Trim the ruled profile and slide free stations in the terminal plane](capabilities/edge-layers.md#finishes-ending-on-an-oblique-plane). Preserve the selected edge and check the remaining land | Requires perpendicular metric supports and a qualified end. Measuring on the diagonal needs a separate profile bound |
| Place and certify | [Contact and termination checks](blockers/2026-12-29-layer-placement.md) include trace equality, strict span orientation or isolated simple vertex zeros, and rational STEP sphere recognition | Temporary view only. Global coverage for arbitrary arrangements and local stress accuracy remain open |
| Resolve SolidCraft selections | `Construction::place` uses compact placement or checks the named layer chain. Both support owners, sign and witness are required. The Model ribbon exports a separate companion | No rewrite of the CAD operand. A refused history remains host-only. A successful export still awaits independent checks in FieldCraft |
| [Paired study](capabilities/fieldcraft-handoff.md) | Model → FieldCraft reopens the edited design using keep. A separate choice opens a fresh study. Model → Volumes IGA stays local | Requires the paired launcher and fork. Replacing the document breaks the pairing. Recheck stale sets and run Solve again |
| Apply IGA data | The paired build resolves terminal operations and mixed axes on native parents by default, including selected cone, torus and sphere faces. Pressure integrates on the trace. Supports act on its active controls | Constructive history and agreement with the live B-rep required. Surface exchange alone does not enable IGA |
| [Merged planar selections](capabilities/fieldcraft-handoff.md#planar-faces-continued-across-tool-boundaries) | Exact adjacency across a common sewn edge with matching oriented carriers | The host still needs a named seed, the same role, trim and integral checks. No continuation by distance or point contact |
| [Exterior displacement](capabilities/parent-spline-analysis.md#exterior-displacement) | Search the native displacement norm on the clipped exterior windows. The paired engine exposes the witness, numerical gap and a separate display sample | No stress bound, no volume extremum. A limited search keeps its explicit gap. |
| [Physical probes](capabilities/parent-spline-analysis.md#physical-probes-and-isolated-vertices) | Retry from span octants and minimize physical distance at clamped steps. Evaluate displacement at declared isolated zeros | The physical envelope is unchanged. Stress stays undefined at a zero. A missing inverse still yields no reading |
| [Analysis order](capabilities/parent-spline-analysis.md) | Degree at least three, through eight only where required by the parent. Local Gauss orders include at least degree plus one, 12 at simple vertex zeros and 10 on direct neighbours | Elevated degree can increase cost. No global degree change or convergence claim |
| [Prismatic edge selections](capabilities/finish-routing.md#intrinsic-section-of-prismatic-tools) | Try the exact profile once before local placement. Recover a signed section for tools incident in a single direction | Verify the original sharp body. Keep its original route for ambiguous or uncertified replays |
| [Contact reuse](capabilities/edge-layers.md#reuse-of-exact-contact-corrections) | Share exact angular rows within one build and reconstruct the full star of moved sites after corner repair | No chart reuse across passes. Final trace and orientation checks apply to every cell |
| [Host proof arithmetic](capabilities/edge-layers.md#exact-evaluation-in-the-host) | Shared integer products for section derivatives and composed rational profiles | Unchanged proof degree, geometry budget and refusal on unresolved signs |
| Load-boundary grading | Optional two-level bisection at loaded face edges and their neighbours, including partial traces. Keep the required support breaks | Requires a surface load. No change to existing grade settings or CAD. Check convergence separately |
| [Whole-face traces and grid size](capabilities/parent-spline-analysis.md#whole-face-equations-and-automatic-spacing) | Exact tensor elimination after a complete homogeneous weight check. Estimate grid couplings before joining and [check the constrained assembly](capabilities/parent-spline-analysis.md#matrix-budget-after-trace-elimination) before quadrature, including mapped reaction slots | General collocation for partial or incompatible traces. Only automatic sizing may enlarge spacing. An impossible explicit spacing is refused |
| Numerical equilibrium | Blocked gradient products and compensated assembly. Verify rigid modes before taking differences. Correct a failed parent equilibrium only on free components | The force and free-residual limits remain `1e-8`. Equilibrium alone does not qualify local stress |

SolidCraft now displays construction, regularity, the profile bound if
present, file format and verification status separately from mechanical
results. A change listener clears both summaries. The compression crates
are included in the reproducible Rust notice inventory.


**29 December 2026 · Capability · Shared operation constructors.**
See the [dispatch matrix](capabilities/operation-dispatch.md) before
adding a constructor. Placed SolidCraft histories and native FieldCraft
steps now share selection by operation, stock, profile and tool frame.
The [original obstruction](blockers/2026-12-29-crossing-bores.md)
still applies when specifically requesting two separated sweeps.

| Operation | Verified path | Boundary of the result |
|---|---|---|
| Two blind perpendicular drills | Synchronized projection with both floor events. Three quadrilateral charts at a simple tip, paired tetrahedral subdivisions at a simultaneous one. The two trimmed bottoms retain their own face identities | Cartesian entry planes. Require positive ordered lanes and a complete trace cover. A single blind drill meeting a through drill still needs far-wall clearance |
| Tilted circular through cuts | One elliptic sweep or two synchronized strips on the common normal. Native supports on a tilted cylinder and pressure on the end face give 1200 N reaction on both examples | Opposite openings in box stock. A pair needs distinct entry plane families and a certified interior grid. Tilted blind ends, side breakouts and unresolved tangencies refuse |
| Two crossing through bores | Exact equal-radius construction and bounded synchronization include shared turns on the same side. A blind tool can stop wholly inside the through void. Paired circular graphs can use a longer pole handle under the existing cubic profile enclosure | A box and an isolated Cartesian pair. Require a complete native trace cover. A profile enclosure does not bound the intersection location |
| Two closed cubic contours | Rebuilt the [archived mixed job](results/mixed-separated-field.md#two-intersecting-cuts) without the saved body. Both field spaces at the original depth retain the frozen energies and dimensions on both grids, plain and rounded. The same operations at full depth also balance | The [signed C5 desktop job](capabilities/canonical-crossing.md#shared-desktop-reception-2026-12-21) remains a separate historical run. Arbitrary transverse spline sketches are not imported from the FieldCraft timeline |
| Blind and through spline cuts under end pressure | The native parent solver balances 2400 N in both cases. The original blind CAD included two singular backing prisms. A disposable analysis copy reuses the section fan for those prisms. The saved CAD is unchanged | The initial blind parent solve refused before preparation. These are engineering checks on the plain piece under a different load from the archive. No local stress or convergence claim |

The [operation contract](capabilities/operation-dispatch.md) now includes
`tests/spatial_tools.rs`. Six new STEP files were each read as one valid
solid by FreeCAD. Adaptive OCCT integration of the STEP surfaces agreed
with independent cylinder section integrals within 0.00008 mm³ on those
examples. These are geometry checks, not bounds on seam movement or stress.
The native engine regression for intersecting bottoms selects the two
trimmed faces independently and checks both areas, the pressure resultants
and the trace controls. The original host chord gave 60.704 mm² instead of
61.050 mm² on the larger floor. Limit the default verification chord by the
cylinder radius without relaxing the area check or changing analysis knots.

The original [transverse edit](capabilities/transverse-profile-cut.md),
[mixed construction](capabilities/mixed-sweep.md) and
[orthogonal partition](steinmetz.md) remain available. No deletion, T3,
T4 or merge. No owner decision is needed for these checks.

**29 December 2026 · Capability · Paired native history and analysis.**
[FieldCraft review 6](https://github.com/jeffwitz/fieldcraft/pull/6)
at 98684aef pins kernel 9edad5f08. T4 builds that fork against the actual
kernel candidate. [Kernel review 387](https://github.com/jeffwitz/SolidCraftTrivariate/pull/387)
and the paired host review remain drafts. No release or merge.

| Capability | Local verification | Limits |
|---|---|---|
| [Named edge edits](capabilities/rolling-edge-context.md) | Six exported histories solved by the engine, including a boss foot, a merged recess and vertical rounds before the floor | Exact admitted chains and signed faces only |
| [Two tool directions](capabilities/solidcraft-column-timeline.md) | Loaded block and bracket, both with a support spanning the stock section. Two kernel tests include 50 poses | [Crossing bores](blockers/2026-12-29-crossing-bores.md) use the shared dispatcher. Tilted through cuts use the separate spatial construction above |
| [Native supports and grading](capabilities/parent-spline-analysis.md) | Native edge grading includes concave boundary span pairs after finishing. Y bore with component supports and driven extension. At 8 mm the shoulder test gave 0.205840 N mm with 48,936 unknowns using E = 70,000 MPa and Poisson ratio 0.33 | Partial shoulders only. Keep the column mode for existing steps. No singular stress qualification |
| [Module review](plans/2026-12-28-module-review.md) | 17 of 90 candidates retained by dependency checks. 73 could be disabled in limited build probes | No removal or archive tag. Approval required before retirement |

Targeted checks during this series passed. The solver ran 38 library
and seven public tests. Eighteen compact construction tests and 14
engine checks including the heavy native steps passed before adding
crossings. Sixteen engine checks passed with the crossing tests. The
additional operation checks cover 50 cylinder pairs, 55 certified
polynomial caps and nine analytically incompatible side clocks. T2 includes
the named geometry checks, T3 retains the original sketch job and T4
requires the native spline solve and the five named crossing and tilt checks.
The SolidCraft
adapter type-checked on wasm32. The first T2 stopped at import ordering. The local Cargo formatting
check passed after sorting the re-export. The graphical interface and the hosted
T3 and T4 were not exercised. The updated Rust inventory has 245 test
targets and 74 examples across the four complete groups.

**28 December 2026 · Capability · Native prescribed components.**
[Parent analysis](capabilities/parent-spline-analysis.md#prescribed-components)
supports component masks and driven displacements on selected records.
Axis-plane supports use the host's checked world direction. The eight load
tests include 50 two-frame steps and conflicting or underconstrained
restraints. Inclined normal constraints are outside this Cartesian contract.

**28 December 2026 · Capability · Complete validation tiers.**
[Validation](validation.md) retains the full T3 inventory in four Rust
groups and adds paired FieldCraft T4 for release candidates and changed
main overnight. The [timing replay](plans/2026-12-28-validation-tiers.md)
and 21 driver checks passed. Hosted elapsed time and the first paired
run remain open. No qualification run, merge or distribution change.

**28 December 2026 · Capability · Combined qualification and integration.**
[Kernel PR 385](https://github.com/jeffwitz/SolidCraftTrivariate/pull/385)
merged 370–384 into main at c7c48c918. The tree matches bce9af53d,
which passed [T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52372178162)
against b0b63df71 on attempt 1. All 18 suites passed and all 19 log
digests matched. Eleven additional native analysis tests passed locally.
[Personal FieldCraft PR 5](https://github.com/jeffwitz/fieldcraft/pull/5)
merged 1–4 and the preceding IGA work into main at a84411a99.
Its tree matches be5dc2578. Desktop and CLI builds and 32 focused checks
passed. Replaying the pocket and drilled block retained the two solutions
and ten exported tables. Desktop interaction was not exercised.
Crossed drill axes, unrestricted interacting edge treatments and local
stress qualification remain open. The subsequent
[validation design](plans/2026-12-28-validation-tiers.md) preserves
all T3 suites and pairs a separate T4 with the fork.

**28 December 2026 · Capability · Native face transfer.**
[Boundary correspondence](capabilities/parent-spline-analysis.md#selection-transfer-on-native-parents)
now drives support elimination and loaded-span quadrature from the same
analysis-local map. It exposes selected controls, integrated weights and
reduced vector slots. Eleven targeted tests passed including clipped loads,
non-matching traces and a seeded index oracle. The adapter exposes results
on main in the personal fork. That revision required full zero supports. No new geometry class,
T3, merge, tolerance, persistence or owner decision.

**28 December 2026 · Capability · Transverse construction frame.**
[Principal-axis intake](capabilities/material-cells.md#native-analysis-in-a-principal-axis-frame) admits parallel cylinders in box histories on any coordinate axis. Replayed joins may repeat the single unchanged output name. Ambiguous split names are refused. Public horizontal block and bracket STEP comparisons passed. Crossed drill axes and transverse sketch planes remain open. No new format, merge, or owner decision.

**28 December 2026 · Capability · Native FieldCraft load sets.**
[Parent elasticity](capabilities/parent-spline-analysis.md#multiple-supports-and-loads)
at 0d090af58 supports several fixed faces, independent pressures, global
tractions, distributed total forces and gravity in one static solve.
Eight focused kernel and six fork command tests passed. An embedded
four-round R2 pocket rebuilt from the public rectangular floor history
reopened with both negative pocket walls fixed. The two pressures,
one shared force and weight gave (−487, −183, 28.06501) N on
35,299.94103 mm³ with balancing reactions. Shared constraints count once
in face tag order. Partial or nonzero prescriptions on native parents,
support moments and local stress qualification remain outside this
change. No generated campaign, T3, desktop deployment or owner decision.

**28 December 2026 · Capability · Edge contexts.**
[Rolling edge ledger](capabilities/rolling-edge-context.md) records the long plate on all axes. Exact straight contact, full end ownership and the scaled global proof passed the focused checks. On five-parent pocket stock the four exterior corners pass from either incident parent, preserving all interface records. An independent OCCT comparison of one edge found no material difference. The same entry point now covers native tangent chains, a three-edge interior vertex, ordered returns and the existing trihedral bevel. A subsequent round can continue on a reloaded result only after exact prefix verification. General interacting corners, missing history and incomplete seams remain open. The same ledger links native load and transverse-axis work.
On that stack the FieldCraft command reopened a floor-rounded pocket with
two supports and four loads, a drilled block and a drilled angle bracket.
All three passed the volume and force checks. Separate reference checks
of the full edge, the seam, two corner treatments and both drilled parts
found one valid solid and zero measured material difference in either
direction. This does not certify local stress or editing of general
intersecting finishes in the host. No merge or T3 requested.

**28 December 2026 · Capability · Whole stock fillet.**
[Native full-edge rounding](capabilities/full-stock-fillet.md)
keeps the original end surfaces and face lineage. Only the corner is
cut away. The exact stock restriction and positive chart proofs passed
on 50 seeded stocks and their rotated, translated and scaled copies.
Both curved references reimported as one valid STEP solid with zero
measured extra material. Independent point probes, pressure resultants
and volume quadrature passed. The native IGA solution on each complete
body gave continuous displacements at 1,683 paired interface samples.
Original end preservation is now covered for this single-span polynomial
class. Open work includes genuine rational weights, multiple spans,
interacting treatments, host editing and local stress accuracy.
No owner decision, tolerance, default route or solver change.

**28 December 2026 · Capability · Original station surfaces.**
[Whole rolling strip](capabilities/rolling-original-ends.md) now
intersects the rolling envelope with every original section including
both caps. Support contacts can extend past the cut. The proof covers
the selected edge on a single polynomial stock of total degree at most
two subject to clearance and contraction. Four checked tests passed,
including 50 seeded shapes and their transformed copies. Solid assembly
with inherited end identities, STEP and analysis checks come next.
No owner decision or default route changed.

**28 December 2026 · Capability · Non-ruled rolling sections.**
[Polynomial continuation](capabilities/polynomial-rolling-walls.md)
preserves both curved supports and the opposite walls of a single
constant-weight polynomial parent. Four tests passed including 50 seeded
bodies and their similarity copies. The biquadratic section reimported
as one valid STEP solid. A uniform surface bound below 3.801e-5 mm,
independent contact probes and a pressure solve on both fillet faces
were checked. The previous smooth saddle body was reproduced byte for
byte. Its STEP differs only in the export time. No solver or host change.
Open work includes preserving original ends, variable input weights for
the solid, several source spans, interacting and variable-radius rounds,
and mechanical accuracy beyond equilibrium. No owner decision changed.

**28 December 2026 · Capability · Smooth rolling knots and direct loading.**
[Station knots](capabilities/smooth-rolling-spans.md) keep the same eight
design volumes at degree at most six. The entire selected saddle interval
now passes the independent STEP and volume checks and a native pressure
solve on the two fillet faces. Exact reinsertion certifies C1 at the
interior knots. Four additional tests passed, including 50 seeded nets
and similarity copies. The section still has purpose-built end cuts.
Original end preservation, interacting edges, general rational volume
continuation and local stress accuracy remain open. No owner decision,
default route, solver or host change.

**28 December 2026 · Capability · Closed sections on skew surfaces.**
[Native section construction](capabilities/rounded-nurbs-section.md) now
closes the bounded rolling surface on trilinear parents. The separate
section has eight volumes, eleven joins and a global nonoverlap proof.
FreeCAD read one valid solid. The independent planar fillet check,
four section tests with 50 seeds and their similarity copies, and
17 contact, surface and corner regressions passed. The closing surfaces
follow the trim stations. Preserving existing end faces, general weighted
volume continuation and host editing remain open. The most accurate
saddle example reaches degree 14, beyond the current IGA limit of seven.
No change to the original body or owner decisions.

**28 December 2026 · Capability · Bounded rolling surface.**
The [new envelope](capabilities/curved-rolling-envelope.md) produces a
regular rational patch tangent to both exact support restrictions.
The saddle example uses 60 controls for 512 proof intervals. Its
certified surface deviation is below 1.412e-6 mm. An independent
two-offset calculation checked 66,625 Cartesian points. Three tests
passed including 50 seeded shapes and their transformed copies.
This stage returns a surface only. Volumetric continuation, end treatment
and mechanical admission remain separate. No change to owner decisions.

**28 December 2026 · Capability · Rolling contact on curved supports.**
The [native contact predicate](capabilities/curved-rolling-contact.md)
isolates a constant-radius branch on two adjacent faces of one
injective, single-span rational parent. It checks inward orientation,
whole-support uniqueness, clearance from the remaining walls and
continuation between proof intervals. Six tests passed, including 50
weighted nets and their similarity copies. A 2 mm ball on the saddle
example continued across 512 intervals from station 1/5 to 4/5.
This supplies contact enclosures only. The [surface treatment blocker](blockers/2026-12-28-general-surface-finishes.md#follow-up-on-the-contact-stage)
still covers the envelope, solid trim, endpoints and varying radii.
No host, solver, clearance tolerance or owner decision changed.

**28 December 2026 · Capability · Junctions in curved native parents.**
[Mapped junctions](capabilities/trihedral-chamfer.md#mapped-junction-on-curved-supports)
preserve exact NURBS restrictions on an isolated parent with a global
injectivity certificate. The three trims are parameter fractions. The
millimetre chamfer remains restricted to orthogonal stock. The separate
entry point passed 50 rational nets and their similarity copies. FreeCAD
read one valid saddle solid at the independent volume of 41,930.97075 mm³.
The native solve balanced the analytic pressure vector on the curved cap.
Local stresses, physical rolling trims and continuation across parent
seams remain open. No change to a default, host command or tolerance.

**28 December 2026 · Capability · Qualification of PRs 365 through 368.**
[Merge 42f0d5d1b](https://github.com/jeffwitz/SolidCraftTrivariate/commit/42f0d5d1b0a2350422f1f19863aeaf24432bf12c)
preserves all four commits and the exact tree of
[the successful T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52293007949).
The aggregate verdict passed all 18 suites across ten groups on
9b9f552b2 against f29dd8081. The compact partition and curved layout
remain opt-in. The trihedral operator still requires orthogonal stock.
Junctions on arbitrary curved surfaces remain deferred. No new owner
decision or desktop deployment is required for this record.

**28 December 2026 · Capability · Three incident chamfers.**
The [explicit native operator](capabilities/trihedral-chamfer.md)
continues the four vertex charts into the complete supported stock
with matching faces. Independent boundary integration passed on 50
stocks and their transformed copies. FreeCAD read one valid solid with
zero measured difference in both directions on the example. Native
pressure balanced 1,666 N. The full stock must be orthogonal with
unambiguous design ownership. This does not cover trimmed junctions,
fillet ends or local stress qualification. No desktop or default change.

**28 December 2026 · Capability · Locked rational section layouts.**
The optional [bridge search](capabilities/section-bridges.md#curved-outlines-and-through-openings)
now checks cut clearance against rational walls. The [locked library reader](capabilities/section-replay.md#curved-source-intervals)
restores exact oriented subintervals, including automatic ray splits.
A four-parent eccentric annulus reopened in a fresh process, retained
eight outer and four inner intervals, reversed a height edit byte for
byte and refused a broken interval. Review this extension of the earlier
polygon-only scope before release. No change to default construction,
host permissions, arbitrary profile edits or analysis admission.

**28 December 2026 · Capability · Facing through cuts.**
The optional [compact strategy](capabilities/planner-corner-supports.md#selection-capacity)
retains corner capacity and wall identities. The two-triangle input
audits at 7 blocks versus 96 on the original automatic path, both at
174,990 cubic millimetres. Nine compact tests passed including 50 seeded
pairs, similarity copies and native edge preparation. Leave the automatic
partition and support pins intact. A default change requires a separate
decision. No analysis or general optimality claim.

**28 December 2026 · Capability · Rational interface enrichment.**
The [native parent solver](capabilities/parent-spline-analysis.md#rational-contacts-in-the-native-parent-space)
detects varying denominator ratios exactly and raises shared interior
field multiplicities by direction. The bore-clamp regression gives
0.469638 N mm and 56,724 free unknowns at 6 mm with balanced 500 N.
All 28 library and 7 public parent tests passed. CAD and the strong
trace equality are unchanged. No general convergence or stress claim,
desktop deployment or new owner decision.

**28 December 2026 · Capability · Research history consolidation.**
PR 363 merged at 82be7fa62 with the exact tree of
[the successful T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52261649691).
The [research index](reviews/2026-12-28-research/README.md) records
the eight research branches, their replay tools, retained counterexamples
and unresolved gates. Section contact proposals stay offline and the
free-end stress and displacement gates remain open. No new owner
decision or production change. The earlier T3 covers PR 363 only.

**28 December 2026 · Capability · Native integration candidate.**
The integration branch combines the 63 commits from main at 7a86339f1
through 5bb5740be. The production delta check caught a newly public
elasticity helper and a duplicate planar determinant. Use the shared
vector and planar operations, preserving the solver API and arithmetic.
The edge generality check and 16 qualification driver tests passed.
Run the ten T3 groups on the integration revision with that main base
and check their aggregate verdict and PR jobs before merging. The
FieldCraft fork is a separate repository. Previously recorded missed
scientific gates and the free-surface exclusions still apply.
No change to the default route or qualification criteria.

**28 December 2026 · Capability · Saved step on ordered returns.**
The [host regression](capabilities/compact-floor-round.md#saved-step-on-ordered-returns)
builds three incident designs via SolidCraft and reopens each embedded
study in FieldCraft using only a copy of the saved file. All three kept
five native parents and the named clamp and balanced 500 N. All 15
named geometry tests and the latest 93 plugin checks passed. The six
archived bodies reproduced byte for byte. The two-surface trim and
corner exclusions [remain open](blockers/2026-12-28-general-surface-finishes.md).
No desktop installation, stress qualification, generated campaign, T3
or merge. No new owner decision.

**28 December 2026 · Capability · Oblique extrusion frames.**
The [explicit native floor operators](capabilities/compact-floor-round.md#oblique-extrusion-frames)
accept a rational oblique unit height. The named test compares all
homogeneous controls and interfaces through independent rotation,
translation and scaling for constant and bounded eased laws. No host
selection change, generated campaign, T3, merge or owner decision.

**28 December 2026 · Capability · Bounded spline normals.**
[Opt-in normal certificate](capabilities/compact-floor-round.md#certified-normal-length-on-spline-walls)
for regular nonsquare speeds with rational endpoint jets. The test
includes rational quadratic and polynomial cubic rails. The width
audit now preserves all signed 128 bits, and the optional solver
uses native degrees through seven. A more curved case fails closed.
[Unresolved trims](blockers/2026-12-28-general-surface-finishes.md)
include free surface pairs, larger returning tools and cone apices.
No stress validation, variable host mode, generated campaign or T3.

**28 December 2026 · Capability · Shared radius stations.**
The [new explicit profile](capabilities/compact-floor-round.md#shared-stations-for-smooth-radius-changes)
uses common rail stations and zero radius slopes at curvature changes.
The named slot, rounded rectangle and polynomial-speed cubic passed.
No change to the default affine law or scalar host command. The new
generated suite, T3 and merge were left out. No owner decision.

**28 December 2026 · Capability · SolidCraft terminal finishes.**
The optional [placed export](capabilities/solidcraft-column-timeline.md#terminal-floor-history-in-the-placed-export)
now replays named terminal finishes. The compiled component passed the
93 installed-harness checks including the three incident histories.
An earlier incomplete staging directory caused unrelated commands to run
without their fixtures. The rerun included the full tests folder.
No desktop install, native operand change, T3, merge or owner decision.

**28 December 2026 · Capability · Mixed-degree native analysis.**
[Native parents](capabilities/parent-spline-analysis.md#mixed-degree-regression)
preserve fourth and fifth degrees in geometry, pressure, exact joins
and field evaluation. Five named solver tests and one spherical pressure
check passed. Six offline bodies solved at two quadrature orders.
The lower quadrature stress failure stays documented. No stress
qualification, generated campaign, T3, merge or owner decision.

**28 December 2026 · Capability · Rolling across a prior round.**
The [ordered floor edit](capabilities/compact-floor-round.md#rolling-across-a-prior-round)
now constructs an exact sphere, torus or cone at a single incident
right angle including the upright continuation. Three named host
comparisons passed in both directions. Eleven named compact tests
passed. The generated suite, T3 and merge were left out by request.
General surface blends and multiple intersecting returns remain open.
No owner decision.

**28 December 2026 · Capability · Noncircular moving frames.**
The [paired floor constructor](capabilities/compact-floor-round.md#noncircular-spline-strips)
uses the existing exact offset certificate on a spline wall. The named
three-span cubic case keeps 24 parents and 54 interfaces with a varying
radius. OCCT adaptive volume matches the independent section integral
to 0.00001 mm³. A handle edit invalidating the normal certificate fails
atomically. Ten named compact tests passed. No general surface-surface
blend, rolling across a prior round, smoothness claim across curvature
jumps, host radius-law control or new IGA qualification. No generated
campaign, T3, merge or owner decision.

**28 December 2026 · Capability · Swept radius on paired floor strips.**
[Recovery notes and replay](capabilities/compact-floor-round.md#recovering-the-edge-work)
separate three incident treatments from a continuously varying radius.
A spatially affine radius now composes exactly on the original straight
and circular strips. The slot and rounded recess retained 24 and 28
parents, respectively, and their interface records. OCCT read one valid
solid each. Independent section integrals gave the same volumes within
0.00001 mm³. Nine named compact tests and three historical tests passed.
A saved SolidCraft fillet still specifies one size. The variable law is
an offline kernel entry point without a new wire format. No IGA
qualification, generated campaign, T3 or merge.

**28 December 2026 · Capability · Incident floor setbacks.**
[Named floor edits](capabilities/compact-floor-round.md) now preserve
successive intersecting bevels and a round terminating on an earlier bevel.
Eight named compact tests passed. Four direct SolidCraft exports gave one
valid solid each on both sides and zero measured directed material
differences in OCCT. A round followed by another round on the next side
can also roll up the vertical edge. Replacing that history with a single
miter changed material by 1.216077 mm³ on the checked recess. Keep the
refusal. No desktop rebuild, generated campaign, T3 or merge.

**28 December 2026 · Capability · Native FieldCraft steps.**
The [personal fork](https://github.com/jeffwitz/fieldcraft/tree/f76a8b848d6905206588b78d92716c2918aee596)
pins the solver and geometry at 7cc0c1beb. The native volume options
are explicit on sharp designs. Old grading settings still select the
previous sharp-column implementation. Imported boundaries remain ineligible.
The [host procedure](capabilities/parent-spline-analysis.md) ran via
solve.run with named faces on six embedded studies. The sharp slot gave
0.392506 N mm and 0.00261583 mm at the loaded corner. The round slot,
mixed miter, unequal opposite fillets and paired fillet and chamfer
operations on one recess or two counterbores all solved. The desktop
compiled. The tests used the engine without exercising the graphical
forms. Remaining limits include a single normal pressure and fully fixed
face on the native path, converged stress at restraints, and edits touching
previously treated corners. No T3, merge, upstream request or owner
decision.

**28 December 2026 · Capability · Ordered floor finishes.**
The [floor edit](capabilities/compact-floor-round.md) resolves named
straight or circular wall chains on a sharp two-level source. Adjacent
sides can be requested together. Separate operations can mix fillets and
chamfers on disjoint chains. Opposite fillets use a knot in the intervening
wall when necessary. Reuse of a changed edge or corner is refused before
publication. The previous single smooth loop remains available. The seven
public compact tests passed. Twelve targeted STEP pairs including different
radii and separate counterbores gave one valid solid each and zero measured
directed material differences in OCCT. No generated campaign or T3.
The [support correction](capabilities/parent-spline-analysis.md) is in this
stack. On the supplied one-corner R1 check, increasing support transfer
from two to four contacts at 12 mm changed strain energy from 6.369648 to 6.369658
N mm. Reducing spacing to 6 mm gave 6.481668 N mm. The
reported 6.71547 Tet10 value remains above both. This sensitivity check
does not exclude locking elsewhere. No stress qualification, default
switch, merge or owner decision.

**28 December 2026 · Capability · Support propagation.**
The [parent space](capabilities/parent-spline-analysis.md) grades the free
neighbor touching a clamp along the same side. Only support knots continue
to the second ring. The public nonaffine slot regression changed from
0.362332 to 0.392506 N mm at 38,001 unknowns. The parent integration suite
passed, including all 19 vertical compression inputs. Half-wall pressure
gave 358.787 N mm against 362.310 supplied independently. A single supported
corner remains a sensitive case. Keep the column route available and do not
infer convergence of local stress. No owner decision, T3 or merge.

**28 December 2026 · Capability · Sharp floor junctions.**
The [floor operator](capabilities/compact-floor-round.md) now solves shared
offsets at sharp intersections, retaining the original partition. A four-sided
cap and a mixed line/arc recess both passed the two directed OCCT material
checks against the independently rebuilt SolidCraft solids. The mixed recess
has a certified isolated first-order map zero. The [parent solver](capabilities/parent-spline-analysis.md)
uses a local change of variables there and refuses stress at that vertex.
Support for ordered history edits and host selection is next. No owner
decision, changed default, T3 or merge.

**28 December 2026 · Capability · Parent queries and rounded host steps.**
The optional [native field](capabilities/parent-spline-analysis.md) exposes
geometry checks and physical probes to the FieldCraft fork. Its saved IGA
step rebuilt the terminal R1 fillet from each SolidCraft history and ran
through `solve.run` on both the slot and the rounded rectangular pocket.
Both embedded studies were reopened and solved again. The same solver
consumes the pressure and the actual named support limits. A split wall
kept its unselected half free. An independent one-span regression places
the support limit inside the cell and checks the free side and force balance.
The scoped adapter accepts one fully fixed face and one pressure face,
uniform or clamp grading. Imported boundaries remain ineligible. A support
endpoint can still have a singular stress. General load combinations,
jointly treated corners and stress convergence remain open. No default
change, T3, merge or owner decision.

**28 December 2026 · Capability · Closed floor supports.**
The [compact edit](capabilities/compact-floor-round.md) accepts mixed
quadratic strips, either lateral axis and a selected annular recess
with hanging neighbours. It preserves the design partition. Named checks
cover the slot, both rounded rectangles and each of four annular floors
individually, including transformed inputs. The sharp-corner control
still refuses. A terminal history adapter requires named incident faces.
A STEP volume check on narrow rational spans needs adaptive integration.
The [side-study correction](../scripts/experiments/compact_floor/README.md)
supersedes the coarse Tet10 comparison. No convergence or peak stress
qualification follows from it. Multiple successive rounds remain open.
No default change or owner decision.

**28 December 2026 · Capability · Cubic analysis on native parents.**
The optional [Rust field](capabilities/parent-spline-analysis.md) retains a
single displacement lattice per regular design parent. It consumes oriented
partial interfaces and design boundary regions directly. Support grading
uses one exchange of original knots between neighbors. Integration spans
never replace design parents. The R1 replay now has 24 field supports
in place of the earlier 110 analysis windows. The deepest and intermediate
meshes still differ in corner displacement. Keep the one-sided stresses
and avoid inferring convergence from a single FEM comparison.
The source builder still excludes the two horizontal histories. Next verify
solution sensitivity on more nonaffine loads and bind region selections to
host revisions before desktop adoption. No default change or owner decision.

**27 December 2026 · Capability · Optional SolidCraft to FieldCraft review.**
Check the final material against an independent B-rep. Keep S7 separate
and the unified section planner opt-in.

The [desktop handoff](capabilities/fieldcraft-handoff.md) now passes
fillet and chamfer records intact for FEM. The R1 slot replay retained
the bottom round in STEP. FieldCraft reopened the solved tetrahedral
study and refused the unsupported native route. The separate rounded
spline experiment is diagnostic only. The production column solver
still needs a general construction for edge finishes. Keep the sharp
slot for displacement and energy checks. Moving the clamp off the slot
creates a separate stress study. The [inspection revision](https://github.com/jeffwitz/fieldcraft/tree/37c028b938717c7566c4ff581e690b20e2b24fb9)
retains raw peaks and samples live IGA fields on paths. No change to
the default route or request for an owner decision.

The transfer profile loads only the handoff guest. The separate
[embedded editor](capabilities/embedded-edge-treatments.md) remains in
the trivariate plugin. The [sketch fan](capabilities/triangular-edge.md)
handles convex longitudinal edges. The [material-side prism](capabilities/prism-insert.md)
is an offline upper circular lip experiment. The compact [floor
editor](capabilities/circular-pocket-floor-chamfer.md) accepts circular
chamfers and refuses floor fillets. The 102 charts of the R1 blind slot
diagnostic were built independently of the 24 sharp column volumes.
The [compact floor round](capabilities/compact-floor-round.md) now edits
the native sharp parents in Rust. On the R1 slot it preserves the 24 design
volumes and 54 interfaces. FreeCAD found a single valid solid and zero
measured material difference in either direction against the SolidCraft
STEP. The earlier Python study read those 24 parents and used 110 temporary
analysis windows. The earlier 102 were analysis charts in a different
parameterization. Compare the number of spans and the local cubic basis
sizes before comparing free equations. Many windows in the Python study have
a single span in one direction, limiting reuse of smooth basis functions.
Retaining the CAD parents establishes no solver cost advantage. Keep the
two support locations separate. The contact stress at the fixed wall
remains mesh sensitive. Next connect the supported
geometry to the native study adapter with face lineage and separate analysis
checks. Retain the current desktop refusal until then. No owner decision.

The earlier 19-history check covered the element library only. Before
the fix the FieldCraft **command** rejected 7 histories at 6 mm and 6
at 3 mm. On `capability/host-face-seams` analysis windows follow vertical
host seams. The command now admits 19/19 at both sizes (20,816 and
129,168 elements). The slot has 10 and 62 elements below 0.2 scaled
Jacobian respectively. Four split-face selections solved with uniform and
clamp-graded cubic fields, including a single half wall. These integration
checks do not qualify stress, arbitrary B-reps or non-column histories.

The [paired SolidCraft command](capabilities/fieldcraft-handoff.md) opens a
new FieldCraft study from the active history in an isolated profile.
The [FieldCraft fork](https://github.com/jeffwitz/fieldcraft/tree/main)
supports optional Hex20 grading at fully fixed and re-entrant edges.
Mesh divisions can propagate along connected strips. The counterbore
with re-entrant grading at 6 mm uses 47,736 free equations and gives
0.000347907 N mm. The automated desktop handoff through Solve on the
slot balanced a 500 N resultant. The graded Hex20 mesh retained 20
warnings below 0.2 scaled Jacobian. Review mesh quality before use.
The current command counts above supersede the earlier library-only
check. Transfer does not update an existing study across edits.
Keep the [cubic grading](capabilities/column-elasticity.md) option.
On the supplied slot project, grading the fixed wall at 4 mm gave 79,110
unknowns, 0.002695801 mm at (80, 0, 0) and 0.394044035 N mm, clearing
the three requested checks. Axial refinement propagates. Neither check
qualifies convergence. Preserve the native design, shared traces and
defaults. No upstream submission or new owner decision requested.

The optional face study passes the final independent pair on the flange and
pocket. The [loaded seat](blockers/2026-12-27-annular-pressure.md) fails
both tolerances on the original local check. The new
[directional study](results/pressure-shoulder/README.md) passes both
axisymmetric controls, then passes energy (0.431013%) and fails
displacement (0.515462%) on all 320 plate probes together. The original failure
stands. A [separate independent FEM review](results/pressure-shoulder-review/README.md)
and local replay with 455,641 nodes put the unchanged joint field
within both targets (−0.073491% energy, 0.153877% displacement locally).
Close the review on this plate without further tuning. The reference
uncertainty and a new held-out transfer remain open.
Keep old routes and the defaults.
The private replay, independent rounded draw and real laboratory set remain
external gates. No T3 or default switch on this review branch.

[Paired traction probes](results/column-traction/README.md) on the installed
plate at 4, 3 and 2 mm show decreasing maxima beyond 1 mm from the
shoulders and a nonmonotone peak at the loaded edge. Keep the
annular accuracy gate failed. The new offline grading option leaves
the installed solver and geometry unchanged.

The fork gates IGA on the construction source. An imported B-rep,
including its import timeline inside an embedded project, cannot select
or run IGA. FEM and grid keep the geometry sets. A constructive source
is a candidate until volume construction and host verification succeed.
Ten focused FieldCraft tests pass, including the same solid exported to
STEP, saved as a project and reopened. On the isolated desktop, the
import has FEM and Grid choices and the original design retains IGA.
The fork uses the existing FieldCraft geometry sets and static step.
Mesh → IGA edits that same step's spacing and grading. No new shape
partition or job format. Check Model for IGA-only studies checks the
design inputs without requiring FEM elements. The solve verifies native
face ownership, coverage diagnostics and restraint. Mixed studies retain
FEM checks. Span visualization and independent validation of local wall
stress remain open. No owner decision is needed for this isolated work.

## Active contracts

- [Fixed owner decisions D1–D10, U0 and U1](decisions/fixed-owner-decisions.md) remain binding.
  One native geometry per recipe revision; deform before repartitioning;
  keep design identities. Rust production only. No fallback around D8.
- Read [CAD to IGA](rtd/reference/cad-to-iga.rst), the [edge handoff](plans/2026-12-04-hard-problems-handoff.md)
  and the [embedded cap contract](plans/2026-12-06-embedded-cap-contract.md) for geometry work.
- [Validation gates](validation.md) · [active specifications](capabilities/) · [blockers](blockers/).

## Capability matrix

| Area | Available | Boundary / next proof |
|---|---|---|
| Public elasticity reference | [Nine editable designs, two lug steps and independent stress checks](results/public-fem-replay/README.md) | Sixty-six spline and 59 primary TETRA10 solutions. Both coordinate-only checks failed. Shoulder accuracy after grading is exploratory. |
| Successive finishes | [Rim and floor profiles on an earlier bevel](capabilities/edge-layers.md#finishes-supported-by-a-previous-bevel) on temporary layers | Perpendicular active planes, certified local offset and named ancestry required. |
| Rolling edge contexts | [One selection API](capabilities/rolling-edge-context.md) · Exact straight reductions, tangent floor chains, interior three-way rounds and bevel junctions. | Complete isolated edges and exterior edges shared by two prisms. The latter requires a full internal seam, free ends and opposite-rail clearance. |
| Whole curved edge | [Full rolling strip](capabilities/rolling-original-ends.md) and [native solid](capabilities/full-stock-fillet.md) · Constant radius on two curved walls, both original end surfaces and six source lineages retained. | One isolated polynomial parent, total degree at most two and one owner per face, subject to clearance and chart proofs. General weights, several spans, interacting edges and local stress accuracy remain open. |
| Shared interior motion | [Offline transfer review](results/native-conforming-hex/motion.md) · 19 conforming meshes, 18 pass the fixed-grid Hex20 determinant check after moving. | Reject the moved flange. Require metric control, separate map and export certificates, smoothness and affine tests. Keep native parents and the shared-trace solver unchanged. No owner decision required. |
| Cubic sharing on the hex partition | [Exact diagnostic](results/native-conforming-hex/spline.md) · 528/652 whole interfaces match after oriented closure and C0 cubic extraction, covering 4/18 multiparent public histories. | 124 records have unequal weight functions up to scale. Keep shared traces available. Smoother knots, compatible weights and mechanical verification remain open. No product change or owner decision required. |
| Native conforming FE mesh | [Offline claim from trivariate columns](results/native-conforming-hex/README.md) · 19 public vertical histories give conforming Hex20/Quad8 and pass host determinant checks at the nominal 6 mm target. | Seven have distortion warnings. Two linear meshes fail validity. [H0](capabilities/curved-hex-analysis.md), boundary error and mechanical qualification remain open. No product, CAD or default change. No owner decision needed for this diagnostic. |
| Mixed outlines | [Closed arcs and continuous bands](capabilities/material-cells.md) on the optional placed path | 19 public vertical histories give one valid solid each with zero measured differences in both directions against SolidCraft STEP. Two transverse controls refuse on the vertical path. Both pass the opt-in principal-axis frame. Private replay and new blind set pending. |
| Active timeline | [Common placement](capabilities/solidcraft-column-timeline.md#one-placement-command) in the companion, offline command and paired analysis adapter. | Strict exports remain available. A separate candidate never edits the saved design or qualifies local stress at a singularity. |
| Material | [Regular sections and concave disk spans](capabilities/regular-sections.md), [native parents and checked coefficient widths](capabilities/native-nurbs-volumes.md) | Explicit wide construction covers regular column charts, assembled incidence, JSON and split-edge STEP. Host storage remains i64. No internal cut becomes a design wall. |
| Section intake | [Partial removal containment](capabilities/partial-removal-containment.md) before planning and restore | Reject unsupported stock intersections. No new Boolean construction. |
| Ordered cells | [History, arrangement and assembly](capabilities/material-cells.md) | Explicit `--cells`, `--cells-relative` and `--placed` (relative contacts, source continuity, hidden events, planar retries). General spline and plugin routes unchanged. |
| SolidCraft columns | [History translator](capabilities/solidcraft-column-timeline.md) with verified initial names and upright and floor edits, and separated Cartesian tool frames on native export | Intersecting cutters refused. Require independent host verification. |
| Lot 2 | [Overlay and curved separation](capabilities/planar-overlay.md), [two corners](capabilities/two-corner-columns.md), [separators](capabilities/column-separators.md), [cavity supports](capabilities/cavity-supports.md), [oblique gaps](capabilities/projected-hole-gaps.md), [smooth rims](capabilities/smooth-stock-collar.md) and [bounded curved and straight tools](capabilities/bounded-events.md) | Opt-in only. Keep exact and displaced bodies separate. |
| Column heights | [Local closure](capabilities/column-height-closure.md) for affine extrusions | Offline. No global field qualification. |
| Column weights | [Fixed clocks](capabilities/column-weights.md) and [explicit normalization](capabilities/column-clocks.md) | Internal weights only. Cross-column analysis admission remains open. |
| Loaded step | [Directional grading](capabilities/column-elasticity.md#optional-directional-grading-at-a-loaded-step) on a shared trace at a loaded level | Explicit offline experiment. Twelve focused tests pass including 50 generated steps in two frames. [Independent comparison](results/pressure-shoulder-review/README.md) replicated. No stress admission. |
| Horizontal loads | [Explicit cubic cap groups](capabilities/column-elasticity.md#optional-pressure-on-horizontal-caps) | Offline. No automatic host identity or stress admission. [Independent FEM study](results/column-face-loads/README.md) includes the unstable first pair and the separate follow-up. |
| Parent spline field | [Native elasticity through degree eight](capabilities/parent-spline-analysis.md) · direct 3D geometry, strong partial traces, local support grading and multiple load sets | Optional FieldCraft fork. Cartesian component restraints, driven translation, independent loads, reactions by face. Regular maps and certified simple vertex zeros only. No local peak qualification. |
| Pocket floor finishes | [Oriented prisms, ordered edges and certified spline normals](capabilities/compact-floor-round.md) · ordered rounds and chamfers with saved-step replay, variable normal sections in the offline kernel | Two common levels or a single connected-cap finish with additional levels above the band. A surviving straight edge can meet a prior plane or round on orthogonal strips. Reusing an edge, larger second tools and general surface blends remain unsupported. |
| FieldCraft adapter | [Native parent procedure](capabilities/parent-spline-analysis.md) · [step method decision](decisions/2026-12-27-fieldcraft-step.md) · [fork build and use](https://github.com/jeffwitz/fieldcraft/blob/main/docs/iga.md) | Explicit native IGA for one supported body, axis-plane symmetry and frictionless supports, active face inspection, pressures, distributed loads and gravity. The earlier column method remains available. |
| Installed study | [Saved design to FieldCraft](capabilities/column-study.md) · Six installed replays, including three edits | Optional desktop companion. No automatic live update or stress admission. |
| Private review | [Local count and eight saved-design slots](capabilities/private-column-replay.md) | Six public checks and two transverse refusals only. Custodian retains held-out inputs. |
| Column mechanics | [Rust strong field](capabilities/column-elasticity.md) on vertical columns through cubic planar degree; local branch extends exact assembly across height-tiled lateral interfaces | Offline. 50 generated layouts and the named rod/lever solves pass on the work branch. No T2/T3 or host qualification; no default migration. |
| Field | [Optional cubic column solve](capabilities/column-elasticity.md#optional-smooth-cubic-field) and [Strong trace study](results/native-column-traces/README.md) on stored extrusions | Offline enriched field and [local refinement](capabilities/column-elasticity.md#optional-stress-refinement). Direct rational Q2 identification fails. No default solver change. |
| P1–P3 | [Refine](capabilities/section-refinement.md) and [search](capabilities/section-search.md) using one closure | Opt-in only. Keep [corner supports](capabilities/planner-corner-supports.md); no held-out claim. |
| P4 | [Locked height edits](capabilities/section-replay.md) and opt-in immutable revisions | Experimental; no format freeze, host undo or independent hole moves. |
| P5–P6 | Curves, pockets and route retirement remain open | No removal before independent U0 coverage, host and mechanical gates. |
| Delivery | [Native body and feature decisions](decisions/fixed-owner-decisions.md) | Active STEP or replay changes require full T3. CAD validity is not solver admission. |

## Current work

- [FieldCraft native solver](plans/2026-12-27-fieldcraft-native-solver.md#desktop-integration-check) · Stages 1 and 2 verified on the public plate. Keep the 0.10.1 desktop separate. Optional fork persists static method and settings, discards invalidated IGA fields and warns on sharp peaks. The [paired draft](https://github.com/jeffwitz/fieldcraft/pull/6) supports side faces, Cartesian symmetry and gravity. Keep the existing solver until saved steps and loaded-edge grading have native equivalents. No submission upstream or release without owner authorization.

- [Optional cubic field](capabilities/column-elasticity.md#optional-smooth-cubic-field) · Shared traces on partial vertical walls, with simple interior knots, affine and non-affine factor checks and Q2 retained. Five focused tests and the original 22 solves pass. No host change. The follow-up adds opt-in stress refinement and two-sided parent probes. All seven tool tests pass, including seeded stepped pairs. The two-grid change is diagnostic. The stacked bosses still give a smaller discrepancy with uniform refinement. Non-affine height remains separate.
- [SolidCraft to FieldCraft](plans/2026-12-27-solidcraft-to-fieldcraft.md) · 27 December working plan. Pause free-end experiments and indicator tuning. Retain the old paths. The public baseline built seven controls. The optional route builds all 19 vertical controls. Six saved designs including edits reopened in FieldCraft. Eight lab slots proposed, pending independent selection. No private histories inspected.
- [PR #362](https://github.com/jeffwitz/SolidCraftTrivariate/pull/362) integrated #360–362 at 7a86339f1 after [T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52013217184) passed on the identical tree. The later optional cubic and refinement branches are outside that qualification.

- [Wide column construction](capabilities/material-cells.md#checked-wide-construction) runs the shared planner, native assembly, JSON and split-edge STEP with checked i128 controls. Use `wide_columns HISTORY STEM --placed` for the independent replay. The 11 public mechanics histories, 16 boss cases and five width probes matched the experimental native bytes, contacts, clocks and STEP data sections. Independent FreeCAD construction with the declared placements gave one valid solid and zero measured difference in both directions for each. The five width probes used `check_placed_cells.magnified_limits`. The seeded constructor test covers 50 boxes in two frames. These are engineering regressions. Keep ordinary storage and host defaults pending end-to-end gates.

- [Column elasticity](capabilities/column-elasticity.md) now reads checked native bodies offline. On the 11 public bodies at 4 and 6 mm the Rust regression matched every active count and the prototype work to within 4.33e-12 relative. All eleven now come from the Rust wide constructor. The snapshot is a regression expectation only. Next mechanics gate is a real clamp and face pressure against independent FEM. No host solve or private replay is implied.

- [Wide body replay](capabilities/native-nurbs-volumes.md#checked-parent-coefficient-storage) checks complete coverage, declared interface maps, orientation and lossless JSON. On the eleven new public histories, sixteen step-through-boss cases and five width probes the checked experimental builder supplied 32 assembled inputs. The ordinary Rust library read all 596 volumes including 122 outside i64. Replay the same histories through the wide builder to check parity. Keep the geometry and mechanics gates paired. The external field prototype uses volumetric loads and support. Its private solve results have not been independently replayed here.

- [PR #359](https://github.com/jeffwitz/SolidCraftTrivariate/pull/359) integrated #338–359 into main at `3d328109b`. All 22 PRs are merged. [Full T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51922395963) passed all ten groups and final verification on `08c557c75`. The merge has the identical tree `274768bfd9b1dc60d7f88b93123aad5cad08e897`. The [initial run](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51921189742) failed on 15 opt-in fixtures. [Explicit column replay](validation.md#column-recipes-in-the-published-geometry-replay) now requires their atomic legacy refusals and positive native reconstruction. All 280 records passed locally and in CI. The new route remains opt-in.
- The independent reviewer reports 117/150 and 11/32 disks in the standard build, 131/150 and 23/32 disks in the checked width experiment. The frozen draw required 115/150, 21/32 disks and zero incorrect solids. On 27 December the independent reviewer reported matching all 131 successes on the production wide constructor, including identical body bytes, contacts, clocks and STEP data sections. This satisfies the external parity check for this revision. Private histories remain unavailable for local verification. Repeat the regression after outline changes.

- [Parent coefficients](capabilities/native-nurbs-volumes.md#checked-parent-coefficient-storage) support checked i128 and arbitrary integer control nets. The new reader round-tripped 506 parent records in 25 JSON files, including 112 outside i64. Exact extraction produced 1,376 spans. Inputs came from the checked width experiment (five limits, 16 two-boss histories) and the standard build (four public controls) at `5b0b3e497`. This checks individual volumes only. Keep the assembled route opt-in and its ordinary storage unchanged. The wide constructor now carries those controls through assembly and export.

- [Planar column symmetries](capabilities/material-cells.md#planar-column-symmetries) retry rejected columns in signed frames and disclose the generated quadrant clock on the individual placement path. A reflected clock requires a fresh arrangement and full contact checks. The seeded eight-view replay had no verdict changes. The standard build assembled 57 of 60 histories (three disk refusals in every view), the checked width experiment 60 of 60. All four public controls also assembled in eight translated and scaled views. These are engineering checks. Keep the blind draw separate.

- On the individual placement path isolate both radical-line quadratics exactly and pair by certified centre-line sign. Split the original membership witnesses and discard an irrational circle pair only when no incident boundary survives. Any retained endpoint or ambiguous order refuses. Check the short and long slot volume against rectangle plus disk and keep the exposed intersecting bores refusal.

- For proposed cuts and column corners, two straight portions of one entity and source span with adjacent parameter ranges form a single design side. No angular tolerance is used. Retain the actual bend in every chart and certificate. Replay the 16 two-boss histories in tests/regressions/nominal_walls with the checked width experiment and the 60 seeded histories. Distinct sources remain distinct even at a small angle.

- The default for individual contacts is exactly COLUMN_RELATIVE times local size. Use `--placed --cap-mm 0.001` or `placed_cells_with_cap` with a positive decimal in millimetres to tighten it. Check the ceiling during selection and after physical restoration. Legacy whole-tool translation retains its earlier policy. Replay the scale series and compare the two-flat disk with and without the explicit ceiling.

- [Individual placement](capabilities/material-cells.md) is available offline. The owner accepts declared bends within the local budget. Nine of twelve public histories assemble and pass both directed differences. [Hold the switch](blockers/2026-12-25-material-cell-switch.md) for the angle, tangency, width migration and remaining scale change. The checked 128-bit build is an isolated experiment. An explicit ceiling is available for large parts. No production qualification, laboratory models or IGA admission.

- [Owner decisions](decisions/2026-12-25-ordered-cells.md) freeze individual shape fixes and set the relative column budget to 10⁻⁶. [Ordered cells](capabilities/material-cells.md) assemble all 22 in-scope gestures. The 50 mixed cases and two actual host frame exports passed both directed STEP differences. These are synthetic controls. [Hold the switch](blockers/2026-12-25-material-cell-switch.md) for native width, scale invariance, mixed placement and migration tests. Defer IGA work. Keep the laboratory set private.

- [Local height closure](capabilities/column-height-closure.md) checks both directions on the same side of each wall. On the public decimal input with normalized clocks it removes the opposite-direction obstruction. One contour obstruction remains. Do not infer solver admission. Resume contour closure and global constraints only after the material switch.

- [Recessed openings](capabilities/cavity-supports.md) reuse the extreme ray construction only if no ring or separator survives. Keep the two-pocket case exact and the crossing bore explicitly bounded.

- [Bounded events](capabilities/bounded-events.md) can translate an affine removal relative to a fixed curved stock. Keep both the tool shift and event envelope. The exact path is unchanged.

- [Timeline intake](capabilities/solidcraft-column-timeline.md) uses `snapshot-timeline` with `build_columns` to translate a restricted live history into an exact candidate. Keep 5–10 laboratory histories private. The external review of `a6abaa924` supersedes the contour-only inference. It reports 90/340 complete two-direction matches and 2,590/5,737 incompatible cross-column walls. These are exploratory external observations, not a local qualification.

- [Projected gaps](capabilities/projected-hole-gaps.md) separate openings that overlap along both sketch axes. The two early grid failures pass in the original 50-case generator after ranking planar candidates before P1. Additional counterbores on round stock can still reach the level C cost limit. Keep geometry and IGA admission separate.

- [Smooth stock](capabilities/smooth-stock-collar.md) has an internal polygonal core. [Independent STEP checks](reviews/2026-12-25-overlay/mixed.csv) include four disks and the combined counterbore case. Height knots and partial walls still need field checks.

- [Planar overlay](capabilities/planar-overlay.md) now certifies disjoint curved loops in histories with other crossings. The public combined case and 50 variants pass. The private 300-case review is external exploratory evidence.

- [Public regression replay](reviews/2026-12-25-overlay/README.md) covers both archives and additional combined operations. Judge bounded geometry against a displaced reference. Reserve 5–10 laboratory histories for independent evaluation, including round stock and counterbores. Keep them out of development.

- [Clock normalization](capabilities/column-clocks.md) works on a separate history. Retain the source maps. Fixed-clock alignment remains strict. No owner decision is needed for these optional experiments.

- [Column separators](capabilities/column-separators.md) keep a curved outer chain intact while partitioning distant holes. Coverage and skew gates still apply.

- [Two-corner faces](capabilities/two-corner-columns.md) use paired fans in optional columns. Independent volume checks include overlapping pockets at different depths. No owner decision.

- Bounded mode now checks swept boxes against other curves and returns one certificate per translated tool. Unresolved pairs refuse.

- [External exact replay](results/external-overlay-review.md) passed at `16fd3a5e8` with 42/50 complete and no false solids. The draw is spent. Keep the 200 exploratory cases separate. Keep the seven public regressions separate from private data.

- The optional common weights preserve internal cut clocks. The public development check still finds incompatible ratios between columns. Keep the strong trace method. No weak coupling or mechanical promotion.

- A through slot that disconnects the stock must refuse before export. The overlay checks connectivity across complete column incidence.

- [T3 for #337](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51761325178) passed all ten groups and verification. #330–336 merged as `5fcf025a5` with the tested tree of `71f6fc122`. The combined #359 qualification supersedes the earlier two-stage plan. Exclude the pilot branches.

- [Native column traces](results/native-column-traces/README.md) pass on 299 interfaces
  across 22 bodies with shared trace nodes and element-local lifts. The primary
  load screen missed one stress gate. After refinement all 54 mechanical
  checks passed, but the one-ring marking rule covered one entire coarse grid.
  Next control refinement cost before solver integration.
  No owner decision.

- [Layered replay](reviews/2026-12-24-corpus25/README.md#physical-height-columns)
  completes 21 of 22 layered histories, including raised material and the
  full-width step. The separate chamfer route brings the native union to
  22 of 25 known examples. No default change. No owner decision.
- [22 crossing histories](reviews/2026-12-24-corpus25/crossings.csv) now build
  whole bodies from uncut profiles. Both SolidCraft STEP and independent
  FreeCAD constructions agree on material in the development replay.
  This separate set adds no cases to the 25. Keep D8 and U0.
- Lot 0 rejects five unsafe removals and a previously accepted revision.
  All five are explicit CLI refusal tests after the first qualification failure.
  The separate [overnight T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51674436416) passed for #332 at `c4a4df872` only.
- #324 integrated #309–318 at `77871e1d`, the tree qualified by [18/18 suites](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51415877930).
- #326 integrated #319–322 and #325 at `c68d5d9d`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51435671201), [locked policy](capabilities/section-replay.md) covers all six proposals.
- #327 at `cf380df1`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51439087234) on the [validation gate](validation.md). Plain notes and already marked nightly revisions avoid redundant builds.
- #328 at `5a905a00`: [T2 + module checks](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51444142552), not T3. [Mixed openings](capabilities/section-bridges.md#reentrant-and-oblique-openings-in-separate-chambers): 19/20 A or B, one D8 refusal and a [conforming-view limitation](blockers/2026-12-23-contracting-section-view.md).
- [Hosted T3](validation.md#independent-t3-verdicts) splits ordinary Rust targets across two runners. Both logs, examples and doctests are mandatory; the local command is unchanged.
- P1 can bound curved maps. P3 is polygonal. Next: curved search, then locked hole moves. Keep D8; no waiver requested.
- Preserve the restricted local NURBS edge constructor as P5–P6 porting research; full-complex trace propagation and qualification remain open ([handoff](plans/2026-12-04-hard-problems-handoff.md#prior-parametric-nurbs-edge-prototype-to-preserve-for-p5p6)).
- The 502 inputs and reviewer examples are development only. No reserved draw,
  host permissions, solver admission or default planner switch.

[Previous status and evidence](archive/status-through-2026-12-23.md) are historical.
Keep this page short: replace the active line for a batch; put detailed evidence in the owning contract.
