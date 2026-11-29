# Project status

Updated: 2026-11-29. Integration target: `main`.
The parent edge-treatment specification was inspected at
`87ab5416aba3d353201a53cda9f9df59e1cf5c5a`; its original execution base was
`24ab67bad1e953c1d6587b2f7bb139b7b9e6552a`. The design-B-rep/SolidCraft
addendum starts at `864f15264b9c5b29455b871a0974663866f1c1eb`. Luna branches
start from the current `origin/main`; the coordinator reviews branch ancestry
and the complete diff before authorizing each agent commit.

## Current goal

Complete the generic native chamfer and fillet path in the Rust trivariate
kernel and SolidCraft adapter. Requests act on an audited native block
complex, not on recipe names or fixture dimensions. Refusals are typed and
atomic. The plugin maps persistent host selections to the kernel API, shows
the result status, and never substitutes a host B-rep operation silently.

The V-rep block partition remains internal to the kernel. SolidCraft receives
the design B-rep: faces and edges are grouped by explicit feature and sketch
entity lineage, with exact maps back to V-rep patches. The partition is shown
only in an opt-in diagnostic view. Knot insertion and spans used for geometry
or integration are not new design solids. Report any necessary topology
change explicitly.

Read the normative [edge-treatment capability contract](capabilities/edge-treatments.md),
the [design-B-rep capability contract](capabilities/design-brep.md), the
[ordered implementation plan](cad/edge-treatments-plan.md) and the
[design-B-rep/SolidCraft addendum](cad/design-brep-solidcraft-addendum.md).

## Fixed owner decisions

| ID | Decision |
|---|---|
| D1 — ownership | The kernel owns native bodies. A host-only operation on one changes its visible status to `host only`. Mechanical solves require a native body. |
| D2 — approximation | Certified approximation defaults to `APPROX = 1 µm`. It is configurable per request. A value above 10 µm requires an explicit request field. |
| D3 — persistence | Store the native operand in a sidecar in the document companion directory, keyed by host feature identity and content hash. STEP carries only the key and hash. Continue reading legacy STEP-comment operands. |
| D4 — regularity | CAD edits allow a zero Jacobian only on a declared contact rail and require strict regularity elsewhere. A zero there is not by itself a geometric or IGA rejection. Qualify analysis for the actual basis, integrability, coverage and quadrature; a strict positive-Jacobian certificate is sufficient in many cases, not universally necessary. |
| D5 — order | Qualify lines and circular arcs first, certified offsets of general rational curves next, and vertex junctions last. |

## Capability matrix

| Capability | Status at baseline | Campaign target |
|---|---|---|
| Affine cell edge edit | Local cell construction exists | Use only as a kernel primitive behind audited-complex admission |
| Bracket cap rails and inner return | Fixture-specific paths exist | Route through generic edge-span construction and remove special paths |
| FieldCraft bore mouths | Fixture-specific path exists | Route through generic operator |
| Annulus rims | Family-specific paths exist | Qualify through generic operator with declared contact rails |
| S3 stock rim and offset rail | Family-specific path exists | Use certified curve/frame construction or typed refusal |
| Design B-rep export | `export_step` serializes the audited V-rep partition shell and labels faces `feature:block:side` | Separate design-B-rep export grouped only by exact operation/role/sketch-entity lineage, with bidirectional maps to V-rep patches; typed refusal when lineage or exact carriers are missing |
| SolidCraft selection and persistence | SolidCraft 0.51.2 drops semantic STEP face labels. STEP-free `ImportRecords` probes now pass for a cube, rectangular through-hole, blind pocket, cylinder and circular bore; none exposes semantic face/edge identity. See `docs/cad/solidcraft-records-vocabulary.md` | Connect a kernel-produced design B-rep and `DesignTopologyMap`; qualify semantic identity through topology-changing edits. STEP remains portable export |
| General 3D junctions | No campaign-wide coverage | Support the declared junction set; typed refusal for the rest |

## Team and branches

The coordinator owns frozen APIs, schema decisions, `lib.rs`, CLI dispatch,
Makefile, `docs/STATUS.md`, integration and reports. The direct-record probe
was committed to `main` at `864f152`; its synthetic scope and limits are
recorded in the capability contract.

The addendum is now active on `main` after coordinator commits `145d6d1`
(design-B-rep and direct-record contract) and `73bd582` (analysis regularity
at declared contact rails). The polygon-lineage blocker note was reviewed and
integrated as `1dbb260`; Luna-G's independent analytic oracle was reviewed
and integrated as `e793067`.

The owner approved strict sketch-lineage input v2 in
`docs/decisions/2026-11-29-sketch-lineage-input-v2.md`. The contract requires
explicit operation and segment IDs and adds no generated IDs or migration
shim.

Current addendum work:

- Luna-F: R1.1-R1.5 direct-record baselines are measured and integrated;
  continue R1.6-R1.14 and R2 reference-lifecycle probes, then the record
  writer/plugin after the gates.
- Luna-G: independent analytic expectations for R1.1-R1.5 and the first
  recipe-only polygon topology oracle are integrated. Four strict v2 prism
  fixtures have frozen expected topology; 111 v1 recipes are counted as
  `LineageUnavailable`, with no generated identities.
- Luna-B: implement strict `sketch_layers_v2` lineage on the polygon planner,
  then design B-rep and topology-map work after the host gate.

Agents use isolated branches based on current `origin/main` and do not update
this file. The coordinator reviews ancestry and the full diff before every
agent commit. Luna-G's independent closed-form oracle for R1.1-R1.5 and
Luna-F's SolidCraft 0.51.2 baselines for the unit cube, rectangular
through-hole, blind pocket, full cylinder and circular through-bore are
integrated. All five closed bodies passed the in-scope analytic measures,
selection, recompute and save/reopen checks; the four non-cube bodies also
passed STEP readback. `face_origin`
round-trips as source face indices but is not exposed as semantic identity;
host-generated handles are not stable semantic names. R1.6-R1.14 and the R2
reference-lifecycle scenarios remain open. Polygon planner lineage is not yet
implemented: legacy input has only loop IDs and segment ordinals, which
cannot safely serve as semantic identities. The strict v2 format is approved;
threading IDs through the planner remains outstanding. See the blocker note
and `docs/decisions/2026-11-29-sketch-lineage-input-v2.md`.
The owner's D6 reference-rebinding proposal also remains pending explicit
approval.

## Open blockers

- The current SolidCraft 0.51.2 STEP import did not expose semantic STEP face
  labels through `model.faces` or `model.edges`; this blocks STEP as the live
  selection transport. A direct `ImportRecords` route has passed a synthetic
  cube lifecycle probe (enumeration, selection, recompute, geometry edit,
  undo/redo and save/reopen), but no kernel-produced design map has been
  connected and no topology-changing edit has been qualified. See
  `docs/blockers/2026-11-29-edge-step-label-persistence.md` and
  `docs/cad/solidcraft-direct-records-probe.md`. Do not use host-generated
  display names or geometric-only matching as semantic kernel provenance.
- The current STEP writer exports one face per V-rep boundary patch and uses
  coarse labels such as `feature:block:side`; it is not the host design B-rep.
  The kernel needs a separate exact export using explicit
  `(operation, role, sketch entity)` lineage. Existing builders do not
  consistently preserve that tuple to the audited boundary, so missing
  provenance remains a typed export/selection blocker.
- The strict `sketch_layers_v2` contract for explicit operation and directed
  segment IDs is approved, but the polygon builder has not yet threaded those
  IDs into its boundary patches. Do not derive them from coordinates or
  normalized vertex order. V1 recipes do not receive generated IDs and are not
  eligible for semantic design export.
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

P1 is active. The STEP-free probes establish a SolidCraft transport path for
five simple bodies, not a design-export capability. Current gates are the
remaining host vocabulary matrix R1.6-R1.14, the R2 identity decision and
lineage threading under the approved strict v2 input. R1.1-R1.5 analytic
expectations and host measurements are independently checked. The bounded
oracle suite is available as `make check-design-brep` and is included in
`make check`. The design export,
`DesignTopologyMap`, and sidecar round-trip remain unimplemented. Do not wire
P2 treatment requests into the SolidCraft ribbon before A1-A3 pass.
No generic chamfer/fillet coverage is claimed. Existing family paths remain
historical evidence until admitted by the generic request and audit path.

## Deferred work

T-splines, THB convergence campaigns and broader multipatch-analysis studies
are out of scope for this edge-treatment campaign.
