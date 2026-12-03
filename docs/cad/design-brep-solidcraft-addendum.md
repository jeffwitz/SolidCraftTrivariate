# Design B-rep and SolidCraft direct-record addendum

**Kind:** Capability extension to P1 of the edge-treatment campaign.
**Starting revision:** `864f15264b9c5b29455b871a0974663866f1c1eb`
**Integration target:** `main`
**Active specification:** [design-brep.md](../capabilities/design-brep.md)
**Parent plan:** [edge-treatments-plan.md](edge-treatments-plan.md)

This addendum must pass its host-identity and design-topology gates before
edge-treatment construction is wired to the SolidCraft ribbon. It does not
change the V-rep partition, certificates or partition-shell STEP export.

## 1. Baseline and owner decisions

At the starting revision:

- `export_step` emits one `ADVANCED_FACE` per exterior V-rep block side with
  coarse `feature:block:side` labels. Feature strings do not identify design
  entities.
- No builder threads `(operation_id, role, sketch_entity_id)` to each
  exterior patch, and no production `DesignTopologyMap` exists.
- SolidCraft 0.51.2 does not expose semantic STEP face labels through
  `model.faces` or `model.edges`.
- A STEP-free cube probe proves that `timeline.add` accepts inline
  `ImportRecords`; it verifies enumeration, selection, recompute, a
  topology-preserving scale edit, undo/redo and save/reopen. It does not test
  kernel lineage, curved carriers or topology-changing edits.
- `face_origin` was included in the probe's body record but its semantics are
  unqualified.

D1–D5 in `docs/STATUS.md` remain fixed. The addendum's D6 proposal is **not
approved yet**: do not implement or assume a reference-rebinding policy until
the owner confirms it. The safe invariant meanwhile is no silent rebinding;
reject an edit atomically when references cannot be proven safe.

## 2. Goals and definitions

SolidCraft displays design faces, edges and vertices; the V-rep partition is
hidden except in an opt-in, non-selectable diagnostic view. Each design entity
has identity from operation lineage. The kernel maps design selections to
V-rep patches and chains. Live transport uses only the `ImportRecords`
constructs qualified by the host probes; STEP remains portable exchange and
independent audit.

- **Lineage key:** `(operation_id, role, sketch_entity_id)`. The operation ID
  is the host timeline feature identity for host-driven operations, otherwise
  the recipe operation index. The initial closed role list is `cap_start`,
  `cap_end`, `lateral`, `pocket_floor`, `pocket_wall`, `through_wall`,
  `bore_wall` and `treatment`; only the coordinator can extend it. Sketch
  entity IDs are stable IDs of sketch segments, arcs, splines or loops; omit
  only for roles that do not require one.
- **Design face:** maximal connected set of V-rep patches with one lineage key,
  exact carrier and parameter map. Different sketch entities remain different
  faces even when tangent or coplanar.
- **Design edge:** maximal boundary chain between the same design faces,
  split only at design vertices and carrying explicit edge provenance.
  Operation intersections must carry their parent design faces and exact
  intersection event/curve; an unavailable curve is a typed refusal.
- **Host handle:** host name/index such as `F1:face:5`; a transient selection
  handle, never semantic identity.
- **Record hash:** SHA-256 of the canonical `ImportRecords` read back from
  SolidCraft. A record index is meaningful only for this exact hash and host
  feature. The sidecar is also scoped to the host document identity.

## 3. Work packages

### WP-R1 — SolidCraft record vocabulary (Luna-F; independent assertions by Luna-G)

Probe one closed body per case in SolidCraft 0.51.2. Derive expected values
analytically and independently of host output. Freeze the millimeter
coordinates and source definitions in `tests/solidcraft_direct_records/` before
recording measurements.

| Case | Geometry | Purpose |
|---|---|---|
| R1.1 | Unit cube | Existing baseline |
| R1.2 | 20×16×12 box; 6×6 rectangular through-hole at x=7..13, y=5..11 | Inner loops and loop orientation |
| R1.3 | Same box and opening; blind pocket depth 4 from z=12 | Pocket walls and floor |
| R1.4 | Full cylinder, radius 5, height 12 | Periodic carrier, seam and circular edges |
| R1.5 | 20×20×12 box; centered circular through-bore, radius 5 | Cylindrical wall and planar inner loops |
| R1.6 | Half-cylinder, radius 5, height 12, cut along its axis | Non-periodic cylindrical carrier |
| R1.7 | Closed prism whose outline includes a rational quadratic arc with nonuniform weights | Rational curves and surfaces |
| R1.8 | Closed prism whose outline includes a polynomial cubic spline | Polynomial spline carrier |
| R1.9 | Closed solid with a toroidal boundary patch | Fillet carrier |
| R1.10 | Closed solid with a conical boundary patch | Chamfer carrier |
| R1.11 | Closed solid with a spherical octant patch | Vertex blend carrier |
| R1.12 | Assembled rational B-spline strip with interior C0 knots | Merged carriers |
| R1.13 | R1.5 with exact p-curves, then without p-curves | Whether p-curves are required |
| R1.14 | R1.5 with vertex/edge tolerances 1e-9, 1e-8 and 1e-6 mm | Tolerance semantics |

For R1.2, expected volume is 3408 mm³ and total boundary area is 1720 mm².
For R1.3, expected volume is 3696 mm³ and total boundary area is 1600 mm².
For R1.4, expected volume is `300π mm³` and boundary area is `170π mm²`.
For R1.5, expected volume is `4800 - 300π mm³` and boundary area is
`1760 + 70π mm²`. Luna-G independently derives counts and per-entity areas,
lengths and loops for each frozen record set.

For every case record accepted/rejected and host message, face/edge/vertex
counts, analytic areas/lengths/volume and differences, carrier conversions,
`timeline.compute_all` errors, all face/edge selections, save/reopen, and host
STEP export/readback by OCCT or FreeCAD when available. Probe `face_origin`
with sequential, permuted, sparse integer and string values; query every
returned surface for exposure through `model.faces`, `model.edges`,
`model.body_features` and `timeline.inspect`. Search host schema/help for
per-face and per-edge attributes and qualify each candidate field.

An accepted geometric conversion outside the exact tolerance is recorded as
**accepted with geometric change** and cannot be used for exact transport. A
case that fails save/reopen is unusable. WP-R2 may start after R1.1–R1.5 are
independently checked; remaining vocabulary cases continue in parallel.

Deliver: `docs/cad/solidcraft-records-vocabulary.md` and
`tests/solidcraft_direct_records/vocabulary.json` with host build/revision,
case inputs, measured values, independent expected values and differences.

### WP-R2 — Host reference identity (Luna-F; independent assertions by Luna-G)

Start only after the R1.1–R1.5 matrix is reviewed. Use the R1.3 pocket with
host sketch H1 on its floor, host chamfer/fillet H2 on one opening edge, and
saved selection H3 if supported. Edit the import record set from the same
initial A in each scenario:

- S1 deepen the pocket without changing topology;
- S2 insert a face before H1's record index;
- S3 remove a face before H1's record index;
- S4 split H1's target face;
- S5 reorder records without changing topology;
- S6 save, close and reopen after S1–S5;
- S7 repeat with every candidate identity field from R1.

For each reference, record follows intended entity, silently rebinds, or
reports an error, including host message and timeline state. Any silent
rebind disqualifies that identity source. Deliver
`docs/cad/solidcraft-records-identity.md` and a decision record. The D6 policy
remains pending explicit owner confirmation.

### WP-L1 — Builder lineage (Luna-B)

Add `LineageKey` to the audited design-face records and version the model
schema under the approved decision record. Legacy V-reps remain valid but are
refused for design export with `LineageUnavailable`. Thread lineage at build
time, in this order: polygon sketch planner (convex hosts, rings, fallback
grid and layered pockets), face-profile extrusion, then circular polygons
(bores). Never reconstruct lineage after construction.

When one V-rep patch covers multiple sketch entities, subdivide its parameter
domain into exact, disjoint subdomains covering the patch, one per source
entity. Refuse with `LineageSplitUnavailable` if exact subdivision is not
available. Treatment faces use `(treatment_operation_id, treatment,
chain_id)`; adjacent face lineage persists.

Acceptance: every exterior patch from a threaded builder has exactly one
lineage key; transforms (translation, axis permutation, 90-degree rotation
and representable scales) preserve lineage; legacy records are refused for
design export rather than mislabelled.

### WP-L2 — Design B-rep and topology map (Luna-B)

1. Group connected exterior patches only by complete lineage and exact carrier
   and parameter-map agreement.
2. Select carriers from operations: planes for caps/floors/line walls,
   cylinders for arc walls/bores, ruled or extrusion surfaces for spline
   walls, and exact torus/cone/sphere treatments where qualified. Otherwise
   assemble one rational B-spline carrier exactly. Prove every patch-on-carrier
   relation; refuse with `CarrierUnavailable` when unavailable.
3. Cancel shared coedges within a design face; form oriented outer and inner
   loops. Chain boundary segments into design edges using explicit provenance
   and exact parameter continuity. For operation intersections, use parent
   design faces plus an exact event/curve identity; refuse if absent.
4. Emit p-curves only for proven carrier maps. If no p-curve is available,
   use the host result from R1 to decide whether it can be omitted; otherwise
   refuse with `PcurveUnavailable`.
5. Build bidirectional `DesignTopologyMap`: face to `(block, side,
   subdomain)` patches; edge to ordered V-rep edge chain and incident blocks;
   vertex to V-rep vertex. Every patch has exactly one design-face owner.
6. Audit closed manifold shell, equal design/V-rep volume, and independent
   STEP readback where available. For a closed orientable shell, check
   `V - E + F - R = 2(S - G)`, where `R` is the total number of inner face
   loops, `S` is the number of shells and `G` is the sum of their genera.

Keep partition-shell `export_step` unchanged. Add `export_design_step` and
`export_design_records`, plus CLI `design-brep MODEL OUTPUT`, `design-step
MODEL OUTPUT` and `design-records MODEL OUTPUT`.

### WP-L3 — Records and sidecar (Luna-F with Luna-B)

Use only R1-qualified constructs. Canonicalize faces by operation order, role,
sketch entity and subdomain. Canonicalize edges and vertices using stable
lineage/topological incidence, never coordinates, V-rep block IDs or host
handles. The host-readback record hash binds current record indices; it is not
a replacement for semantic lineage.

Write sidecar `sct-design-map/v1` with host document/feature identity, host
version/revision, canonicalization rule, host-readback record hash, native
operand key/hash, and semantic face/edge/vertex maps to V-rep entities. Exact
rationals use decimal integer strings. On read, verify document, version and
hash. Regenerate from the native operand on mismatch in one atomic timeline
edit; if the operand is missing, identify the body as host-owned and refuse plugin geometry edits. Restore
records and sidecar together through undo/redo and save/reopen.

Acceptance: write → import → readback → map resolution round-trips every
threaded body; corrupt hashes, unsupported host versions, missing operands and
failed references refuse or transition as specified, without partial writes.

### WP-L4 — Plugin (Luna-F)

Wire native extrusion, pocket, face extrusion and bore features to
`ImportRecords`; keep STEP as explicit export. Resolve selection
host-handle → verified sidecar entry → semantic identity → `DesignTopologyMap`
→ V-rep target. Add opt-in non-selectable partition diagnostics and visible
body status. Host downstream references follow only the owner-approved D6
policy. FieldCraft boundary conditions on design faces map to all contributing
patches.

Desktop tests cover R1.3, R1.5 and a corpus pocket, face/edge selection,
downstream sketch, undo/redo, save/reopen, hash mismatch and partition overlay.
WP-L4 cannot ship before WP-L3 and the D6 decision gate.

### WP-G — Independent expected topology and oracles (Luna-G)

Derive expected topology from recipes without reading production builders.
For 2.5D bodies: two caps; one lateral design face per outline entity; for a
through cut, one wall per loop entity; for a blind pocket, walls plus one floor
per floor region; one bore wall per bore unless the qualified host requires a
split. Derive edges/vertices from recipe face adjacency and verify the Euler
relation. Compare analytic volume/area/length, independent host-record hashes,
OCCT/FreeCAD STEP readback, selection identity outcomes and sidecar lifecycle.
Report bodies of unthreaded families by refusal code, not as successes.

## 4. Gates and thresholds

- **A1:** R1 matrix complete; R2 identity decision published. Owner must
  explicitly approve D6 and the identity route before dependent-reference
  policy is implemented.
- **A2:** design exporter and map meet thresholds on the polygon planner corpus.
- **A3:** records writer round-trip and plugin desktop suite pass; only then may
  P2 treatment requests be wired to the ribbon.

| Criterion | Threshold |
|---|---|
| Threaded bodies with design counts differing from independent expectations | 0 |
| Patches without exactly one design-face owner | 0 |
| Accepted patch-on-carrier predicate failures | 0 |
| Design/V-rep volume mismatch | 0 for exact, ≤1e-9 relative for approximate carriers |
| Record write/import/read/map-resolution failures | 0 |
| Silent rebindings in adopted identity route | 0 |
| Untyped errors, panics or partial edits | 0 |
| Builders threaded | Polygon planner, face-profile extrusion and circular polygon at minimum |

Do not lower a threshold after a failed run. Record a reproducible blocker.

## 5. Agent ownership and integration

- Coordinator: frozen types, shared docs/STATUS, schema decisions, CLI/module
  registration, merges and report.
- Luna-F: host vocabulary and reference probes, then records writer/plugin.
- Luna-G: frozen expected values, independent oracles and coverage reports;
  do not inspect production implementation when deriving expected topology.
- Luna-B: builder lineage and kernel design-B-rep/map.

Each agent uses its own worktree and branch based on current `origin/main`.
The coordinator reviews the complete diff and ancestry before authorizing an
agent commit. No agent edits `docs/STATUS.md` or commits before that review.
Keep production review units under about 800 net lines. English for source,
comments, docs and commit messages. Follow the four-tier cadence in
[`docs/validation.md`](../validation.md): use `make check-dev` and
`make check-fast` during development, then targeted `make check-integration`
for changed components. The exhaustive `make check-full`, published-geometry
replays and desktop qualification are T3 milestone checks. `make check` is
the T2 compatibility alias; CI remains manual.
