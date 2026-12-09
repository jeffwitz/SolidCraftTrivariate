# Circular blind pocket in a connected NURBS body

Kind: Capability candidate. `section_patches::blind_pocket_in_connected_body`
composes the circular blind-pocket constructor with lateral interfaces in a
connected `NurbsBody`. Candidate `luna/close-native-blind-pocket` registers
the adapter in typed native history. Kernel/history tests qualify the
admitted lateral-interface class. A headless SolidCraft run now qualifies a
planner-built, two-parent L-profile extrusion with a partial lateral
interface when the selected target is its single-span side arm. This does not
qualify a pocket in the multi-span core parent or arbitrary connected bodies.

## Admitted class

- The input is a structurally valid `NurbsBody` with at least two persistent
  parents and valid interface orientations.
- The selected target is an untreated, single-span, degree-one quadrilateral
  prism. It has no embedded design edges. Its two cap faces remain complete,
  single design-boundary regions.
- The target has one or more incident interfaces. Every such interface is
  lateral (normal axis 0 or 1); distinct target faces and multiple neighbors
  are admitted. Interface regions may be partial rectangles and may coexist
  with exposed design-boundary regions on the same target side.
- Interface parameter maps may use axis swaps and parameter reversals, if the
  exact source body interface audit accepts them.
- A positive rational circular pocket request lies strictly inside the target
  section with exact positive clearance, has a depth shorter than the target
  height, and uses an exact right-handed orthonormal `PocketFrame`.

The target prism and request must also satisfy the existing
`blind_pocket` constructor's complete admitted class. This capability does
not admit interfaces on either target cap, self-interfaces, treated targets,
or embedded design edges on the target.

## Construction and preservation

The adapter creates a temporary one-parent body containing the selected
parent. Each incident lateral interface patch is represented in that view by
a temporary design-boundary placeholder so the existing constructor can
validate full side coverage. The constructor performs the pocket geometry and
returns the target replacement. The adapter finds each placeholder exactly
once in the result, verifies that its parent is among the constructor's
created parents, removes the placeholder from the exterior boundary, and
reattaches the original interface record to that parent.

The original neighbor-side region and orientation are retained exactly. The
merged body is accepted only if exact interface comparison, complete side
coverage and interface orientation validation all pass. Every parent other
than the selected target is cloned unchanged, including its identity, knots
and controls. The input is borrowed immutably; refusals cannot partially
modify it.

## Current backing and limits

The delegated `blind_pocket` constructor defaults to `PreferCompact`. Its
nominal `CompactCoons` result replaces the selected parent with four annular
parents and one central floor-fill parent. Thus a connected input with `N`
parents has `N + 4` parents when the compact construction is selected. If and
only if the compact candidate fails in one of the constructor's documented
fallback classes, it returns `RegularNine` with an explicit reason: that path
replaces the target with nine parents and yields `N + 8` parents. The adapter
does not encode either count into its placeholder remapping; it uses the
delegated `created` identities and checks each remapping is bijective.

The connected tests assert the actual construction mode and its matching
parent count. On the compact-stack derivative, all 50 seeded two-parent cases
used `CompactCoons` (50/50) with six result parents (`N + 4`); none fell back
to `RegularNine`. The three-parent, two-neighbor witness also used
`CompactCoons` and produced seven parents (`N + 4`). The candidate's typed
native history dispatches connected requests to this adapter. Analysis
admissibility remains unqualified by this adapter.

## Exactness and regularity

All geometry and interface comparisons are exact on the quantized rational
input. This adapter introduces no tolerance or geometric approximation. The
geometric certificates and regularity mode of the generated pocket are those
of the delegated blind-pocket constructor; the merged interface and boundary
structure are audited again after reattachment. No mechanical qualification
is claimed.

## Refusals

Adapter refusals include:

- `connected_blind_pocket_input_invalid` and
  `connected_blind_pocket_input_orientation_invalid`;
- `connected_blind_pocket_target_missing` and
  `connected_blind_pocket_target_not_connected`;
- `connected_blind_pocket_opposite_cap_interface_unsupported`,
  `connected_blind_pocket_self_interface_unsupported`, and
  `connected_blind_pocket_target_has_embedded_edges`;
- `connected_blind_pocket_target_not_single_span_prism` and
  `connected_blind_pocket_target_boundary_incomplete`;
- `connected_blind_pocket_interface_transfer_not_bijective` and
  `connected_blind_pocket_parent_identity_collision`;
- `connected_blind_pocket_result_invalid` and
  `connected_blind_pocket_result_orientation_invalid`.

The exact refusal codes of the delegated constructor are propagated for
invalid frame, nonpositive dimensions, depth beyond the target, inadequate
clearance, unsupported prism parameters, failed geometric certificates, and
coefficient-capacity limits. An inconclusive or failed certificate is never
converted into acceptance.

## Current evidence and qualification gap

`tests/connected_blind_pocket.rs` exercises 50 deterministic cases varying
dimensions, circle radius, depth, entry side, exact signed axis-permutation
rotations, translations and uniform integer scale. Each case includes one
partial lateral interface. A separate three-parent case connects the target
on two distinct lateral faces; one interface uses `swap=true` and
`flip_second=true`. Tests compare each source and result interface exactly
against the same byte-identical neighbor volume and verify every non-target
parent remains unchanged. Typed near misses verify atomic refusal for an
out-of-range depth, a circle crossing a target side, a missing target and an
opposite-cap interface.

A second three-parent witness places the target at parent index 2 and reverses
both incident lateral interface records so the target is the second side of
each interface. It exercises distinct target axes 0 and 1; the axis-1 map has
`swap=true`, `flip_first=true` and `flip_second=false` after inversion. The
test verifies exact interface maps and orientation certificates, byte-identical
neighbor volumes, the compact `N + 4` parent count, and an atomic near-miss
refusal from this nonzero target position.

A connected two-parent witness reuses a compact-only coefficient-storage
refusal from the single-parent constructor while placing the lateral neighbor
on the opposite side of the nearly limiting circle. The public connected
entry point selects `RegularNine` with the explicit storage fallback reason,
produces `N + 8` parents, preserves the neighbor volume and exact interface,
and refuses a boundary-crossing near miss atomically.

The current tests do not yet qualify arbitrary interface decompositions,
nontrivial groups of several neighbors per face, or all possible body
topologies. Typed history dispatches to this adapter when a connected native
body and a unique admissible target are available. The headless script
`scripts/headless_plugin/connected_l_profile.py` builds a connected L prism
through the native ring planner, creates its two-parent stock with one
partial lateral interface, and applies a 2 mm compact pocket to the one-span
side arm. It verifies `native_topology_edit`, six result parents, the exact
analytic volume, sidecar audit, native STEP export and OCCT solid closure.
The other, multi-span parent remains byte-identical (299 serialized bytes;
SHA-256 `0ce4cb6dd57070e920c662b61028c0112ae6580325e7243a1fac7959bb9d11fd`).
A core-target request is atomically refused as
`connected_blind_pocket_target_not_single_span_prism`; this documents the
current geometric limit rather than qualifying that target.

In this witness the extrusion thickness is uniform and aligned with the
global frame. The plugin's current `native_cut_input` still uses the overall
`SectionHistory` height to recognize a top or bottom sketch plane and
classify the cut direction. That agrees with this admitted witness but does
not establish a selected target's local entry face, axis or available depth
when connected parents have different frames or extents. Before admitting
those bodies, resolve the support from the selected native design face and
target parent, then let the kernel determine local depth admissibility. Cap
interfaces remain an explicit atomic refusal.

OCCT reads the connected witness STEP as one valid, closed solid and its
volume differs from the host measure by about `9.34e-9` relative. The default
OCCT/FreeCAD bounding box reports X maximum `16.0714286 mm`; OCCT
`AddOptimal`, FreeCAD `optimalBoundingBox`, and all edge optimal boxes report
`15.0000001 mm`. The only oversized default box is for a B-spline face whose
optimal box ends at `13.5000001 mm` over UV/support domain `[0,1] x [0,1]`.
This is a conservative support-surface bound, not evidence that the trimmed
solid exceeds its stock. The numerical envelope is about `1e-7 mm`; no exact
bounding-box equality is claimed. The two independent diagnostics are
`scripts/headless_plugin/step_bbox_diagnostic.cpp` and
`scripts/headless_plugin/step_bbox_freecad.FCMacro`.

The host witness and its remaining limits are recorded in the
[connected pocket host report](../reviews/2026-12-09-connected-pocket-host/README.md)
and the broader [S4.4 closeout report](../reviews/2026-12-09-s4-4-pocket-closeout/README.md).
