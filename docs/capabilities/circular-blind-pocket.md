# Capability: circular blind pocket in an untreated NURBS parent

Kind: Capability. Integrated in `main` at `6b31b00` (qualified production
tree `c90090f`). The implementation includes typed `NativeHistory`
persistence, immutable `native_feature_v1` sidecar revisions, and a SolidCraft
route for the isolated uniform-prism class below. A planner-built connected
host witness and an isolated-stock desktop GUI workflow are also qualified
within the limits stated below.

## Admitted class

- One untreated parent of an audited `NurbsBody`, with a one-span,
  degree-one extrusion in a caller-supplied exact right-handed orthonormal
  frame.
- The parent section is a simple convex quadrilateral whose sides are
  visible from the requested circle centre. The frame normal follows the
  positive extrusion direction.
- The circle is rational on the quantized input, lies strictly inside the
  section, and has exact positive clearance from every parent side.
- The circle centre lies on one cap. The positive rational depth is less
  than the parent height; the pocket stops at a planar floor.
- For the standalone `blind_pocket` API, the body has exactly one parent, no
  interfaces and no embedded design edges. The NativeHistory route also admits
  one target parent in a connected body when the restrictions in
  [connected blind pockets](connected-blind-pocket.md) hold; all non-target
  parents remain byte-identical.

## Construction

The operator first constructs four exact annular parents using
`section_patches::through_cut::ring`. They retain their full height and their
original outer-side parameterization. A floor knot is inserted into each
parent so the wall's restricted span is explicit; this refines the parameter
representation without changing the persistent parent count or geometry.

The nominal floor fill is one tensor-product rational Coons disk. Its four
boundary curves are the exact inner circle traces extracted from those four
annular parents; the constructor does not regenerate the arcs independently.
Opposite boundary knot breaks are combined by exact union and each resulting
cell is a temporary construction/certification cell, not a persistent
volume. Thus the nominal result has five persistent parents: four annular
parents and one central floor-fill parent. The central rational map has four
declared singular parameter corners, extended through the pocket depth as
four singular boundary edges. These are parameterization singularities, not
additional design edges or physical edges.

The regular construction remains available as an automatic fallback. It
fills the disk with four sector parents and one bilinear core, resulting in
nine persistent parents total. The default operator selects this path only
when the compact candidate has a proven negative Jacobian, an inconclusive
bounded certificate, or a coefficient/frame storage overflow. Invalid input
and internal trace, knot-layout, or interface invariants are not hidden by
fallback; they are refused. `CompactOnly` and `RegularOnly` modes are exposed
for deterministic tests and comparisons, not as user-facing settings.

## Native history and persistence

`NativeFeature` stores the pocket as a `blind_pocket` operation in the
existing `native_feature_v1` sidecar. The persisted request contains the exact
circle, depth and entry side, frame, sketch dependencies, the serialized host
face anchor, and the canonical design-face identity returned by the kernel's
host-ordinal resolver. The first successful application also stores the
resolved design entry region and a semantic parent-id hint. On replay both are
preferences only: the kernel verifies face lineage and entry side, then
re-resolves the unique admissible parent, preferring the stored region and
parent when still valid. Stale preferences do not block valid re-resolution;
neither hint is an array index or a blind lookup.

The compact/regular construction choice is not persisted. It is reported only
in the transaction result. The pocket policy version is included in the
validation context for revisions containing pockets; revisions without a
pocket retain their prior context. Sidecar revisions remain immutable and
content addressed. Replacing the radius or depth replays every later edit on a
temporary history and commits only if the complete replay succeeds.

A shallower depth replacement can increase the output volume relative to the
currently published pocket. The plugin permits that increase only when the
native history reports an authenticated `blind_pocket` replacement; new cut
operations still require a strictly smaller output than their current stock.
The replacement is rebuilt from the state before the pocket, then later
operations are replayed atomically.

`NativeFeature::wall_feature_of` recognizes the pocket wall as
`feature/<contour>/wall`; its floor is
`feature/<contour>/floor`. Reopen validation checks both identities and their
operation/entity lineage. A later opening-rim cap treatment is routed through
`edit_blind_pocket_opening_rim`, using the persisted frame after validating
the entry region and wall provenance. If changing a pocket makes that rim
treatment invalid, the replacement refuses atomically.

Section-path reconstruction after a pocket is not supported yet. A fallback
that cannot reproduce the pocket definition is refused atomically; it never
drops or converts the operation. The host plugin must pass a persistent face
anchor and obtain its semantic identity from the kernel resolver; it must not
inspect volume controls or construct pocket geometry itself.

The SolidCraft route admits a circular profile on the horizontal
cap of an isolated, uniform rectangular extrusion and a finite positive depth
shorter than the resolved support height. It calls the native kernel and keeps
the body `native`; no host Boolean is used. A headless acceptance run covers
creation, the five-parent compact result, an opening fillet, depth replacement
with the fillet replayed, Undo/Redo, save/reopen, sidecar audit and native
split-edge STEP export. Isolated desktop GUI workflows cover pocket creation,
depth increase and decrease with an opening fillet, Undo/Redo in-session,
save/reopen and audit. The host Undo stack across application restart is not
qualified. One planner-built connected L-profile host witness admits a pocket on its
single-span side parent while preserving its partial-interface neighbor; a
multi-span target remains an atomic refusal. These witnesses do not qualify
general connected-body selection or nonuniform local frames.

## Certificates and tolerance

- Exact circle clearance and side visibility use the existing through-cut
  predicates.
- The compact map checks positive rational weights and exact planar
  Bernstein Jacobian numerators. Its only allowed zeros are the four declared
  boundary corners; no zero or negative interior is accepted. A bounded
  subdivision that cannot prove the obligation is inconclusive, not success.
- Each boundary arc is checked against the exact circle identity and for
  strict angular monotonicity. The ordered arcs form a simple counterclockwise
  boundary with winding number one. Together with positive interior
  Jacobians and exact shared traces, the degree argument establishes unique
  coverage of the disk. Extrusion height is strictly positive.
- Exact interface comparison and complete face coverage are audited through
  `NurbsBody::validate_structure` and
  `NurbsBody::validate_interface_orientation`.
- Tolerance: none; construction is exact on the quantized input. Analysis
  admissibility of the singular compact map is **not qualified** by this
  capability.
- An independent FreeCAD/OCCT audit was run on one Rust-generated compact
  witness (8 x 8 x 5 mm stock, radius 2 mm, depth 5/3 mm). FreeCAD 26.3.0
  imported one valid closed solid with volume `299.05608769475043 mm^3`; the
  analytic stock-minus-cylinder volume is `299.056048976068 mm^3` (relative
  difference `1.295e-7`). The audited STEP SHA-256 was
  `70ff92c17b92e3426568f3fea8b0a5646176e036f67f1524eaba3ecc525316d9`.
  Reproduce the export with the ignored
  `circular_blind_pocket_exports_step_for_external_volume_audit` test and read
  it with FreeCAD's `Part.read` in console mode. This is a one-witness
  serialization and volume check, not an external audit of the generated
  corpus. The Rust test's `CLOSED_SHELL` text check remains only a
  serialization smoke test.

## Refusals

The operator returns an atomic typed/string refusal for nonpositive radius
or depth, a depth reaching or exceeding the opposite cap, a non-orthonormal
or left-handed frame, a non-extruded or multi-span parent, a circle outside
the material, insufficient exact clearance, an unsupported ring subdivision,
an occupied cap interface, an embedded edge, a split cap provenance region,
an invalid compact boundary layout, uncertified geometry, coefficient
overflow, duplicate parent identity, or a final interface/boundary audit
failure. A regular fallback is permitted only for the compact-candidate
failure classes stated above; it cannot make an invalid pocket request
acceptable.

## Qualification

The generated qualification contains a seeded 50-case centered family with
translations, exact axis-permutation rotations/sign changes, uniform scales,
and upper/lower entry. A second deterministic 50-case family varies
off-center locations, radii, depths independently, transforms, and scales.
Both families require the compact five-parent result and exact structural and
interface-orientation audits; they are generated tests, not a claim that the
class is mechanically admissible. A named 6 x 8 x 5 mm witness with center
(3, 4) mm, radius 2 mm, and depth 2 mm also requires five parents. Forced
regular construction gives nine parents for comparison. No naturally
occurring fallback case appeared in those two generated corpora. A separate
bounded deterministic search of 20 exact, positive-clearance requests found
17 compact successes and three compact candidate or storage failures. In one
case, the compact path refused with coefficient-storage overflow while the
regular path produced a valid nine-parent body; the default operator selected
that fallback. The other two cases remained refusals. The regression
`compact_storage_overflow_selects_valid_regular_fallback` checks the forced
compact refusal, regular validity, default fallback reason, and source
atomicity, and now also checks that the default fallback body exactly equals
the forced regular body. Its request has exact clearance `14/2525 mm` and
remaining depth `13/100 mm`; no production special case is used.

A third seeded family,
`circular_blind_pocket_compact_generator_accepts_skewed_quadrilateral_prisms`,
contains 50 strictly convex, non-rectangular quadrilateral prisms. It varies
section width and height, lateral shear and upper-corner skew, uniform scale,
translation, exact right-handed signed axis-permutation frames, upper/lower
entry, and pocket depth. Each circle centre is an exact positive barycentric
combination of the four corners; its radius is one third of a conservative
rational lower bound on the centre-to-side clearance. Every generated request
must use the compact construction and produce exactly five parents, pass
`validate_structure` and `validate_interface_orientation`, and leave the
source unchanged. For each case, a radius strictly greater than a rational
upper bound on the minimum side clearance must be refused as
`through_cut_crosses_parent_boundary`, again with the source unchanged. The
50-case family checks accepted structure, exact interface compatibility and
orientation, and atomic near-miss refusals; it does not provide an independent
per-case volume oracle. The one-witness FreeCAD/OCCT audit above remains the
only independent volume comparison recorded here.

On integrated test source `c90090f`, the full `blind_pocket` integration test
file passed: 6 passed, 0 failed, 3 ignored.
The run included all three generated 50-case families and the deterministic
regular-fallback identity regression. The test binary ran in 3.51 s after a
3 min 29 s build in the `iter` profile.
The ignored bounded fallback search, IGA body export, and external STEP
volume-audit export did not run. This execution does not qualify IGA
admissibility, external volume accuracy for the generated skew family,
connected-parent support, multi-span input parents, or history/plugin
integration.

Recorded execution on tree `55bd84f8614cc22c0292f1fee6e96d6064b6adbd`,
from `/tmp/sct-compact-occt-doc`:

```bash
env CARGO_TARGET_DIR=/tmp/sct-compact-blind-pocket/target /usr/bin/time -p rtk cargo test --profile iter --locked --offline --test blind_pocket
```

Result: 5 passed, 0 failed, 3 ignored; test runtime 3.05 s. Wall time was
184.12 s including the cold library build. The run included both active
generated tests above, each exercising 50 cases and requiring the compact
five-parent result. The ignored tests were `bounded_compact_fallback_search`,
`write_owner_iga_comparison_bodies`, and
`circular_blind_pocket_exports_step_for_external_volume_audit`; none ran in
this command. The direct fallback regression was among the five passing tests.

An ignored Rust test writes the complete Rust-generated compact and regular
`NurbsBody` JSON for the named witness under `/tmp` for an independent IGA
workflow. The owner-provided `proof.py` and `iga_pocket_benchmark.py` archive
was not present in the accessible workspace during this qualification. The
IGA patch test, manufactured solution, mechanical loading, quadrature study,
and energy/convergence thresholds therefore remain unqualified. Do not infer
mechanical admissibility from positive interior Jacobians or from the
independent algebraic witness alone.

An ignored STEP export test remains available to write a compact output for
external auditing. The one-witness OCCT import and volume comparison above
do not independently import every generated STEP output or compare the full
corpus against the analytic stock-minus-cylinder oracle.

The standalone operator tests do not by themselves qualify every planner
extrusion representation. Native history is covered by the targeted
`native_blind_pocket_history` regression, including compact five-parent
construction, sidecar round-trip, opening-rim replay after a depth change,
and atomic refusal. This test is a workflow regression, not a 50-instance
qualification of the history adapter.

This capability does not claim non-circular profiles, multi-span input
parents outside the exact admitted extrusion class, pockets through treated
parents, every connected-body interface class, section rebuild after a
pocket, general connected-body selection or GUI operation, or general IGA
admissibility of boundary-singular maps. Isolated-stock desktop GUI operation
is qualified, including in-session Undo/Redo and save/reopen; persistence of
the host Undo stack across an application restart is not qualified. The
plugin acceptance report is
[`2026-12-09-s4-4-pocket-closeout`](../reviews/2026-12-09-s4-4-pocket-closeout/README.md).
