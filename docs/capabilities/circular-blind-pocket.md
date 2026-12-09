# Capability: circular blind pocket in an untreated NURBS parent

Kind: Capability. The current candidate adds a compact native construction;
this capability still does not claim `NativeHistory`, sidecar persistence, or a
SolidCraft plugin route.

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
- The body has exactly one parent, no interfaces and no embedded design
  edges. Inputs connected to other parents are refused.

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

The candidate test suite contains a seeded 50-case centered family with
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
atomicity. Its request has exact clearance `14/2525 mm` and remaining depth
`13/100 mm`; no production special case is used.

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
50-case family therefore checks accepted geometry structure, exact interface
compatibility/orientation, and atomic near-miss refusals; it does **not** have
an independent per-case volume oracle. The one-witness FreeCAD/OCCT audit
above remains the only independent volume comparison recorded here.

Focused validation on test-code commit
`e22118456ea5ddac6c97d7866fe63841d9767b6d`:

```bash
env CARGO_TARGET_DIR=/tmp/sct-compact-blind-pocket/target /usr/bin/time -p rtk cargo test --profile iter --locked --offline --test blind_pocket
```

Result: 6 passed, 0 failed, 3 ignored; test runtime 3.48 s and wall time
3.59 s. The three ignored tests remain the bounded fallback search, owner IGA
body export, and external STEP volume-audit export. This validation does not
qualify IGA admissibility, external volume accuracy for the generated family,
connected-parent support, multi-span parents, or history/plugin integration.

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

This capability does not claim non-circular profiles, multi-span input
parents, pockets through treated parents, multi-parent cuts, preservation of
interfaces to neighboring parents, `NativeHistory`/plugin integration, or
general IGA admissibility of boundary-singular maps.
