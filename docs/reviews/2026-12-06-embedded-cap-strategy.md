# Embedded caps: reproduced defects, tested correction and next operator

Kind: Capability (engineering review and bounded correction).

Review base: `bb52166f573caf669b4f2d3fb24725d35e7f7c9b` on
`claude/few-patch-sections`, after main reached `778f3c3`.
Date: 2026-12-06. All work was performed in isolated local checkouts.
No remote branch or SolidCraft package was changed by this review.

## Decision

Keep the ring planner for initial construction. Build the cap treatment as
an operator on an **existing native body**, and move that API boundary to
the start of the next implementation lot. The local-height construction
below supplies a concrete solution to the interface obstruction. Native
storage and plugin routing follow the working operator; they should not
hide another recipe reconstruction behind a native-looking signature.

The attached production correction restores disjoint upper/lower cap
treatments and fixes a separate lower-fillet parameterization defect. It
does **not** finish locality, native-body input or native-history storage.
The separate local-map test is an executable construction witness, not a
general operator for arbitrary Coons parents.

## 1. Findings reproduced on the review base

### The interface comparator is already representation-independent

`VolumeInterface::compare` makes temporary common refinements, elevates
degrees and checks rational maps through polynomial cross-products.
Different control arrays and positive homogeneous gauges are already
allowed. Its parameter correspondence is affine/separable; it cannot make
two genuinely different height maps equal.

The current upper-fillet span uses

\[
q(t)=1+t^2,\qquad
\delta(t)=\frac{2at^2}{q(t)},\qquad
z_f(t)=z_0+\frac{2bt}{q(t)}.
\]

The original neighbour has `z_linear(t) = z0 + b*t`. At `t=1/2` their
height difference is exactly `3*b/10`. Degree elevation and knot insertion
do not remove this mismatch. Keep the existing exact comparator.

### The opposite-cap refusal is not an impossibility of NURBS composition

The reviewed code grouped treatments by the whole original height layer.
Opposite cap requests in that layer entered the same group, then failed
`cap_treatment_mixed_operations_on_one_cap`, even when their physical
support intervals were disjoint.

The corrected grouping includes the cap side. Overlap is checked between
the physical treatment intervals. A single parent can then contain a
lower treatment span, an unchanged extrusion span, and an upper treatment
span. The middle may be empty when the treatment intervals meet.

### A lower fillet also changed the nominally untouched map

The old lower-fillet profile ended with weight 2. Appending a uniform
weight-1 extrusion while sharing that endpoint produced weights `[2,1,1]`
in the nominally unchanged extrusion span. Its straight geometric locus
was preserved, but its linear height map was not.

The regression on gen03 evaluated an untouched interior point whose
original height is `3`. The reviewed code returned `42/17`. The height
derivative changed from `6` to `1725/289` at the same parameter.

The correction reflects/reverses the upper profile. Its homogeneous rows
are, for offset extent `a`, height extent `b`, and lower cap `z0`:

| Component | Bernstein coefficients |
|---|---|
| Weight | `[2, 1, 1]` |
| Offset numerator | `[2*a, 0, 0]` |
| Height numerator | `[2*z0, z0, z0+b]` |

This is the same exact quarter ellipse, a circle when `a=b`. It joins the
middle at weight 1. Both the original middle map and its derivatives are
preserved. The assembly uses the common height degree and shares each
matching homogeneous join row once.

### Locality needs a witness with a genuinely unaffected neighbour

Four edited parents around a selected hole may all belong to the necessary
support. That count alone does not demonstrate a defect.

The supplied diagnostic instead builds a 40 x 20 x 8 mm plate with two
separate square holes and applies a 1 mm upper fillet to the first hole.
The two hole rings have disjoint sets of four incident parents.

| State on bb52166 | Parents | Spans | Controls |
|---|---:|---:|---:|
| Original | 8 | 10 | 72 |
| One hole treated | 8 | 20 | 180 |

All eight parents change. The four parents around the second hole also
receive height degree 2, five height control rows and a knot at `7/8`.
Eight exact interface comparisons confirm that their complete top and
bottom maps remain identical to the source. In the current construction
`P + delta*D`, this establishes that their displacement field is zero:
their unnecessary change is the global height parameterization.

`tests/bb_locality_diagnostic.rs` prints this measurement and checks the
witness geometry. It deliberately does not assert that the defect must
persist after the actual local operator is implemented.

An initial attempt to use the circular-hole gen12 fixture stopped at
`cap_treatment_rational_curve_offset_unsupported`. It is not evidence for
the locality measurement; the executed witness uses square holes.

## 2. What the production patch changes

`src/section_patches/cap_parent.rs` contains the bounded parent assembly,
extracted from `caps.rs`. `native.rs` groups by side and physical support,
then splits the boundary-region cover at the actual contact parameters.
The wall and each cap treatment remain design regions of one parent side.

The patch preserves the existing section-family certificates and exact
interface checks. It adds no tolerance and no new singularity exception.
The existing spline approximation metadata stays on treatment surfaces;
ordinary wall regions do not inherit `offset_approximation`.

Remaining restrictions are explicit:

- Construction still starts from a recipe and plan.
- Height reparameterization still reaches every parent of a treated layer.
- Overlapping height intervals are refused conservatively, even for
  spatially disjoint contours.
- Several contours on one cap still require the same operation and size.
- The pre-existing refusal for a treatment extent greater than or equal to
  the entire body height remains.
- `SectionHistory` replay and JSON round trips still reconstruct. Their
  success does not prove editing from saved native parents.

## 3. A constructive solution to the local-height obstruction

Let `P(u,v)` be the source planar map, `D(u,v)` its displacement per unit
offset, and `sigma(u,v)` a localization field. On the treatment span use

\[
F_{xy}=P+\delta D,\qquad
F_z=z_\ell+\sigma(z_f-z_\ell).
\]

Require `sigma=1` on the treated contour and `sigma=0`, `D=0` on protected
interfaces. Between edited neighbours, their traces of displacement and
localization must agree exactly under the existing interface orientation.

For rational source maps, choose the field **in the existing planar
denominator**. Write

\[
P=(X/W,Y/W),\qquad D=(D_x/W,D_y/W),\qquad \sigma=S/W.
\]

With `delta=p/q` and `z_f=h/q`, the homogeneous volume is

\[
\widehat F=\left(
Xq+D_xp,\;
Yq+D_yp,\;
Wqz_\ell+S(h-qz_\ell),\;
Wq\right).
\]

There is no denominator `q^2` and no increase of the planar degree when
`S` is already in the basis of `W`. The height degree is at most 3. Positive
weights and coefficient bounds `0 <= S_i <= W_i` imply `0 <= sigma <= 1`.
These bounds do not alone prove trace compatibility or a valid Jacobian.

On a protected interface, the remaining `q` is only a homogeneous gauge.
The existing comparator accepts it without changing the neighbour.

### Executable witness and proof

`tests/localized_cap_map_proof.rs` constructs the strip
`P=(L*u,v)`, `D=(1-u,0)`, `sigma=1-u`, with `L>a>0`. It retains the edited
parent ID and leaves the neighbour data exactly unchanged. The actual
kernel comparator certifies the two common interface cells, despite the
different degrees, height knots and gauges.

![Same fillet geometry with global and localized height maps](2026-12-06-embedded-cap-assets/global_vs_local_height_map.png)

The figure is an analytic illustration of this strip, not a corpus result.

The edited parent has 28 controls instead of 8, degree `(1,1,3)`, and two
height spans. The two-parent witness does not add a logical parent. Six
dimension/radius combinations pass. A negative control applies the global
height to the protected face and correctly fails with `TraceMismatch`.

The exact Jacobian of the witness is

\[
J=\frac{b}{q^2}\left[
2L(1-u)(1-t^2)+
uq\{a(1-t^2)+(L-a)q\}
\right].
\]

It is positive except at the intended contact rail `u=0,t=1`. For fixed
physical `x`, `x_u=L-delta>0` and `dz/dt=J/x_u>0`, which also establishes
injectivity of this strip. Its lower extrusion and treatment span have
nonoverlapping height interiors and an exact common boundary.

The companion SymPy script proves the identities, including the exact
Bernstein coefficients. This is a proved family of witnesses, not a proof
for arbitrary Coons patches. Full derivation and certificate handoff:
[local cap map](2026-12-06-local-cap-map.md).

## 4. Certification is an implementation task, not a reason to spread the edit

Once `sigma` depends on the planar coordinates, the old product of a
planar Jacobian and a height derivative is insufficient. Mixed derivatives
of the localization field enter the **actual three-dimensional Jacobian**.
An interpolation of two valid heights is not a validity certificate.

Use the real controls of every extracted candidate cell. The existing
`spatial_certificate` module already constructs the homogeneous Jacobian
numerator and has strict positivity and boundary-rail machinery. Two
concrete implementation limits must be addressed explicitly:

1. Its rail branch accepts degrees 1 through 8 per input direction, but
   the no-rail fallback has a narrower family list that rejects `(1,1,3)`.
   This can reject even the unchanged lower span after degree elevation.
   Qualify the cubic-height families actually emitted by the operator,
   sharing the existing numerator construction. Do not invent a rail to
   bypass a degree policy.
2. Its coplanar-rail detector currently recognizes coordinate planes. If
   arbitrary rigid poses require inclined planes, use an exact coplanarity
   predicate or an exactly justified local frame, with invariance tests.
   Do not assume the detector already covers arbitrary plane normals.

For input degree `(p,q,3)`, the generic numerator degree is
`(4*p-1,4*q-1,11)`. The ceiling 8 is an input-degree ceiling, not a ceiling
on the numerator. The reduced low-degree identity in the witness is not
the generic algorithm's cost.

The new operator should declare expected contact singularities and carry
forward only justified source singularities. For the witness, the only
new singular rail is `u=0,w=1`. This is a certificate contract for this
construction, not a change to the owner's broader D4 policy. Certifying
local orientation does not replace boundary closure, material coverage,
global non-overlap or exact interface checks.

## 5. Implementation order and acceptance criteria

### Lot A0: restore the regression and fix the operator boundary

Integrate the bounded upper/lower correction independently. In parallel,
introduce an operator with the responsibility boundary

```rust
edit_cap(body: &NurbsBody, selection: &NativeCapSelection,
         operation: EdgeOperation) -> Result<NativeCapEdit>
```

The result carries a candidate body, changed parent IDs, treatment lineage
and certificates. Clone the input; replace only identified parents; update
their design regions; check affected interfaces; commit transactionally.
The input remains unchanged on refusal.

Initially qualify extrusion parents with actual geometric predicates. Do
not promise arbitrary already-deformed trivariates. Derive selected curves
from native parent maps, design-region domains and lineage. Temporary
Bézier extraction and common refinement are allowed. Calling the section
planner inside this API would not satisfy it.

### Lot A1: local masks, complete 3D certificate and protected neighbours

Start with a ring patch whose treated side and opposite protected side
are known. Set `S=W` on the treated side and `S=0` on the protected side,
then construct matching radial traces between edited neighbours.
Insert local parent knots at necessary design-domain boundaries; do not
split persistent parents just to match a temporary basis.

Determine support from actual motion. If an interface contains a point
that the requested fillet moves, its neighbour must join the editable
support. A boundary cannot simultaneously be treated and frozen. Stop
expansion at traces where both displacement and localization can be zero.
Use exact coefficient constraints for the mask and certify the resulting
volume. A failed sufficient certificate is not automatically proof that
the requested geometry is impossible.

Acceptance: on the two-hole witness, return a nonempty proper subset of
changed parent IDs, leave the complementary parents structurally identical
by ID, and pass the current exact interface checks. Reuse the strip
witness as a construction regression and its global-height variant as a
negative control.

### Lot A2: composition and persistence on the native state

Apply disjoint height-span assembly to source restrictions, retaining
earlier edits. Rebuilding the parent from only four boundary curves can
erase interior modifications; if a Coons extension is reused, extend the
**displacement**, then apply it to the existing map.

Accept a top fillet then a bottom chamfer in the same parent, replacement
of the first size, both application orders for independent treatments,
and atomic refusal of an actual overlap. The attached recipe-based tests
provide useful oracles, but must be repeated through the new native API.

The repository already has a `NurbsBody` JSON codec. Persist that native
state through the existing sidecar mechanism. For replacement, restoring
an earlier native snapshot and replaying dependent native edits is an
acceptable first implementation. Every replay step must use native edits.
No incremental history optimizer or new authoritative geometry format is
needed just to achieve this.

Acceptance: native JSON save/reopen, then a second cap edit without any
section-planner call. Compare unaffected parents exactly after reopening,
verify selection lineage, replacement and Undo/Redo through the plugin.

### Later scope

Proceed to vertical embedded edges only after this vertical slice is
accepted. Keep reconstruction B as an explicitly reported fallback for
unsupported cases. It must not be reported as persistent native editing.

## 6. Validation record

These results were independently executed on the final production source
recorded below. The combined Rust invocation compiled in 52.68 s; the three
test binaries ran in 34.32 s in total. Existing compiler warnings were
retained. The supplied toolchain did not include rustfmt; git diff --check
passed and the changes were reviewed manually.

| Check | Result |
|---|---|
| Base bb52166 plus the new cap regressions | 6 passed, 4 expected failures, 3 diagnostic tests ignored; 0.94 s |
| Base two-square-hole locality diagnostic, including 8 exact horizontal-map comparisons | Passed; 0.05 s |
| Corrected `section_patches` suite | 24 passed, 0 failed, 12 diagnostic tests ignored; 34.27 s |
| Localized map Rust witnesses | 2 passed; 0.01 s |
| Locality diagnostic on corrected source | Passed; 0.04 s; global-height defect remains as documented |
| Symbolic local-map identities and Bernstein coefficients | Passed |
| Source patch | `07e062c5979e72a6d35f61e9dbe3695a0b375664` |

Commands for reproducing the bounded validation, from a checkout with the
patch applied and a working Rust toolchain:

```sh
cargo test --locked --profile iter --test section_patches \
  --test localized_cap_map_proof --test bb_locality_diagnostic -- --nocapture
python3 scripts/check_local_cap_map.py
```

No T3 sweep, SolidCraft package rebuild or desktop acceptance was performed
by this review. The strip's exact proof and interface test do not qualify
all spline contours or arbitrary ring masks. The production correction and
the feasibility witness are intentionally reported separately.

## Sources pinned to bb52166

- [Cap construction](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/section_patches/caps.rs)
- [Layer grouping and native construction](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/section_patches/native.rs)
- [Exact interface comparison](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/nurbs_interface.rs)
- [Spatial certificate](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/spatial_certificate.rs)
- [Current recipe history](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/section_patches/history.rs)
- [Native body codec](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/nurbs_body/codec.rs)
- [Existing curved-parent editor](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bb52166f573caf669b4f2d3fb24725d35e7f7c9b/src/edge_ops/curved_parent_edit.rs)
