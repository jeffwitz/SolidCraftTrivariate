# Native terminal edge selection across hosts

Capability. Preserve source features and existing certified operators while
selecting the geometry for a complete terminal history. This does not replace
editing an authenticated native operand by replaying a B-rep.

## Pre-change audit

Reviewed history from 17 November through 33484249a for the kernel edge
modules, floor edits, SolidCraft adapter and IGA solver (267 commits touching
these paths, including integration and unrelated adapter changes). Checked
call sites and exercised the export used by the SolidCraft plugin and the
separate experimental layer operator on the 37 public histories. The
comparisons use timeline exports and independent SolidCraft STEP output.

| Prior capability | Evidence in history | What must be preserved |
|---|---|---|
| Placed sketch edits, through apertures, blind cap edits, repeated or unequal treatments | a7b40e91b, 6293adcd7, 0b0550d95, 90faafed8 | Existing operand and signed identities. Keep the specific request APIs and native ribbon operations. |
| Crossed spline tools and terminal treatment on their common body | d5871c563, f79dda67d, 14706c48f | Keep the fitted field, exact crossing and synchronized tool constructors. A pair of plane names cannot describe this request. |
| Compact strips, continued floors, corner and boss transitions | 65ea18df8, 7cc0c1beb, c31e9366d, fc21a402f | Avoid discarding exact compact parents and the edge selections on their analysis copy. |
| Trihedral bevel with a separate cap | 9b9f552b2, a24dd5502 | An explicitly requested cap is an additional material cut. Keep it separate from three meeting bands. |
| Rolling contact, curved supports, complete ends, adjacent parents and subsequent edits | afd6b1908 through 0d0925071 | Keep certified support trims, deviation checks, variable laws, and explicit continuation on the verified original. |
| Straight stock edges and vertical rounds before the floor | 0188c1e9a | Preserve named history, both incident faces and the witness. |
| Shared layers on an analysis copy | 10ced839f through 33484249a | Use incidence, common profiles and certified oriented traces. Added cells must never become persistent CAD features. |

At 33484249a the original strict placed export returned 13 candidates. For
12, OCCT found one valid solid and zero volume in each directed cut. All
12 also passed the layer route. On the thirteenth, three equal chamfers,
the old route cut **additional material**. For a common setback d, the
extra cap removes the tetrahedron of volume d³/12 between the diagonal
plane and the intersection of the three band planes. At d = 2 mm, OCCT
measured 39725.3333333333 versus 39726 mm³ and 2/3 mm³ in the host-only
cut. A successful old build is not sufficient evidence for preservation.
The experimental layer route refused this selection and two mixed-turn
endings. It accepted 34 histories in total.

A separate cost check matters for compatibility. The sharp history with
vertical corners followed by a floor round produced 28 compact parents
and 45 layer parents. For a cylindrical boss the counts were 24 and 140.
Do not infer the best calculation from parent count alone. Preserve the
established low-cost representation where its selection and shape agree.

## Default policy

`Construction::place` returns the checked wide body, the finish route,
and, for a layer view, its isolated simple span vertices. Treat the
result as a companion. The native design is an input. Additional cells,
including transition rings, never become editable design features.

1. Split a complete, contiguous, active suffix and rebuild the ordered
   sharp operand. Reject reused operation IDs and unresolved owners.
   For one common principal tool direction, express the prefix, all
   Cartesian box names and all resolved witnesses in the same cyclic
   frame. Keep cylinder roles and operation IDs. Restore the complete
   body in world space before physical evaluation. Parent parameters
   and singularity certificates are independent of this permutation.
2. Keep the compact upright, connected floor and whole-edge operators
   where available. For a single selection of Cartesian uprights try
   the primary exact chart, even on an open chain. If it cannot certify
   the result, try local placement before spending the host budget on
   symmetry, clock and coalescing alternatives. The original exhaustive
   constructor remains accessible if both fail.
   All requests validate both supports and every pick.
   Failure on one path may try the other on the unchanged sharp source.
   It can never return the sharp body as a successful finished result.
3. For multiple directions or when the compact operator cannot prove the edit,
   use the [layer contract](edge-layers.md). Read the exact transformed
   planes, cylinders or sketch-entity traces of the sharp operand. Reuse
   one checked incidence view per operand for selection, fitting and any
   station closure. Resolve the longest initial sequence on the sharp
   source first. Attempt its common placement only with the pairwise
   clearance proof. On failure shorten this prefix until a common
   placement succeeds or the first edit refuses. Resolve all remaining
   edits in order, each on the actual changed operand. This avoids
   fitting every shorter sequence on independent selections.
   A spatial constructor can supply a sharp operand under the same
   support and direction predicates. If a single-frame proof fails,
   preserve the previous world-space layer attempt on the untouched
   sharp operand, with all checks active. This does not turn an arbitrary
   spatial intersection into an admitted rolling support.
4. Keep separate the operator budget of 4096 transient cells and any
   host resource limit. Missing or repeated identity, inconsistent picks,
   unsupported supports, incompatible joints, inconclusive trace or
   orientation checks, and exhausted budgets refuse. No new spatial
   tolerance is used to match two entities. Numbers are exact on the
   accepted inputs except for a declared profile bound from the sharp
   construction or a [selected bevel](edge-layers.md#finishes-supported-by-a-previous-bevel).
   An analysis partition does not relax either bound. Refuse an
   unproved composition of the two.

## Adapters and checks

* **SolidCraft.** The Model ribbon command **Volumes IGA** attempts
  placement from the active history. The reply distinguishes the
  construction, finish route and the scope of the candidate. A failed
  automatic attempt retains the snapshot and reports the reason. Use
  the [timeline options](solidcraft-column-timeline.md) for strict
  export or snapshot-only calls. A candidate is neither a verified
  replacement operand nor permission to solve a possibly different model.
* **FieldCraft.** The paired engine builds the same terminal operations
  from its own open design. Preserve wall cuts only on unchanged named
  regions for compact edits. Rebind the complete final cover for layers.
  Check the live solid and the selected oriented faces before solving.
  The original and the temporary parents have separate identities.
  Imported B-rep data alone remains insufficient for IGA.
* **Verification.** Run `cargo test --locked --offline --test edge_layers`
  and the SolidCraft component suite, including
  `snapshot-automatic-finish`. The open-chain regression exercises a
  case where reconstructing every orientation of the source section
  exceeded the WebAssembly budget. The seeded sketch test checks 50
  choices of dimensions, radius, identity, pose and scale. Corrupt
  owners, roles, subarcs and stale witnesses refuse. Check compact
  equality on previously supported histories and test both material
  directions against independent host geometry for new drawings.

A proof of global injectivity for every possible arrangement, qualification
of arbitrary curved supports and convergence of local stresses are outside
these engineering checks. Do not remove the earlier APIs on this evidence.

## Intrinsic section of prismatic tools

The box command itself does not declare a sweep axis. Consider a separate
section only when every active tool meets the original stock boundary in
one common coordinate, is strictly inside in the other two, and the first
operation selects either uprights parallel to that coordinate or a set of
rims. A rim joins an axial plane to a side plane. It need not terminate
on the side of the tool that owns the end face. A Boolean may have united
several coplanar tool ends. Still require both persistent face names and
the geometric edge witness on every pick. Keep a supplied cylinder
direction. A second direction, a stock corner or an unsupported
feature gives no preference. The normal comes from stock incidence. Use
the longer in-plane dimension and distances to the walls for orientation,
preserving handedness and allowing a negative entry direction.

Check identity with an undisplaced sharp replay before trying another
section. Permute names and witnesses with the dimensions and origins.
Reflection uses the far support of each interval with exact terminating
decimals. Restore control positions and preserve weights and parametric
directions. If the alternate section, placement or restoration cannot be
certified, try the original construction on the untouched sharp body.
This trial neither replaces saved CAD features nor changes the default
frame for a sharp solid.

For a contour crossing the seam of two rectangular tools, exercise 52
signed frames with both addition and removal, bevels and rounds. Compare
the restored control nets, the relative weights and the selected route.
For each base contour integrate the stored rational spans independently
and check the change in area along the end profile. Reject a missing
owner on the second tool even when the first still names the end face.
This is a check on the operation, not a census of general shapes.

The generator compares signed prism volumes to the rectangular operation
minus the triangular setbacks in 51 translated, rescaled and permuted
histories. It covers both material senses, both entries, dimensions below
a nanometre and stale owners. A single open round also checks the rational
control nets under all 24 proper signed permutations. The compact
constructor remains subject to its own coverage conditions. Open chains
which cannot be rebuilt in the primary section still exercise local layers.

## Length edits and captured witnesses

SolidCraft 0.63 retains the original pick and `edge_refs` when a dimension
is changed. A witness can outlive the point it described. Read the
physical dimension with the [length grammar](solidcraft-column-timeline.md).
Keep the operation, both support identities and the signed roles.
Recompute a point only for a named, unsplit, single-owner edge with an
explicit original tangent and valid original bounds enclosing the pick.

* On Cartesian face pairs a moving upper support must previously have
  coincided with the stock limit, or carry matching evidence from another
  incident edge on that same support. Require an axial chord and preserve
  fixed lower coordinates. When a shortened root edge loses the old
  interior station, reuse its exact fraction of the original interval.
* On a circular cap boundary require a zero chord, the correct cap
  coordinate, a positive rational old radius and a previous circle
  contained in the capture envelope. Use the same spoke at the new
  radius. No angular search or partial rim reassignment.
* A missing, conflicting or ambiguous reference cannot move a witness.
  The original point must then pass the usual check. The kernel always
  resolves the resulting point against the named sharp supports. Do not
  modify the source timeline, infer a new owner or snap to an unrelated
  surface. A move of the defining origin, a split edge or a generic CAD
  topology change may still require an explicit new selection.

Use the `edge_layers` routing tests for stale owner, wrong cap, mismatched
corners, missing references and invalid tangents. The generator compares
50 captured stations in translated, scaled and axis-permuted frames with
direct fresh selections. Separate tests compare real resized tool and
rim histories with fresh picks. Use `compact_floor` to check physical
size conversion and rejection of incompatible units and excessive radii.
