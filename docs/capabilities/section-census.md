# Common section census (P0)

**Capability, offline.** The development set is the same 500 exposed
polygonal through cuts as the section-contacts experiment, plus two separate
witnesses. `scripts/experiments/section_census/cases.py` is the generator
from `d651e527`, pinned by the canonical input digest in `build.py`. No new
draw, statistical claim, runtime dispatch, schema or solver qualification.
The [development report](../reviews/2026-12-23-section-census/README.md)
gives the commands and the corrections to the V2 baseline.

## Material and regularity are separate

Inputs are simple CCW integer stock and disjoint, strictly internal CCW
through removals with no guides or shift. Preserve input order, identities,
vertices and exact height in both recipe encodings. Each builder must return
an actual native body or an explicit refusal. Reopen through the Rust reader,
check the interfaces and their orientation. Lift L1's unit prism to the
requested height, including homogeneous weights. For legacy use one parent
per stored block, no optional merging. The PoC remains an external witness;
never dispatch to it in production. A future planner supplies an additional
route directory with the **same** keys and adapter outputs. Missing inputs,
reader errors, mutations on reopen or unexpected process failures abort the
comparison, not an ordinary construction miss.

The independent oracle reads clamped trilinear parents with simple interior
knots directly. Each unit span must be an equal-positive-weight orthogonal
extrusion. Unsupported maps are indeterminate, never a pass. Check the
oriented polygonal chain against the recipe in each height slab by recording
edge jumps on exact support lines at each level, allowing partial edges.
Check area and both first moments integrated through height. Nonnegative
corner determinants with at most one isolated planar corner zero, nonzero
edges and positive height give a convex, interior-injective span. Its winding
is one inside its image. The oriented sum equals the source boundary, hence
multiplicity one in material and zero outside. An isolated zero extrudes to
a boundary singularity, **not** a regular map; no finite condition ceiling.
Inversion, overlap, a missing region or unexplained degeneracy abort the audit.

## Closed-domain test (no numeric tolerance)

For planar Jacobian J, determinant d, trace T of its Gram matrix, column
dot product p and axial span height h, the angular and planar conditions at
integer k ≥ 1 are respectively `(k²-1)d ≥ 2k|p|` and `(k²+1)d ≥ kT`.
Volume additionally requires `λ_max ≤ k²h²` and `k²λ_min ≥ h²` for the two
Gram eigenvalues. Compare `2λ = T ± sqrt(T²-4d²)` by checking signs before
squaring. Use the smallest passing integer for each maximum.

For a bilinear section J and d are affine, p is multi-affine and T is
convex. The two angular inequalities and planar bound therefore extend
from all four corners. The spectral norm is convex in J; the inverse at
any point is a convex combination of the corner inverses with weights
proportional to the positive determinants (affine adjugate). This extends
both axial comparisons as well. A corner failure is a witness. This is
not a corner-sampling rule for curved maps, nor an analysis certificate.

Routine checks: `python3 -m unittest discover -s tests -p test_section_census.py`.
They include 50 seeded prisms, exact equality, rotations, scaling, translation,
singular corners, malformed lattices, missing material and duplication.
