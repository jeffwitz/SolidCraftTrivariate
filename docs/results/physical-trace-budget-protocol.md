# Pre-THB physical trace screen — fixed full-solid checks

Claim. Base `10631bee`. No manuscript, loading, production or THB changes.
This tests the proposed **space** criterion, not the accuracy of a loaded
solution. Prior pressure, travel, peak and rim failures stand.

## Fixed inputs

Use the complete J3-R C5 after stream and its archived SHA-256, with H
(all hexes) and A (replace only the rear plug according to the certified
[floor A](blind-floor-prisms.md) partition: 6,542 hexes and 16 prisms).
No rim substitution. Verify end-to-end incidence, matching clocks,
positive orientation at all probes, boundary tags and trace nodes. No
cut, projection, averaging, or geometric tolerance for gluing. The geometry
proof is inherited, not repeated. The two parts and loading faces are
exposed. Reserve A for after executable commit. Hold out a perturbed
and rescaled manufactured family and fresh interior face coordinates
for independent checks (seed 28417). Keep the original H readback as
an independent code path, not a solution oracle for A.

## Spaces and tests

Start with the unrestrained scalar L0 space before essential elimination.
Q2 on boxes, P2 triangle × axial Q2 on wedges. Share full nodal traces
(equivalent to a change from Bernstein coordinates). Use the actual
vertex-fitted affine lift including the incident one-ring, planar clamp
stencils and the full upper platen adaptation of the matched P/U runs.
Recompute neighborhoods for A. Compare to the uncorrected space as a
negative control. Check vector count, clamp and top-z masks separately;
no conclusion on the rank of the constrained kernel from counts alone.

1. Measure the physical value and full gradient jump on **all** matched
   faces. Use consistent normals and tangential coordinates. Include modes
   of zero value trace. Require D0, tangential residuals, partition and
   affine reproduction to relative/absolute scaled 1e−8; report any failure.
   Use independent off-grid physical gradients, not parametric smoothness.
   Record the face distribution by type and location, including the plug
   mantle and the prism interfaces. A sampled zero is not a certificate.
2. Quantify physical D1 constraints without solving elasticity. Use exact
   rational witness sites on the common face (at least degree-two lattice,
   then a finer independent lattice including quarter points), modular
   images at a good prime for the exact intended weighted least-squares
   fits, checking invertibility, and a second prime check. Reject bad
   reductions. Max rank over good images is a **lower bound** on rational
   rank; report the resulting **upper bound** on the dimension of a
   physically C1 subspace. Never sum face ranks. Include the number of
   independently adjustable modes left by the kernel on the plug alone
   with its mantle protected, versus all faces. Budget: 15 GiB per rank
   run; stop with an explicit partial bound if sparse fill exhausts it.
   Cross-check null vectors of known affine fields. No claim of exact
   dimension unless upper and constructed lower bounds coincide.
3. Test constant, affine, all six physical quadratic monomials (including
   combinations by a rank test), with values fixed by Q2 interpolation.
   A finite nonzero exact witness suffices to refute containment. Also
   test local support (private and small-patch modes), base lift plus a
   uniform prescribed top-z travel and free sliding as compatibility
   diagnostics. Check whether **unrestricted all-face C1** preserves full
   local quadratic approximation. If not, stop before promoting or refining
   it. A smaller dimension alone is not a pass. No adaptive selection from
   old FEM, stress, error or timing data.
4. Check the kinematic and energy implication independently: constant
   strain, arbitrary C0 data, actual gradient versus the normal-only
   reconstruction, equal-energy/opposite-strain counterexample, material
   jump and a parametric versus physical derivative counterexample. Include
   at least 50 seeded regular patches (translations, rotations and scales),
   an analytic tensor-product C1 count and near-miss rejections. Compare
   numerical Gramians/ranks on small patches against the independent
   analytic count. Report raw residuals. Use dimensionless manufactured
   tests with threshold 1e−8. No posterior error bound or proof from
   positive samples.
5. Check a constructive local smooth alternative on regular contiguous
   strips, preserving C0 at unqualified faces. Verify constant and affine
   fields, locality and the algebraic value/derivative transfer under one
   exact subdivision on controls, not a THB solve. Distinguish exact
   transfer of a fixed function from rebuilding its gradient stencil.

Each finding remains conditional on this base and these unprotected
interfaces. The outer round and floor screens do not qualify any new
analysis profile. No material/contact interface may be silently smoothed.
