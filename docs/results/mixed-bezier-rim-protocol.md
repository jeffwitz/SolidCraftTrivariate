# Additional independent rim controls, after the exposed L4/L5 comparison

Claim supplement to [the original freeze](mixed-bezier-protocol.md). The
original L4/L5 spread already exceeded 5% in every group. No replacement
of the primary verdict. The P/U field solutions and 2,220 positions have
been used. This is a new sensitivity test, not a held-out geometry. Reserve
the two new FEM meshes and stress fields until their reader is committed.
No further change to H/W/M modes, grading, loads, area, thresholds or sites.

Use the SHA-locked C5 `opening-bevel-fit/native.step` in Gmsh and two
whole-body meshes of quadratic tetrahedra. Use the same physical groups,
quadratic Jacobian screen, material and clamp as L5; **no** A/B line p
bias. Centre the mesh size field on the rectangular boundary of the top
platen derived from the designed rim. d = Euclidean distance to this
closed rectangular wire, in mm. Request min(3.6, h + 0.32 d, 2 h + 0.35
max(0,d−2)) mm for h=0.36 then 0.23 mm. Keep the two P/U solves separate;
prescribe the exact same uniform vertical travel on the same planar face.
Use NGSolve second degree H1 with the same SPD backend. Hard cap 1.1M
scalar free components and 15 GiB per solve; refuse oversize. Check positive
factorization, free residual and force/work defects <1e-8, area and volume
within 0.01% of J3-R. Require unique strict inverse at all 2,220 original
positions, max residual <1e-6 mm. Preserve failures and raw tensors.

Read norms of full stress and VM versus finer control by P/U and straight/
tapered, reporting coarser vs finer. Same thresholds as original: if full
stress spread exceeds 5%, unresolved. Otherwise flag absolute differences
>10% or deterioration >2 percentage points relative to H on either norm.
No continuum bound, use for interpreting local differences only, never for
claiming the original failed gates pass. Do not rank cost or use these
solutions to edit the manuscript.

## Additional freeze G (after the F0/F1 geometric refusals)

F0/F1 both refused before factorization on domain area and volume. Do not
relax those gates or treat these controls as solved. Their size function
ignored the spline profiles. G0 and G1 use respectively the minimum of F0
and F1 sizing with the historical `crossed_localization/mesh.py` L4 field
(h=0.38, remote=3.55) in **both** arms. Only meshing changes, not enrichment.
The same 1.1M, 15 GiB, positive factorization and accuracy gates apply. If
this second sizing strategy fails, stop this reference extension. All four
load/group controls and earlier failures remain visible. No new field design.
