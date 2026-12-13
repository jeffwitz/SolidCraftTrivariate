# Two-level THB pilot

Use the unchanged five-parent tutorial feature, clamp, traction, material
and automatic order 8 quadrature. Allow 8192 integration cells.
Use open quadratic C1 splines inside each initial conforming cell and C0
between them, with four coarse and eight fine intervals per axis. Mark
whole coarse cells in order of increasing distance of their mapped
centre from the pocket midpoint (4,4,6.3) mm, grouping equal distances
to nanometre resolution. Select the nearest predicted free dimension
to 21912 before solving. Require within 5%. Activate fine splines with
entire global support marked and truncate their terms from coarse splines.

Require exact partition of unity and shared nodal rows, relative reduced
residual below 1e-8, reaction imbalance below 1e-6 relative and sampled
displacement jumps below 1e-10 mm. Hold back affine spline reproduction
checks against independent polynomial values. Compare energy and the
same near-pocket section statistics as the local FEM study against the
55 µm reference and the retained C0 and selective solutions. No universal
gain, speed or peak accuracy claim. Report failures.
