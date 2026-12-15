# Global cubic field rejected for interactive use

Capability investigation on the crossed native cut, h0, graded q8.
The owner requires a replacement to solve at least as fast as the
existing singular-map path on the same job. Keep the existing desktop
solver. Do not trade equilibrium accuracy for runtime.

Temporary cubic rational Bernstein cells with exact cross-multiplied
trace constraints and selective gradient matching passed generated
traction tests. Diagonal CG reached the 20,000 iteration cap after
7 min 24 s. An overlapping additive Schwarz run was interrupted at
11 min 37 s without a completed solution. These are development logs,
not a performance study. No peak stress result was obtained for Q3.
The prototype, options and preconditioner were discarded.

The existing affine diagnostic remains useful. Next investigate a
local change of analysis coordinates or a compact affine-complete
basis on distorted cells. Verify unchanged traces, affine reproduction,
rigid motions, and energy integrability before timing the same solve.
Check one-sided stresses independently. No CAD change or tolerance
decision requested.
