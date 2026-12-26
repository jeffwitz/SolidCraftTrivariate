# Claim · Independent tetrahedral stability diagnostic

Freeze after transfer-protocol.md. The initial free-end references disagree
by over 20% on raw stress and nearly 1% in shelf displacement. Keep the
original verdict. The additional runs have no held-out specimen and
cannot promote it. Check whether refining the FEM reference near the
circular surface and around the shelf root materially changes the
comparison. Reuse the FreeCAD STEP, exact load, restraint, element,
quadrature, full probes and the existing IGA solution at 12 and order 6.

Use two Gmsh size fields. In mm, cap the sizes at 0.75 and 0.6, respectively.
At distance d to the quarter-circle extruded along y use 0.18 + 0.45 d
and 0.12 + 0.45 d. Use the same rule for distance to y=10,z=3.
In the shelf region y>=10, z<=3 also cap sizes at 0.43 and 0.33, with
slope 0.45 away. Combine by minimum. Keep the default curvature rule,
disable extension of boundary element sizes. Use one thread.
Skip a factorization above 450000 free unknowns for memory, recording
the unresolved result. Count initial element lookup misses and require
a witness at every point by testing 48 neighbouring cells, as in the
corrected initial replay. Keep the same error metrics and stability
limits for intermediate to fine change. Report both successes and
failures. No interpolation between grids or smoothing of stresses.
