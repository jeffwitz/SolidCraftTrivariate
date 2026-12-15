# Claim protocol · automatic marking on the crossed cut

Starting point 899623a9. This is a known regression case. The archived
geometry, support, load and comparison stations are frozen by the
[localization protocol](crossed-localization-protocol.md). No unseen
geometry accuracy claim. Use the existing whole-solid FEM with 995,340
free displacement components (P5). Use its coefficients, raster and
profile data only after the adaptive run has finished. No prescribed
probe coordinates, tip selection, load-dependent special cases or
FEM error information in the solver.

Use a geometry-based pilot. Compute mechanical indicators from the
current displacement solution, including volume equilibrium and natural
tractions on the real surface. Select additional cells by squared
indicator mass. Keep the native geometry and the physical Q2 field
family. Check the effect of changing loading on marks on separate
manufactured or generated cases. Record intermediate estimates and why
the loop stops. A depth, pass or free-component budget is not convergence.

For the known case, request up to five local levels with at most 90,000
free components and at most five pilot solves. Use volume order 6 in
pilots, 16 in the final solve, face load order 16 throughout. Check
the final field on both previous sections with the previous
[acceptance criteria](physical-thb-protocol.md), including the failed
1 mm location exclusion. Repeat the last solve at volume order 10
with the same extension. Keep failed attempts. Compare both solutions'
free DOFs. This tests agreement at specified physical points, not
pointwise error control by the indicator.
