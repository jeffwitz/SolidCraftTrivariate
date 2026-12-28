# Claim · Smooth cubic transfer across partial walls

Freeze before new field solves on base 73ebb530f. The reviewer ZIP
Cubique_revue_pour_Astra.zip (SHA256
9db0117b0d45c68b5900f1089ed4b0548eaed9fbd7dea7f3ca88965998e902bf)
contains estimates only. No private inputs. Known Q2 and FEM work values.
First use public material_cells/13_two_stacked_bosses, hold back
placed_cells/08_plate_boss_cut_by_step for the same untuned replay.
Use wide_columns --placed on the existing histories. No geometry edits.
Body SHA256 in order
5899207914a2c5b97856515d4c78f4f0d85c88d1f1ab7d54569927514f8a6b9a
and 906d9afc9eff616d89fa4291a36af5a3a3724fd62aac5eb25eec1e5bde108735.

Compare the column-elasticity Q2 field at 4 mm with degree 3, simple
internal knots, at 6 mm primary and 4 mm secondary. At least one cell
per direction, ceil of longest sampled line over spacing. Split analysis
traces at common marks of native spans, allow an independent grid on
each piece. Share one rational denominator per trace, with a transverse
endpoint lift. Use common physical height intervals, C0 at native span
and height breaks. No penalty or multiplier. Test a one-cell direction.
Check partition of unity, coordinates and gradients (hence rigid and
uniform fields), a non-affine x z² field including gradient, and arbitrary
trace coefficients on both sides at endpoints and interior stations
before loading. Require errors below 1e-8 scaled by max(1, reference).
Report shared segments and differing denominators.

Compare the volumetric bed and force in column-elasticity, under identical
bounds from Q2 at 4 mm. Same material. Use six-point Gauss per split
planar interval and at least four in height for cubics. Compare work and
volume to the Rust table for Q2 (relative error below 1e-8 on Q2 replay).
Require relative residual below 1e-8, positive work, cubic volume within
1e-6 relative to Q2. Compare raw displacement and stress at the same
200 Q2 interior samples (reviewer Model.sample, RNG seed 7) with the
reviewer's curved tet10 STEP solve at 5 and 2.5 mm. No omitted points.
For each load require work and displacement norm errors <=0.5% and
reference changes <=0.5% for both. Stress norm errors and reference changes
are diagnostic only. No peak or real clamp claim. Preserve failures.
Report reduced counts, stored entries, factor time, process peak RSS and
work in isolated sequential Python runs, one BLAS thread, same CHOLMOD
ordering for both fields. No speed gate. No production admission.
