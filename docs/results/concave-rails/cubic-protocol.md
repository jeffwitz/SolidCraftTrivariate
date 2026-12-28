# Claim · Smooth cubic fields on existing loaded maps

Freeze before new solves. Base f6fbbc3f9. Reviewer archive SHA256
1c88fdf5ff6e94d9277088dc635009281f5163e8998f63f24e0d10fe2e99be3f
describes a different single-span step. Its replay is a known control.
Keep the pre-existing STEP, body, loading, restraints, independent FEM
files and all gates of protocol.md, nonuniform.md and spacing-protocol.md.
Keep the two longitudinal maps and the oblique wall. Use the same
quarter periodic boss, including the two transverse jet conditions.
No change to the pressure domain or contact exclusion. No normal atlas.

Use degree three in all directions with simple new knots per original
Bezier span. Share rational traces across spans at C0. Use the previous
grid topology, substituting (t+9t³)/10 on all clustered lists and leaving
uniform lists uniform. Local/background/along per span = 8/4/2, 12/6/2,
16/8/2, order 6. Check order 9 on the variable 12 case. Run a matched
cubic C0 control on the variable 8 case. Retain every failure. Use the
step first, then varying pressure, pocket and axial boss without tuning.
The last two are transfer tests, already known in Q2.

Use the spacing probe union augmented by all new clustered distances.
Compare the saved strip-only Q2 controls on these same probes. Recheck
reference stability, solver residual below 1e-8, reaction balance, full
force and volume, matrix nonzeros after constraints, time and scaled
conditioning. Test the 12 level as primary and 16 separately as a
refinement check. Require each load separately to have fewer unknowns
than its Q2 control, peak error <=2%, raw pointwise <=5% for tensor,
von Mises and tangent, displacement and energy <=0.5%, reference local
change <1% and global <0.5%. No timing gate. Do not infer universal
speedup, product qualification or coverage of lateral or ending rails.
