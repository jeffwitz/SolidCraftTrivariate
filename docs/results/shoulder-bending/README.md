# Lateral bending of two SolidCraft bosses

**24 December 2026. Keep partial joins experimental.** The graded
strong solve can reproduce local FEM fields without mortar, Nitsche
or propagating a matching partition. At about 62k unknowns both routes
still miss the work stability limit on both parts. These two layouts
admit a matching control. They cannot establish accuracy on the
contracting cycle M, where tensor propagation fails.

[Protocol](../shoulder-bending-protocol.md) at 72c8edeb7.
[Wall control](../shoulder-bending-control.md) at 2b6c007c1.
Pipeline be4be6a48 before repeating on B.
[Additional size](../shoulder-bending-size.md) at d92d7358c after B2.
B is an internal repeat on a known centred geometry.
All errors below are percentages against the fixed P2 STEP FEM
with 0.45 mm shoulder sizing, unless marked otherwise.

## Original two budgets

The offset boss B2 rises 14 mm with radius 6 mm. B rises 10 mm with
radius 8 mm. Both sit on a 60 × 40 × 12 mm plate. Clamp its base and
apply 1 MPa along X to the upper disk. E = 210000 MPa and nu = 0.3.
Sample 72 near and 48 reserved positions on five circles away from the
sharp rim. The tensor error uses the full symmetric tensor. Each
relative norm aggregates all samples in its region.

| Part and graded route | Work gap | Work change | Near displacement | Near tensor | Near von Mises | Reserved displacement | Reserved tensor | Reserved von Mises |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B2 direct | 0.767 | 3.987 | 2.012 | 7.393 | 4.723 | 1.782 | 6.340 | 3.642 |
| B2 matched | 0.167 | 1.259 | 0.861 | 8.258 | 6.765 | 0.829 | 5.347 | 4.065 |
| B direct | 0.489 | 3.293 | 0.955 | 6.892 | 4.187 | 0.765 | 5.953 | 4.728 |
| B matched | 0.107 | 1.007 | 0.452 | 8.221 | 5.258 | 0.321 | 4.419 | 2.580 |

Work change from the smaller budget uses the larger value as denominator.
Even 1.007% misses the 1% gate. B2 direct also misses the 2% near
displacement gate. All four pass the 2% work gap and 10% stress checks
at the second budget. Both routes miss at least one local check at
the first budget. The [full table](shoulder.csv) includes uniform,
axial and double grading. Every uniform or axial-only second budget
misses at least the near tensor and stability checks.

At 62,256 free DOFs, direct B2 near tensor error falls from 16.643%
uniform to 12.235% axial to 7.393% with both directions graded. Near
displacement falls from 7.652% to 5.088% to 2.012%. The original uniform
B2 work repeats within 2e-13 relative. The original, coarser FEM had
made that same uniform work look closer (0.99% vs 3.55% here).

## Supplemental B2 check

| Route | Free DOFs | Work gap | Change from ~62k | Near displacement | Near tensor | Near von Mises | Reserved displacement | Reserved tensor | Reserved von Mises |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Direct | 141744 | 0.020 | 0.787 | 0.567 | 4.399 | 3.204 | 0.519 | 5.190 | 3.722 |
| Matched | 141750 | 0.432 | 0.597 | 0.491 | 5.164 | 3.705 | 0.377 | 3.311 | 1.909 |

[Both additional runs](shoulder-size.csv) satisfy the mechanical screens.
The direct result improves with in-plane resolution alone. Changing the
comparator to the wall control gives work gaps of 0.385% direct and 0.025%
matched. Near tensor gaps then become 4.690% and 4.605%. Against cubic FEM
the corresponding work gaps are 0.634% and 0.224%. Reference sensitivity
precludes ranking the two couplings on these differences. This diagnostic
does not overturn any original failure or demonstrate asymptotic convergence.

## Reference and geometry checks

Reused byte-identical [prior inputs](../strong-coupling-fem/README.md)
including SolidCraft STEP and the independently built native sections.
The archived Boolean differences measured zero missing and extra material
on both parts. Original regular span checks still apply to this unchanged
geometry. Sampled positive determinants are diagnostics only. This study
covers regular extrusions with the tested rational basis. It makes no
admission decision for singular maps.

NGSolve reads the STEP via Netgen. Each mesh uses a 3.5 mm bulk target,
grading 0.4 and local rim sizes 1.2, 0.75, 0.45 mm for P2 with quadratic
geometry. The P3 check uses cubic geometry and 0.75 mm. P2 work changes
by 0.361% for B2 and 0.379% for B at the last two sizes. Cubic work
differs from the reference by 0.658% and 0.511%. On both sets across both
parts the P3 vs P2 relative differences stay below 0.60% displacement
and 3.74% stress, including von Mises. The earlier P2 near tensor changes
still exceed 5% on both parts. Treat local stress as an estimate.

IGA and STEP volumes agree with the analytical values within 1e-6
relative. The discretized FEM reference volumes **miss** that threshold
at 1.244e-5 and 5.021e-6 relative. All primary P2 meshes miss it, as
does B2 cubic. Fixed traction on the meshed disk changes the force by
0.0502% and 0.0266% on the reference meshes. The wall control adds a
1.2 mm wall and top rim cap. Relative volume errors fall to 3.55e-7
and 1.50e-7. Work moves by 0.407% and 0.282%. Both original comparators
remain in the tables. Across runs the normalized force and moment
imbalances stay below 1e-11. The 8 vs 12 point work change stays below
5e-8 percent on the doubly graded smaller grids.

## Discretization and replay

The lower and upper axial counts are independent. Tuples give planar
subdivisions per direction, then axial subdivisions below and above.

| Route | Smaller | Larger | Additional B2 |
|---|---|---|---|
| Direct | (2,6,8) 25428 | (4,4,4) 62256 | (6,4,4) 141744 |
| Matched | (2,3,3) 24948 | (3,3,4) 61170 | (4,4,5) 141750 |

Budget pairs differ by less than 2%. Direct axial resolution decreases
between original budgets. These are size comparisons on non-nested grids.
Quadratic spacing clusters breaks towards the shoulder from both sides.
For radial grading, rim endpoints seed oriented directions, and full
neighbours share the orientation. A split master grades only the adjacent
half and preserves the midpoint. With two subdivisions that half has
no interior break. No new geometric cut is propagated. The exact rational
trace elimination uses the union of actual break locations. Ranks stay
unchanged across grading modes. Matched sections have zero partial joins.
The [original method](../strong-coupling-fem/README.md) applies, including
its global elimination limitation. The local samples invert the original
planar map, differentiate the rational field, and verify coordinates
and the identity gradient with affine test fields.

Use the previous or current archive and the same Python environment as
the original study. The components were run locally. The wrapper sequences
them in a fresh directory. Netgen results can vary with numbering.

```sh
src=$(realpath scripts/experiments/strong_fem)
bash "$src/shoulder.sh" "$archive" /tmp/shoulder-replay
(cd /tmp/shoulder-replay && python3 "$src/shoulder_size.py")
```

In the tables, tiles means direct, matched means propagated, and levels
0, 1, 2 denote the three sizes. Work is in N mm, volume and balance
columns ending in _rel are ratios and all gaps and changes are percentages.
Local measurements contain no edge peaks. Next test an obstructed layout
with the same discipline on FEM geometry and local stress.
