# Homogeneous two-cut crossing: THB with and without offset bands

**Claim, one known geometry and one load.** [Original freeze](offset-thb-dirichlet-protocol.md)
`0d5bba02` on `76a4f51a`: **fails** the global gate, including both
near-budget comparisons. [Depth follow-up](offset-thb-depth-protocol.md)
`3e5648eb`, trace clarification `771e4775` before its solves: **both arms
pass**, and fitted corrections give lower primary line errors at both orders.
Do not substitute the follow-up for the first experiment. These are sample
and integral checks against a discrete FEM, not certification or a rate study.

[Metrics including both orders](offset-thb-dirichlet/metrics.json) ·
[16 raw tensors](offset-thb-dirichlet/stresses.npz) ·
[Replay and tests](../../scripts/experiments/offset_thb/README.md).

## Fixed problem

Revert to **homogeneous** direct sketch CSG, not the skin. Two intersecting
spline cuts, chamfer, R2 and full volume. Isotropic E=70000 MPa, nu=0.33.
Bottom clamped, vertical travel −0.001235415760227482 mm uniform on the
flat top only; no tangential constraint there, no pressure. This is case U,
**not** the integral control. Reuse its [NGSolve reference](dirichlet-crossing.md),
989443 free components, reaction magnitude 4490.425627 N, energy 2.773771295
N mm. `Uref` (not pressure P5) and existing four physical lines, 2224
stations each. Positions and stresses only enter postprocessing, not marking.
The reference and design are known; no blind generalization. No change to
construction tolerances, material, spline collar, baseline or FEM solution.
The background is immersed; these are not fully fitted U-spline spaces.

## First experiment: transverse grading only after common boundary splits

At each step retain coarse functions with support outside the marked
windows, expand by Q2 insertion, remove the child rows completely supported
inside the windows and add these children as unit columns. Tensor in Y.
The nonuniform finest XZ carrier is an integration and extraction device,
not the active Cartesian grid. Restrict its stiffness and coupling by exact
basis transfers before screening. Partition of unity and affine reproduction
are checked before the cut-support screen. Original cubic collars remain
additive, 6840 components, including their zero-jet cutoff. Composite 3×3
subdivision of each collar section span, 2q Gauss per direction per subspan.
Bulk q6/q9 split by sketch and finest grid events. Level zero is archived
case U: the first increment also adds common boundary grading and improves
integration resolution, so it is not a pure one-level THB ablation.

q9. R and U have identical relative errors since 2U=|R d|. A/B columns
are relative Euclidean norms (%) of raw station von Mises differences,
not pointwise maximum errors. Time is one wall-clock direct-solve observation
in seconds (includes lifting and residual, excludes assembly, shared machine).

|Space|Free|R (N)|R/U %|A .5|B .5|A 1|B 1|Solve s|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Bare 0|39855|4554.252|1.4214|6.8625|6.8031|4.7716|5.1427|–|
|Offset 0|46695|4548.681|1.2973|2.8263|2.8348|1.9757|1.9504|–|
|Bare 1|56079|4540.094|1.1061|2.5630|2.7137|1.5957|1.5788|16.76|
|Offset 1|62919|4539.228|1.0868|1.0122|0.9784|1.0227|0.9303|38.49|
|Bare 2|62799|4539.416|1.0910|1.2834|1.2051|1.1887|1.2311|16.66|
|Offset 2|69639|4539.098|1.0839|0.8861|0.7865|0.9257|0.8704|39.38|
|Bare 3|69066|4539.388|1.0904|1.2313|1.1467|1.1872|1.2254|19.89|
|Offset 3|75906|4539.087|1.0837|0.8582|0.7617|0.9211|0.8587|40.23|

**Failed**: all first-series R/U errors exceed 1%. Bare 1 still chooses the
wrong end on A (42.11 mm); all other refined pairs pass the four line gates.
Offset 1 vs bare 2 (+0.19% free), offset 2 vs bare 3 (+0.83% free): both
primary errors and reaction error are smaller at both orders, but neither
qualifies as a win under the frozen rule. Moving offset 2 to 3 changes R by
only 0.011 N. Refining just the turns misses an important direction.

![Transverse ladder and separate depth trial](offset-thb-dirichlet/ladder.png)

## Separate depth trial

From the bare level-2 q6 vector, lift to the common candidate Y space and
compute the residual work of one independent detail per candidate. Sum
squared work divided by each test's diagonal elastic work; not an error
bound. Of 19 candidates the highest score is at the blind floor (40 mm).
Select 22.5, 34.5, 37.5, 40, 40.5, 43.5 mm from the side entry. The six
knots run through the section, **not** fully local 3D octree refinement.
Reassemble the two spaces at transverse level 2 with that same Y grading.

|Space|q|Free|R (N)|R/U %|A .5|B .5|A 1|B 1|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Bare|6|81467|4534.012|0.9706|1.2733|1.2153|1.1696|1.2142|
|Bare|9|81467|4534.004|0.9705|1.2731|1.2151|1.1696|1.2141|
|Offset|6|88307|4533.941|0.9691|0.8638|0.7842|0.9081|0.8613|
|Offset|9|88307|4533.933|0.9689|0.8637|0.7834|0.9085|0.8617|

Both pass, narrowly on reaction. At q9 adding the collars (+8.40% free)
changes R by just 0.071 N but lowers A/B half-mm errors by 32.2/35.5% and
one-mm errors by 22.3/29.0%. The hybrid reduces A/B half-mm errors by
69.4/72.4% vs archived offset 0. Neither gain is a cost-matched comparison.
The smaller offset-3 errors on some lines remain in the table: not every
quantity improves together. The following peaks are sampled, in MPa.

|Line|FEM|Bare depth|Offset depth|Offset motion mm|Offset amplitude error %|
|---|---:|---:|---:|---:|---:|
|A .5|4.44783|4.48935|4.46750|0.05045|0.442|
|B .5|4.44059|4.46086|4.43906|0.05045|0.034|
|A 1|3.45637|3.49324|3.49596|0|1.146|
|B 1|3.40890|3.42876|3.43156|0.06320|0.665|

Both methods choose the FEM end for both primary peaks; bare depth hits
the exact two FEM stations. The bands do not improve that location or the
one-mm peak amplitudes. Relative full-tensor line errors are 1.51–1.67%
for the final hybrid: the sub-percent line result is specific to von Mises.
The FEM peak ordering is a discrete comparator, not a continuum guarantee.

![Raw profiles on both turns compared to the platen FEM](offset-thb-dirichlet/profiles.png)

## Trace, checks and cost

The initial q6 run inadvertently constrained 70 zero traces near the round;
q9 caught signed cancellation in differences of equal primitives. The
[regression](../../tests/regressions/offset_thb_platen.json) records the
counterexample. Discarded that run. Use support disjointness first; verify
by splitting the flat at bore and knot events. Both orders and all three
levels agree on 630 prescribed rows. For the depth trial two additional
supports are entirely in the bore (838 rather than 840). Three weak positive
normal traces must still get D: the trace guard refused before factorization;
see the dated-by-commit clarification. No screened free unknown restored.
Direct reconstruction on sampled flat intervals, separate base-only balance
and both integral checks pass. No earlier discarded solutions scored.

All 16 accepted-for-scoring solves have relative residual <1e-14, base-only
imbalance <8e-11, total imbalance <2e-12, work mismatch <1e-14. q6–q9
relative changes <0.00018% in energy, <0.007% on every line. For each hybrid
run 75636 sampled two-sided collar checks (the common C1 background cancels),
max tensor jump <1.2e-13 MPa. No certificate of global peak or injectivity.
Five targeted tests include an independent eigenvalue readback of all 64
new line scores. See metrics for the gate booleans. No host or production
solver change; no full integration suite.

Shared first-series q9 bulk/coupling assembly ~31/44 s. Extra depth marking
~27 s after the bare 2 pilot. Adaptive q9 bulk/coupling assembly ~42/42 s,
solves 25.41 s bare vs 45.09 s hybrid. Parallel jobs, single observations;
not evidence of better wall-clock efficiency. Next useful comparison:
matched total cost with adaptation in all directions, and a second independent
load or geometry; no inference to the bonded-skin failure.
