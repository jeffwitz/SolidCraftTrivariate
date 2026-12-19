# Claim: symmetric weighted Nitsche on the unchanged fitted collar

Frozen before measurements at `2ca25469`. Same full rounded bridge, side
strip, geometry proof, DOFs, quadratures, material, clamp and pressure,
P5 files/hashes and four profiles as [the penalty study](collar-crossed-fem-protocol.md).
Both sections previously known. Keep both out of assembly; assess only
after code freeze. No other shapes or general accuracy, cost or continuous
coercivity claim. No new knots or change of the nonmatching quadrature:
use common physical points of the same retained-side rules, not an overlay.

Take n outward from the retained volume into the collar, jump retained
minus collar. Subtract the weighted average of trial traction (both using n)
tested against the jump, and its transpose. Add gamma times the harmonic
trace constant times the jump product. For each adjacent element estimate
C_i as the largest generalized eigenvalue of its integrated squared traction
on **all tied pieces together** against its volume elastic form in the local
full cubic rational Bernstein space modulo the six rigid modes. Use the actual
face and volume quadratures. Positive weights inversely proportional to C_i;
C = 1/(1/C_A+1/C_B). Check normal orientation, reject failed projected
factorization or nonpositive constants. These are numerical estimates,
not analytical bounds. Require scaled SPD solve without pivot repair.

Runs: coarse (6,14) and fine (6,14), fine primary (9,20), gamma=2. Repeat
fine primary at gamma=20. Also run a matched spring control on the fine
primary at gamma=2, removing only the two consistency terms. Preserve
previous constant-penalty controls. Record external half-work, bulk strain
energy, signed consistency and positive stabilization energies separately.
Use the unchanged [gates](collar-crossed-fem-protocol.md), including 1%
external half-work, 5% each VM profile and peak, same end and <=0.75 mm
on both half-mm lines; A 1 mm unresolved. For both final order and gamma
checks require <0.2% energy and <2% VM change. At the independent 4x4
trace points check physical stress and traction jumps (1e-5 MPa), not the
single numerical flux. Require component gaps <=1e-7 mm. Report missing
and failed checks as such. Include a manufactured affine patch and a
nonzero jump sign check. Keep production and the previous study unchanged.

## Supplementary coverage diagnostic

After observing 645 vs 655 distinct sampled elements in the fine assembly
logs, before counting uncovered trace patches: enumerate all expected
collar rear and cap element faces by topology. Compare areas integrated
on each collar face with its share of retained-side weights at 14 and 20.
Include zeros and report unsampled area; this is a diagnostic of the frozen
rule, not an acceptance change or a new solve.
