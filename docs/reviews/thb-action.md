# Matrix-free physical THB corrections

Engineering notes for the [physical-grid contract](../capabilities/physical-grid.md#matrix-free-corrections-on-physical-thb-grids).
The [solver review](thb-solver-options.md) gives the underlying references.
See [how to run each option](../rtd/how-to/refine-physical.rst).

## From quadrature to internal forces

Take local coordinates t in a physical Cartesian leaf of widths h. The
existing integration gives 125 raw moments M(d) of t^d with the physical
volume measure, with each component of d between zero and four. They
include material fractions. Never apply the chart Jacobian twice.

1. Expand free coefficients through the fine clamp and weak-support
   extension P. Apply THB truncation and extraction B and gather the 27
   vector coefficients of each leaf. Convert each axis from cardinal
   splines to power coefficients using the rows (½, ½, 0), (−1, 1, 0),
   (½, −1, ½).
2. The coefficient of the physical derivative in direction j at exponent
   a is (aⱼ+1) times the coefficient at a+eⱼ divided by hⱼ, or zero when
   aⱼ is two. Apply isotropic elasticity to the symmetric gradient. Store
   the six physical stress components xx, yy, zz, xy, xz, yz.
3. For each exponent a form the tensor G(a) = Σ_b M(a+b) σ(b).
   Gradients cannot contain the monomial with all three exponents equal
   to two. The loop therefore needs 26 × 26 moment reads. A shear
   component contributes to both transposed gradient entries. No extra
   factor of two belongs in the stress itself.
4. Apply the transpose of differentiation and of the cardinal transform.
   A second pass sums incident leaf outputs in fixed order at each node.
   Apply Bᵀ. This vector supplies internal forces, strain energy and the
   support reactions. Only the iterative solve and the residual project
   with Pᵀ. A reduced residual alone cannot recover reactions.

The resulting action has the same quadrature error as assembling those
moments. Changing the volume rule is a separate experiment. In particular,
a full-leaf replacement based on a shell bounding box can silently change
the discrete volume when contributions from neighbouring native charts
still use panel quadrature. The product rule instead partitions the work
by whole chart restrictions, exactly once per restriction.

## CPU execution and the WebGPU boundary

The existing Rust helper holds the moments, inverse spacings and incidence
for one correction. A local pipe carries only cardinal displacement and
force vectors after setup. Per-leaf work and per-node reduction have
separate output buffers. Each invocation writes its own output. The
connectivity, offsets and incidence slots fit unsigned 32-bit indices.
There is no device pointer embedded in the data, shared floating-point
atomic accumulation, CUDA runtime or vendor-specific SIMD in the kernel.

This implementation runs on the CPU in binary64. A WebGPU implementation
would tile the local contractions across a workgroup, keep the same two
passes, and pack the components as scalar arrays with explicit strides.
It would also need a tested precision policy for cancellation in cut
moments, projected residuals and overlap solves. The current pipe protocol
is private to the CPU processes. Never reinterpret its packed triples as
an array of shader vec3 values. The direct coarse or pilot factor is
currently on the CPU. These tests do not qualify a shader or GPU speedup.

## Which option to try

* Direct factorization retains the positive-pivot checks of the assembled
  system. Start here for a new geometry.
* A repeated grid with compatible free coordinates is the useful case for
  `matrix-free`. Construct the final moments anew. Reuse the old factors
  for corrections, never as the solution to a changed operator.
* `two-level` trades a fine factor for a Galerkin coarse solve and small
  overlapping solves on the actual constrained fine matrix. It still
  assembles the pilot. The symmetric additive correction is positive
  when the coarse and local factors are positive and every free component
  is covered. This does not certify the full spectrum of the operator
  visited by CG.
* The threaded Rust stencil and the product rule can be selected
  independently. The product rule changes the discrete load-to-stiffness
  relation through its volume integrals. Check sensitivity to order.

## Engineering checks

These are single observations on one Intel Core Ultra 5 228V, with other
checks running on the workstation. Timing varies with load. No speed or
convergence claim. No new scientific reference was fitted.

### Desktop manifold

At `555aeef2` run the [native manifold](native-workflow-reception.md) with
the original feature and displacement job, `--engine rust --adaptive-thb
--thb-levels 2 --max-dofs 40000`, LP64 PARDISO limited to four threads,
the NumPy stencil and the same volume rule. Change only `SCT_THB_REUSE`.
Use a fresh output directory per invocation. Compare to the archived
direct solution on 42,557 material points of the same cut. All three
retain 35,571 free displacement components, 117 marks, the budget stop,
the accepted grid and orders 6 and 12.

| Reuse | Final setup + linear solve (s) | Calculation (s) | Command (s) | Solver peak RSS (MiB) | Relative stress tensor difference |
|---|---:|---:|---:|---:|---:|
| symbolic | 4.12 | 19.81 | 22.89 | 1362 | 4.33e-14 |
| matrix-free | 0.61 | 15.91 | 18.93 | 1164 | 6.35e-13 |
| two-level | 3.02 | 20.29 | 23.31 | 694 | 9.02e-13 |

The first column excludes quadrature and marking. RSS is the high-water
mark of the solver process alone. The matrix-free run needed seven
corrections, with a true relative residual of 1.12e-13 and relative
energy difference of 4.52e-13. Its final volume rule alone took 3.72 s.
Two-level used 10,962 coarse components and 97 then 79 PCG iterations.
The smaller factor saved memory here. It did not improve elapsed time.

A development check of the product rule recognized eight box spans and
49 prisms. The remaining 50 spans kept full chart integration. The
final rule used 31,237,344 volume stations instead of 78,850,368.
The computed volume agreed within 2e-12 mm³. Relative changes from the
original rule were 1.27e-5 in energy and 6.06e-4 in the section stress
tensor. This **fails** the unchanged-rule equivalence target. Deciding
which integration is better requires a separate order study. The
parallel pilot stencil also showed no consistent timing advantage
over the existing NumPy path.

### Filleted pocket

The [manual example](../rtd/how-to/refine-physical.rst) at `555aeef2`
has 30,276 free displacement components. With `check-order` the order
6 pilot and order 8 matrix-free correction took 12.71 s in the full
command. The ordinary depth-one schedule took 10.96 s because it
needed only order 8. Six pilot corrections agreed with the single
direct solve to relative coefficient difference 1.19e-12 and relative
energy difference 2.65e-13. Keep the shorter schedule when an order
study is unnecessary.

### Crossed cut

Use the [archived inputs](../results/crossed-localization/inputs.zip)
and `--adaptive-thb --max-dofs 90000 --thb-levels 5 --thb-schedule
check-order` with `SCT_THB_REUSE=matrix-free SCT_THB_STENCIL=rust`.
The repeated final order is deliberate. The ordinary adaptive schedule
can reach the terminal grid with no such repeat. Check against the
[archived field](../results/adaptive-grid/result.json.gz) and the existing
independent FEM with **995,340 free components**. The five stored
[reference hashes](../results/physical-thb/fem.sha256) were verified
before comparing. No FEM rerun.

The first replay at `555aeef2` took 187.79 s and passed the FEM gates.
It failed to avoid the final assembly. The fine grids at orders 6 and
16 had exactly the same 26,823 independent scalar coefficients, hence
80,469 free displacement components. Active sites increased from 28,052
to 28,081. The different weak rows prevented reuse under an equality
test on the entire extension.

At `4ba1396b` allow only switches between empty rows and multi-point
extrapolation rows, with every common row unchanged. A change to a
singleton row, the coefficient order or a common stencil still demands
assembly. The pilot inverse remains a positive preconditioner on the
same independent coordinates. The final action, right-hand side and
reactions all use the current extension. Never use an equal component
count as a reuse test.

The second replay reprojected 29 rows and completed eight corrections.
Order 16 still used 652,963,840 stations on 39,300 leaves. Final setup
plus linear time was 3.85 s, compared to 38.61 s on the assembled replay.
The volume rule took another 31.08 s. The entire five-pass command took
138.68 s, including 122.83 s in the calculation. Comparing only the two
linear stages would overstate the benefit on the application.

The relative residual was 1.89e-13, relative imbalance 6.67e-15, relative
coefficient difference 3.43e-11 and relative energy change 4.07e-12
from the archived THB field. Both 0.5 mm peak stations were unchanged.
The largest difference from the archived THB von Mises profiles was
3.37e-11 MPa. The separate FEM acceptance checks on both cuts and the
offset profiles passed, with 0.404% energy difference to FEM. No inference
about convergence of a pointwise peak on a sharp edge.

## Reproduction and limits

Build `cargo build --release --locked --offline --example physical-grid-cells`.
Run the [manual workflow](../rtd/how-to/refine-physical.rst), changing
the environment and input paths as above. The manifold is a local
desktop reception case. The pocket and crossed inputs are in the
repository. No solution is read by the solver. Use the existing
`scripts/experiments/crossed_localization/thb.py` inspection function
with the verified P5 probes after solving.

At `555aeef2` the 44 physical tests, `make check` and
`make check-published-geometry` passed, including 252 recipe replays.
The operator checks compare pointwise virtual work and the full stencil
on 50 seeds and their translated, scaled and axis-permuted copies.
At `4ba1396b` the 14 targeted solver, product, replay and schedule
checks passed including switches in both directions, a changed active
stencil, a replaced singleton and reordered independent coefficients.
`make check` also passed on that revision. The locally installed
companion reproduced the 30,276-component pocket with the Rust stencil
and a matrix-free last pass. This was a command-line check.
