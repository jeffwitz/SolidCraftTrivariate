# Solver choices for physical C¹ THB

The engineering baseline is the [desktop manifold](native-workflow-reception.md)
and [physical grid contract](../capabilities/physical-grid.md) at `7b0d0dab`.
The replay below checks the changes against this baseline.
The question is how to recover the same field sooner. The global stress
maximum on the sharp slot remains unresolved.

## Implementation and engineering replay

The [physical-grid contract](../capabilities/physical-grid.md#direct-solver-and-budget-screening)
records the selection and refusal rules. The isolated LP64 check, direct
solve, symbolic reuse, retained load and early budget screen are enabled
by default in the common driver. Pilot-preconditioned CG remains opt-in.
The uniform path now uses the Rust volume accumulator with its own panel
rule. Pilot derivatives use the existing tensor geometry contractions.
Pilot positions retain their prior evaluation order so stations on
dyadic knots keep the same owner. Forming the symmetric stiffness in
3 × 3 blocks keeps zero cross terms inside a coupled pair from changing
the scalar pattern between two orders.

### Desktop manifold

Replayed the same [geometry, load, order and command](native-workflow-reception.md)
on the Core Ultra 5 228V with NumPy 2.4.4, SciPy 1.17.1 and separately
installed oneMKL 2026.2.2 LP64. The archived SuperLU run took 172.17 s.
One complete automatic command took 26.19 s with a four-thread MKL limit.
The solver reported 22.78 s and the process high-water mark was
1,407,548 KiB. These are individual workstation observations. They include
different factorization algorithms and integration implementations.
They do not measure scaling with the number of threads.

The initial q6 solve marked 117 cells. A subset of 4,639,552 of the
125,267,904 proposed q12 points established at least 42,357 free
components. This exceeded the 40,000 limit. Full integration in the
previous run counted 43,893. Reintegrating the retained 12,019 leaves
at q12 used 78,850,368 points and 35,571 free components. The numerical
factorization was repeated. The projected residual was 2.06e-14 and the
relative force imbalance was 6.67e-13.

Compared to the archived discrete field, the relative coefficient
difference was 2.29e-13 or less and the relative energy change was below
2e-15. Over 42,557 material stations on the same section at y = 12.15 mm,
the relative stress tensor difference was below 4.4e-14 and the largest
absolute von Mises change was below 3.3e-13 MPa. This checks reproduction
of the solution. The sharp-edge peak remains an open accuracy question.

### Other paths

A separate uniform collector run retained 10,884 free components at q12.
The relative coefficient difference from the previous desktop study was
below 3.3e-13. The filleted tutorial pocket exercises both the uniform
14,544-component and the 30,276-component adaptive field at q8. Use the
[manual commands](../rtd/how-to/refine-physical.rst) and change only the
solver and output directory for paired direct solves.

The [crossed cut](thb-schedule.md) completed the adaptive schedule
through depth five at q16 with 80,469 free components. Screening counted
at least 76,521 against a budget of 90,000, so it continued with the full
652,963,840-point rule. The command took 145.40 s including 128.07 s
in the solver, with a peak of 3,688,516 KiB. This larger run already
used PARDISO in previous checks. Screening added 3.67 s here. The final
volume integration took 31.38 s. Replacing fully covered leaf integrals
or changing the solver hierarchy needs separate qualification.

The ordered markings, sample count and stop matched the
[automatic archive](../results/adaptive-grid/result.json.gz).
The maximum coefficient change was 7.19e-13 mm or less. Re-evaluating
both fields on the archived tracks gave the same two 0.5 mm peak
stations and a maximum von Mises change below 1.4e-12 MPa. Both passed
the previous comparison gates against the [archived FEM](../results/physical-thb/fem.sha256)
with 995,340 free displacement components. Its energy differed by 0.404%.
No new FEM solve was needed.

### Reproduce without accumulating runs

Use the [previously archived inputs](thb-schedule.md#reproduce) and the
manual build command for `physical-grid-cells`. Run the common driver into
a fresh temporary subdirectory. Save the command log and field checks
before releasing the directory. Keep the primary models and reference
results. No automatic deletion applies to user studies. Solver and helper
RSS readings in the Linux command log are cumulative high-water marks,
not simultaneous usage or allocations specific to each pass.

## Baseline at 7b0d0dab

Trace the driver from `scripts/solve_native.py` through `physical_desktop.py`
to `experiments/physical_adapt.py`. The physical Q2 field lives on a
Cartesian hierarchy. Native rational charts supply material integrals.
Reconditioning a chart derivative is a different problem from reducing
fill in the linear system.

* `experiments/thb_moments.rs` already splits the volume samples into up
  to four worker groups. The boundary calculation runs separately.
* `experiments/physical_thb.py` builds an explicitly symmetrized reduced
  stiffness. It defaults to [SuperLU via SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.splu.html)
  with a symmetric ordering. This is still LU. The driver caps OpenBLAS
  and OpenMP at one thread on this path.
* With `SCT_THB_DIRECT=mkl`, the existing THB path uses three MKL threads
  and calls `sparse_spd.py` on the upper triangle. [oneMKL PARDISO](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2025-2/onemkl-pardiso-parallel-direct-sparse-solver-iface.html)
  can use nested dissection and parallel Cholesky for SPD systems. The
  separate uniform physical field still calls SuperLU.

## Design rationale

1. Make the installed LP64 backend discoverable and visible. Retain the
   portable backend and a user override. Validate the runtime, thread
   limits and a small SPD solve before selection. Record the actual choice.
   Never hide a numerical factorization failure. Qualify the uniform path
   separately. Avoid nested parallelism.
2. Keep the requested quadrature on the final accepted space. In the
   manifold replay the first grid already consumed 35,571 of 40,000 free
   components. A proposed 43,893-component grid incurred 125,267,904
   volume samples before rejection. If the level is explicitly capped at
   one, the existing terminal schedule avoids this attempt. That constraint
   also prevents deeper adaptation on other problems.
3. For automatic operation, consider a lower bound on *discrete* support.
   For a fixed hierarchical basis, total box integral and positive quadrature,
   a subset of nodes at their original weights gives a lower sum for each
   nonnegative basis function. Count only free, independent strong functions
   after clamp handling. Stop a candidate only if the lower count already
   exceeds the budget. This requires conservative numerical enclosures,
   including errors in moment contraction. A margin used in a pilot is not
   a proof. Otherwise finish the existing check. Preserve all geometry and
   accepted-grid integration gates. Distinguish a bound from an exact count.
4. Separate [analysis, factorization and triangular solves](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2026-2/pardiso.html).
   Reuse a symbolic analysis only on identical canonical sparse structure.
   Reuse numerical factors directly only for an unchanged reduced operator.
   Different loads can change adaptive marking. Reassess it before reusing a
   final grid. For the same hierarchy, coefficient order, extension and clamp,
   use the pilot factor as a fixed SPD preconditioner for CG on the actual
   final matrix. Check the true projected residual and force equilibrium.
   Require a justified SPD path, cap iterations and retain direct verification
   for breakdown, near-threshold or unsupported cases. See the [survey on
   related linear systems](https://www.mdpi.com/1999-4893/13/4/100).

## Larger systems

The [operator replay](thb-action.md) implements the two-level,
parallel stencil, matrix-free and separable integration options. The
discussion below records the rationale and remaining open directions.

[De Prenter et al.](https://arxiv.org/abs/1903.10977) address immersed
discretizations with locally refined THB bases. Test a symmetric multigrid
cycle with local Schwarz blocks covering small material intersections.
Construct blocks using support fractions and actual constrained stencil
couplings. Respect all three displacement components. Check transfers after
extension and clamping, since nested raw splines alone do not ensure nested
reduced spaces. Check physical affine reproduction, constrained traces
and positive definiteness of the coarse correction.

[Hofreither, Mitter and Speleers](https://doi.org/10.1093/imanum/drab041)
localize smoothing near refinement. [Bracco et al.](https://arxiv.org/abs/1912.12073)
give an additive BPX alternative. First check mesh grading and the number
of overlapping levels in both spatial and directional hierarchies. Neither
result alone qualifies the immersed, extrapolated elasticity space.

Separately, fully interior physical boxes admit analytic polynomial
moments. Certify the material classification and avoid double counting
before replacing any chart contributions. Keep the existing rule on
uncertain regions. [Marussig et al.](https://arxiv.org/abs/2308.15034)
separate regular and cut support, while [Divi et al.](https://arxiv.org/abs/1911.11519)
allocate integration effort using an error estimate. These are directions
for a subsequent integration study. The current moment path already
compresses the sampled stiffness integrands.

## Before changing defaults

Retain unchanged geometry, load, free-space identity, marking, stop reason,
final order, residual and force gates. Compare actual stress tensors on
the archived sections. Exercise changed extensions, near-budget grids,
reordered indices, rotated and rescaled solids, a swept cut, a spatial
seed and a case that really admits deeper refinement. Track time and peak
memory including preparation and rejected work. Measure field export
separately. A scientific performance comparison needs its own protocol.
