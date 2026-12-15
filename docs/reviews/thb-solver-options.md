# Solver choices for physical C¹ THB

This is an engineering proposal based on the [desktop manifold](native-workflow-reception.md)
and [physical grid contract](../capabilities/physical-grid.md) at `7b0d0dab`.
No change to the default backend, stopping rules or qualification.
The question is how to recover the same field sooner. The global stress
maximum on the sharp slot remains unresolved.

## What runs today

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

## First implementation order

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
