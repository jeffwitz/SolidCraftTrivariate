# Opening fillet on the compact pocket: local rail diagnostic

This native history has five persistent parents. Four annular parents of degrees
(4,2,3) or (2,4,3) carry the opening fillet. The last axial span touches
the top cap. This diagnostic evaluates its homogeneous control net directly.

Run `python3 check_rails.py native-feature.json` in this directory with NumPy
and SymPy. The script follows the cap_fillet design regions. In the final
Bézier span, the homogeneous determinant vanishes identically along the cap
contact. Its derivatives in both inward transverse directions have strictly
positive Bernstein coefficients after splitting the rail parameter at one half.
The physical determinant divides this numerator by the fourth power of the
positive weight. A nonzero first derivative of the determinant implies physical
rank two at the rail. In a sufficiently small transverse neighborhood the
determinant is comparable to the sum of the two inward distances, uniformly
along each closed rail. For bounded parametric field derivatives, the stiffness
density is therefore bounded above by a constant divided by that sum, which is
locally integrable.

The result concerns the four cap contact rails of this stored history. It
does not certify every span of the fillet, the conformity of the mechanical
traces, a global discretization, or a solved filleted pocket.

## Whole-body reception

The [filleted pocket solve](../compact-pocket-fillet-mechanics/README.md) checks
all thirteen cells. A further Duffy q16 solve gave 0.03451224779957796 N·mm
with 438 free coefficients and relative residual 2.45e-14. The integrated
loaded area was 85.8137456736338 mm², compared with 100 − π(2.125)² mm².
The [q16 ParaView archive](q16-paraview.zip) contains the solution coefficients,
result JSON and a VTU. Displacements are evaluated on each cell's vertices.
Stresses are sampled at the 2,808 subcell centers to preserve interface jumps and
avoid evaluating inverse Jacobians on singular rails. These display samples
do not establish a bound on the physical maximum stress.

To regenerate the view from the root of the repository, extract the archive
and run the following command using Python with VTK, NumPy, SymPy and SciPy:

```sh
PYTHONPATH=scripts/experiments/compact_fillet python3 \
  docs/reviews/compact-pocket-fillet-rails/fillet_vtu.py \
  docs/reviews/compact-pocket-fillet-rails/native-feature.json \
  docs/reviews/compact-pocket-singular/history-job.json fields.npz fillet.vtu
```
