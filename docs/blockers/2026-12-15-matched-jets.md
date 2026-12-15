# Aligned transverse jets on the crossed study

Offline engineering check following [Schur reduction](2026-12-15-product-schur.md).
At bd48aa74 run the same inputs with one OpenBLAS thread.

```sh
for q in 8 12; do
  python scripts/experiments/affine_space.py build/jet "$q" --smooth --rails --mixed --balance 1 --matched
  python scripts/experiments/affine_space.py build/jet "$q" --smooth --rails --mixed --balance 1 --matched --protect --schur
done
```

Use the same affine_check, trace_load_check and conditional submodel probes
as for the previous trial. Inspect raw stresses independently on each side.
No selection rule uses the cell indices reported below.

The numerical filter retains 362 of 1,258 face pairs, previously 205.
Without products the free displacement count changes from 29,112 to
25,968. Projection entries grow from 26,875 to 89,845 before supports.
The two cubic lines on 421/423 share their endpoint. A fixed six-entry
limit discarded all twelve seven-entry equations. At q12 without products
the largest von Mises difference there goes from 0.131 to 2.89e-9 MPa
on 5 by 5 Gauss samples, and from 0.173 to 3.90e-9 on 16 by 16.
The maximum sampled tensor jump over all selected faces is 2.32e-7 MPa
or less. This local repair does not resolve the global defect.

On 549/569 the transition vector obtained by solving J₂ v = J₁ e₀
has a transverse component around 1.12e-6 and varying tangential
components reaching 0.0426 and 0.00625. The derivative difference
matrix after C0 identification has numerical rank 21 for 12 face nodes
on 8, 12 and 16 samples per direction at relative cutoff 1e-10.
This is a risk of overconstraint, not a proof of locking. The largest
5 by 5 jump without products remains here at 2.451 MPa for q8 and
2.452 for q12. Local traction defects are 0.313 MPa at both orders.

With products the old limit of 4,000 candidate columns refused 8,088.
An in-place Gram factor with a 512 MiB array budget permits the trial
without changing pivot tolerances. The displacement count is 30,738.

The protected mixed Schur residuals pass (relative force below 7.3e-10
and auxiliary below 4.8e-11). At q12 the 16 by 16 difference on 421/423
falls from 5.000 to 2.82e-9 MPa. Yet the maximum on the global 5 by 5
screen is now 3.572 MPa on 412/414 at both orders. That pair belongs to
one parent with nonparallel transverse columns. The q12 local traction
defect is 0.289 MPa. Face and 0.1 mm von Mises values are 1.583 and
1.581 MPa versus 2.061 and 2.030 MPa in the conditional radius 2 mm
order 7 submodel.

Both attempts fail. Do not enable either in production. Check whether
the maps themselves provide freedom to move the internal cuts before
adding more equations. No owner decision requested.
