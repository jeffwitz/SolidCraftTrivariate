# Open-face matching did not qualify the local stress

The [local screen](../capabilities/automatic-q2-continuity.md#local-stress-acceptance-diagnostic)
was recorded in f666b6eb. This is a failed engineering gate on a single
study. Retain the experimental solver. Do not promote the peak to a
design value.

The +Z end carries (0,0,−1) MPa. Its 138 sampled cell faces cover
3066.947842 mm². The area RMS of ‖σn−t‖ at 8 × 8 Gauss points was
0.623287 MPa before and 0.631606 MPa after extension at 15,702 DOFs.
The latter reached 9.608 MPa locally. Galerkin traction conditions are
weak. Global force balance and continuity across artificial interfaces
alone are inadequate local stress checks.

At (−13.00000263,−13.00001594,49.99997) mm the extended solution gives
14.8571 MPa von Mises and +7.3652 MPa σzz. Even interpolating the exact
affine displacement for uniform uniaxial −1 MPa with the nodal basis at
this location gives −0.4948 MPa σzz. This local interpolation test
bypasses the linear solve. It does not isolate all contributions to the
peak. The parent has degrees (3,2,3) and the trial uses Q2 plus lifts.

## Conditional submodel

scikit-fem 12.0.2 assembled quadratic 27-node bricks on a physical box
beneath (−13,−13,50) mm. All five artificial faces take interpolated
displacement values from the IGA study. The flat upper face takes the
prescribed traction. The table shows center von Mises in MPa. Surface
gradients are evaluated from the interior element.

| R mm | 5 per axis | 7 per axis | 9 per axis | 7 per axis at depth 0.1 mm |
|---:|---:|---:|---:|---:|
| 0.5 | 3.721 | 3.725 | — | 3.571 |
| 1 | 3.188 | 3.187 | — | 3.033 |
| 2 | 2.560 | 2.555 | — | 2.488 |
| 5 | 2.122 | 2.122 | 2.122 | 2.086 |
| 6 | 2.066 | 2.069 | 2.070 | 2.036 |

The original 1 vs 2 mm gate fails despite stable local meshes. Larger
boxes are exploratory. At R=6 the 8,217 DOF boundary data give 1.955
MPa with 7 bricks per axis. The difference from 2.069 exceeds 0.1 MPa.
No absolute reference follows. At 0.1 mm the extended field on the
centerline gives 7.124 MPa. The corner approach is path dependent.

## Reproduction

Use the trial folders from the capability page. Use Python with NumPy,
SciPy and scikit-fem 12.0.2. The caller must check that the box is
inside the material and its roof is a single planar loaded region.
Point location checks transferred nodes only. This experiment handles
a single constant traction and a homogeneous material.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=scripts
d=build/trace/fine
for name in auto bounded7; do
  for q in 4 8; do
    python3 scripts/experiments/trace_load_check.py "$d" "$name" "$q"
  done
done
python3 scripts/experiments/trace_submodel.py "$d" bounded7 \
  --center -13 -13 50 --radii 0.5 1 2 --orders 3 5 7 --depths 0 0.1 \
  --probe -13.00000263 -13.00001594 49.99997 --probe -13 -13 49.9
python3 scripts/experiments/trace_submodel.py "$d" bounded7 \
  --center -13 -13 50 --radii 5 6 --orders 7 9 --depths 0 0.1
python3 -m unittest discover -s tests -p test_trace_submodel.py
```

Next require physical affine reproduction before derivative matching,
including the actual rational cubic maps, then repeat the traction
check and compare with an independent global discretization. No
threshold or owner decision change requested.

## Candidate approximation space

Use [GIFT, sections 3 and 5](https://arxiv.org/pdf/1706.06371)
as a guide to selecting a space that contains physical affine fields.
A failed interpolation check alone does not establish nonconvergence.
For a span X = P/W try each scalar numerator of degree max(2, geometry
degree) per direction over the original W. The affine numerator aW + BP
is then representable. A local nodal interpolation probe using samples
of W recovered the prescribed uniaxial stress at the reported point.
No stiffness was assembled in this probe.

Align domains and orientations before checking face traces. Elevate
degrees exactly for proportional denominators. Otherwise test the
cross-multiplied identity of numerators against opposite denominators.
Check the rank and approximation power of the resulting trace space.
Do not collapse trace coefficients by position. Preserve all physical
affine modes during reduction before supports, check singular admissibility
separately, then investigate selective derivative coupling. Compare
[Collin et al.](https://arxiv.org/abs/1509.07619) on locking and
[Takacs](https://arxiv.org/abs/2309.16243) on singular parameterizations.
Their constructions do not certify these 3D charts. Repeat the original
failed screen with the assembled field before drawing physical conclusions.
