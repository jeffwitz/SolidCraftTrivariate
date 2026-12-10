# Native compact pocket with opening fillet

The [native feature](../compact-pocket-fillet-rails/native-feature.json) describes a
10 × 10 × 8 mm stock, a centered circular pocket of radius 2 mm and depth
2.5 mm, and a 0.125 mm opening fillet. Its original five parents carry
the design geometry. Its eight native parent interfaces induce 16 shared
cell sides; eight further connections are internal to the four annular
parents. The 13 temporary Bezier cells have 30 exterior sides.

## Geometry, field and integrability

On every Bezier span the script forms the homogeneous polynomial determinant
P = det(H_u,H_v,H_w,H) in exact integer polynomial arithmetic. Because W is
positive, det DX = P/W⁴ in normalized cell coordinates. The entire Bernstein
net of each P is nonnegative. For each of the 27 open strata of the reference
cube (interior, faces, edges and vertices), nonnegative coefficients and
strict positivity of the active Bernstein basis determine whether P is
strictly positive or identically zero on that stratum. At each zero rail
the coefficients in the first interior Bernstein layers in **both**
transverse directions are strictly positive. This establishes uniform
positive inward slopes, and rank two since the determinant derivative of
a matrix of rank at most one would vanish.

Eight annular spans are strictly regular. The four top annular spans each
have one simple contact rail. The central disk span has four simple corner
rails. These are all the zero strata including their endpoints, as recorded
for each native cell in the archived result. For each rail, in inward
coordinates s,t, the determinant is comparable to s+t; the adjugate and
all parametric derivatives of all 27 polynomial Q2 shape functions are
bounded. The absolute stiffness density of every component pair is bounded
by C/(s+t), integrable in the transverse square. Continuity of finite
traces gives an H¹ field over the connected solid. Equivalently, excising
a tube of radius ε around a rail in weak integration by parts introduces
a term tending to zero since the displacement is bounded and the affected
surface area is O(ε).

Trace identity over native interfaces is checked by exact degree elevation,
orientation and homogeneous comparison on the common cell side. Shared Q2
coefficients follow the same normalized coordinates. The independent
`check_topology.py` instead proves equality of the rational maps on a grid
unisolvent for the homogeneous cross-products, then independently counts
171 scalar coefficients and 438 free vector coefficients. Four floor
interfaces match geometry degree pairs (4,3)/(2,1). The field remains
polynomial Q2 in each normalized span; physical affine reproduction is
not presumed.

## Actual solve

The SciPy assembler from the sharp-pocket study receives separate geometry
and field evaluations, using a local transverse Duffy rule on all eight
singular rails. Other cells use tensor Gauss quadrature. The bottom is
clamped. The top cap carries (0.35, −0.6, 2.4) MPa for E=74500 MPa and
ν=0.27. No epsilon regularization or removal of integration cells is used.

| Rule | Energy (N·mm) | Relative free residual | Relative force imbalance |
|---|---:|---:|---:|
| Tensor q8 | 0.03451310186377 | 2.56e−14 | 1.08e−14 |
| Duffy q8 | 0.03451224758980 | 2.42e−14 | 5.73e−15 |
| Duffy q12 | 0.03451224779763 | 1.96e−14 | 1.11e−14 |
| Duffy q16, extra integration check | 0.03451224779958 | 2.45e−14 | 1.90e-14 |

The frozen q8→q12 relative compliance change is 6.02e−9. At q16 the
loaded area is 85.8137456736338 mm², compared with 100 − π(2+1/8)² =
85.8137456736336 mm². The result qualifies only this witness with this
field and job. The original Rust, MFEM and G+Smo generic solver admission
remains independent. The earlier sharp-pocket calculation used a rational
field; its energy cannot isolate the effect of the fillet alone.

## Reproduce

From the repository root, with Python, SciPy, NumPy and SymPy:

```sh
f=docs/reviews/compact-pocket-fillet-rails/native-feature.json
j=docs/reviews/compact-pocket-singular/history-job.json
d="$HOME/solidcraft-artifacts/fillet-reproduction"
p=scripts/experiments/compact_fillet
python3 docs/reviews/compact-pocket-fillet-mechanics/check_topology.py "$f"
python3 "$p/test_fillet.py"
for q in 8 12 16; do
  OPENBLAS_NUM_THREADS=1 python3 "$p/solve_fillet.py" "$f" "$j" "$d/duffy$q" --order "$q"
done
OPENBLAS_NUM_THREADS=1 python3 "$p/solve_fillet.py" "$f" "$j" "$d/tensor8" --order 8 --rule tensor
python3 "$p/fields.py" "$f" "$j" "$d/duffy12/fields.npz" "$d/fillet.vtu"
```

The VTK Python package is needed only for the last command. ParaView receives
nodal displacements from the true field and cell-center strains and stresses.
Separate visualization cells retain possible stress jumps. [Protocol](protocol.md)
and [inputs, receipts, coefficients and ParaView file](reception.zip).
