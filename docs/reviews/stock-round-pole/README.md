# Capability | Exterior round, certified Q2

The [failed desktop study](../../blockers/2026-12-12-stock-round-pole.md)
has two spherical spans with a collapsed quadratic edge and separate
simple vertices on the collar. The original analysis stopped before
integration. The [certificate](../../capabilities/certified-native-rail-preparation.md)
distinguishes these two cases. Only the pole needs a constrained trace.

[Polar splines](https://www.sciencedirect.com/science/article/pii/S004578251631533X)
motivate combining functions at a collapse. [Duffy's transformation](https://doi.org/10.1137/0719090)
motivates the quadrature. The volume argument in the certificate is specific
to the admitted determinant bounds. No generalization from surface analysis
to arbitrary singular volumes is assumed.

## Diagnostic

On the original two spans, test x displacement f(u)(1-s)(1-t), with
unit Lamé constants. These are different basis probes, not solutions.
For f=u the longitudinal derivative is nonzero at the collapsed edge.
The independent transverse tangents near mid-edge give a nonzero cofactor
there. The radial integral therefore contains dr/r. Neither quadrature
repairs the infinite energy. For f=1 the longitudinal derivative vanishes.

| Order | Free Gauss | Free Duffy | Constant Gauss | Constant Duffy |
|---|---:|---:|---:|---:|
| 8 | 2.619318 | 3.181535 | 0.546403408 | 0.546401813 |
| 12 | 3.032452 | 3.605890 | 0.546401673 | 0.546401812 |
| 32 | 4.076000 | 4.657858 | 0.546401801 | 0.546401812 |

## Reproduction

Use the native feature from desktop revision 0da7af695d4d, not its STEP
export. The user document is not distributed. From the repository root:

```sh
dir=docs/reviews/stock-round-pole
python3 "$dir/trace.py" feature.json
cargo run --profile iter --example solve_polynomial_native -- feature.json "$dir/job.json" result.json --certified auto
cargo test --profile iter --lib -- mechanical_job::polynomial nurbs_body::views extracted_space::quadrature
```

With the same constrained space, h0, 187 cells and 5397 free components,
strain energy was 0.0018791034078290 N mm with tensor Gauss q8,
0.0018791029832195 with automatic q8 and 0.0018791029798134 with
automatic q16. At q16 the relative residual was 8.63e-13 and the
vertical reaction was +56.51593641841 N for -56.51593641841 N applied.
VTU export sampled away from singularities. These are regression checks,
not error bounds on the continuous solution.

The live SolidCraft plugin also requested the same load on revision
517deb4815c4 with an additional 0.1 mm passage round. The companion
completed field preparation with 248 cells, 7083 free components,
0.0018790897308614 N mm and relative residual 8.33e-13. Both exported
VTUs were read back with VTK and all point and cell fields were finite.
No FieldCraft graphical inspection was performed in this check.
