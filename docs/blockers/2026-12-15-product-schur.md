# Protected products after mixed Schur reduction

Engineering counterexample following [physical products](2026-12-15-physical-products.md).
Use revision 254ace0c and the same crossed inputs. Run
`python scripts/experiments/affine_space.py build/jet 12 --smooth --rails --mixed --protect --schur --balance 1`
and repeat at 8 with one OpenBLAS thread. Check the original projected
system before serialization. All 18 extra displacement directions remain
(33,942 free displacement unknowns and 2,877 auxiliaries).

| Rule | Relative force residual | Auxiliary residual | Energy N mm | Local traction defect MPa | Largest sampled von Mises jump MPa |
|---|---:|---:|---:|---:|---:|
| q8 | 6.97e-9 | 1.28e-10 | 1.69780721 | 0.19229 | 3.218 |
| q12 | 9.06e-9 | 3.62e-11 | 1.69780999 | 0.19253 | 3.213 |

Both pass the algebraic gate of 1e-8. Refinement and accumulation also
changed, so the improvement cannot be attributed to whitening alone.
The local 0.1 MPa gate still fails. At q12 the face and 0.1 mm interior
von Mises samples are 1.819 and 1.750 MPa. The radius 2 mm order 7
conditional brick submodel gives 2.063 and 2.032 MPa. Its boundary data
depend on the computed displacement.

The 5 by 5 interface check finds the largest jump inside a single parent.
The same face gives 5.000 MPa on a 16 by 16 grid. These are sample
maxima near a singular rail. Twelve independent trace equations were
discarded because each used seven coefficients. Check a degree-derived
width for aligned transverse derivatives. Keep this offline. No owner
decision requested.
