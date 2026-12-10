# FieldCraft h2 q16 Rust/G+Smo checkpoint

**Kind: Claim. The frozen two-level comparison now has both levels.**

The h2 q16 comparison passed every gate in the committed protocol. Rust and
G+Smo/gsElasticity solved the same frozen FieldCraft C0 Q2 analysis space.

| Quantity | Rust | G+Smo | Relative difference / limit |
| --- | ---: | ---: | ---: |
| Scalar DOFs | 6,399 | 6,399 | exact |
| Vector DOFs | 19,197 | 19,197 | exact |
| Loaded area (mm²) | 320.0000000000014 | 320.0000000000003 | each within `1e-10` relative |
| Applied resultant x (N) | 1,999.9999999999875 | 2,000.0000000000018 | both within `1e-8` of audit and target |
| Strain energy (N·mm) | 151.5042774965778 | 151.5042774961427 | `2.872e-12`; limit `2e-8` |
| Canonical displacement coefficient relative L2 | — | — | `3.389e-12`; limit `2e-8` |
| Reduced residual | `8.854e-11` | `9.713e-11` | each below `1e-8` |
| Force balance relative error | `2.682e-11` | `2.786e-11` | each below `1e-6` |
| Moment balance relative error | `1.478e-11` | `1.700e-11` | each below `1e-8` |
| Work/energy relative error | `1.386e-13` | `1.848e-13` | each below `1e-8` |

G+Smo reconstructed the 640-patch, 1,616-interface analysis space; all
14,544 scalar C0 trace pairs (43,632 component pairs) matched. The audited
boundary selection is 80 support sides and 16 loaded sides. Its iterative
solver converged in 640 iterations; the acceptance gate is the independently
recomputed residual, not the iteration count.

The post-run comparator reported **20/20 gates passed** with no failures. The
Rust solve output SHA-256 is
`87fe7fbfceb9ad0e14f38675d7d90e67b1ca2ffca42f229c960eea9458598846`; the
G+Smo solve output SHA-256 is
`39bcf85777851b8be42a8508962415195558333456b2bcebf00f245061abc471`; and the
comparison JSON SHA-256 is
`155c6f95a4d5383d1a55e51f42306bd9f4548a990d1640010d8be636fb5dd85d`.
The 189.7 MB G+Smo output is archived losslessly as
`h2-gismo-q16.json.gz` (archive SHA-256
`0cb299580732ce7dfabeaf42c3b6bba49ac930277dfb6f2525898ec16eb67d6f`). Its
decompressed SHA was checked against the solve output hash. The raw JSON was
kept until the comparison completed; it can be recreated with `gzip -cd`.

This establishes solver agreement on the frozen h2 space at q16. It does not
claim q16 quadrature convergence at h2 or continuum convergence. See the
parent report for the combined h1/h2 result and scope.
