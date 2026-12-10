# FieldCraft h1 q16 Rust/G+Smo checkpoint

**Kind: Claim. h2 remains pending.**

The frozen h1 q16 comparison passed every gate in the committed protocol. The
comparison used the same `fieldcraft_x64_y64` Q2 C0 manifest, explicit mapper,
boundary identities, material and load in Rust and G+Smo/gsElasticity.

| Quantity | Rust | G+Smo | Relative difference / limit |
| --- | ---: | ---: | ---: |
| Scalar DOFs | 975 | 975 | exact |
| Vector DOFs | 2,925 | 2,925 | exact |
| Loaded area (mm²) | 320.0000000000012 | 320.0 | each within `1e-10` relative |
| Applied resultant x (N) | 1,999.9999999999916 | 2,000.0 | both within `1e-8` of audit and target |
| Strain energy (N·mm) | 149.14118735253948 | 149.14118735259706 | `3.861e-13`; limit `2e-8` |
| Canonical displacement coefficient relative L2 | — | — | `8.112e-13`; limit `2e-8` |
| Reduced residual | `8.484e-11` | `8.894e-11` | each below `1e-8` |
| Force balance relative error | `3.918e-11` | `3.857e-11` | each below `1e-6` |
| Moment balance relative error | `4.486e-12` | `7.079e-12` | each below `1e-8` |
| Work/energy relative error | `6.232e-14` | `3.716e-14` | each below `1e-8` |

G+Smo independently reconstructed the 80-patch, 164-interface analysis space;
all 1,476 scalar C0 trace pairs (4,428 component pairs) matched. The audited
boundary selection is 20 support sides and four loaded sides.

The post-run comparator reported **20/20 gates passed** with no failures. The
Rust solve output SHA-256 is
`31e834e1bfdcd4d8e0337b505ef108d6b28861ab9c38e4238fab569c015f647a`; the
G+Smo solve output SHA-256 is
`e890ae9f60ae1af52e7a21b2a04c115838d60d7403004d2db40dc15886ef38b5`; and the
comparison JSON SHA-256 is
`5917bf5f357bb70e8753c6b4b08fcb14926a2089af39ce04afd53f7bb6082cad`.
The 22.9 MB G+Smo JSON is also archived losslessly as
`h1-gismo-q16.json.gz` (archive SHA-256
`a758e7934128584e8bdfdfe698ba4d4900a7e74bab93fa3bbdb9139053529906`); its
decompressed SHA matches the solve output hash above. The raw JSON was kept
until the comparison completed and can be recreated with `gzip -cd`.

This is a fixed-space solver-agreement result at h1 and q16. It does not claim
continuum convergence or q16 quadrature convergence at h1. The frozen protocol
and pre-run executable/input pins are in the sibling files. h2 q16 must still
run and pass before the two-level claim is complete.
