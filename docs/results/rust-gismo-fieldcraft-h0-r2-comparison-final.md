# FieldCraft h0 Rust/G+Smo comparison — final result

**Kind: Claim.** This report records a frozen comparison-only evaluation; no
solver was invoked during the final comparison.

## Result

The x64_y64 FieldCraft bracket at h0 passed all **104 of 104** frozen numerical
gates for q16 and q32. The comparison used one geometry, one C0 Q2 analysis
space, the same boundary definitions and independent Rust and G+Smo assembly
and solves, with the frozen SciPy reference as an additional oracle.

| Quantity | q16 | q32 |
| --- | ---: | ---: |
| Rust strain energy (N·mm) | 135.44475139018587 | 135.44475139162842 |
| G+Smo strain energy (N·mm) | 135.44475139036444 | 135.44475139144197 |
| SciPy reference energy (N·mm) | 135.44475139015742 | 135.44475139162424 |
| Rust/G+Smo stiffness relative Frobenius defect | 2.0191e-15 | 6.4222e-15 |
| Rust/G+Smo load-vector relative defect | 4.3267e-16 | 1.2846e-15 |
| Rust/G+Smo displacement-coefficient relative defect | 1.4650e-12 | 1.5464e-12 |

At q16, the Rust/G+Smo relative energy difference was `1.3184e-12`, against
the frozen limit `2e-8`. The q16-to-q32 relative energy changes were
`1.0651e-11` for Rust and `7.9554e-12` for G+Smo. The independent physical
displacement L2 defects against SciPy were `2.7926e-13` for Rust q16 and
`1.6424e-12` for G+Smo q16. All reported residual, force-balance,
moment-balance, symmetry, work-energy, loaded-area and resultant checks also
passed their unchanged limits.

The mapped system has 10 patches, 11 explicitly mapped C0 interfaces, 171
scalar and 513 vector DOFs, five supported faces and one loaded face. The
loaded area is 320 mm² and the applied resultant is `[2000, 0, 0] N`. This
result qualifies this h0 geometry and analysis space; it does not qualify
partial-interface mechanical coupling, other FieldCraft geometries, h1/h2,
or the compact singular pocket maps.

## Frozen protocol and artifacts

- Comparison recovery protocol: `rust-gismo-fieldcraft-h0-r2-comparison-recovery-03.md`
- Protocol SHA-256: `8b560bee4218d3c6a2519baaa422b70c8073806d633519445db46edb73a71152`
- Final machine-readable report:
  `rust-gismo-fieldcraft-h0-r2-retry/comparison-final.json`
- JSON SHA-256: `402bd075fa64367d899d2de345c42c48376403cfe6090ce018339c8e9d9ed117`
- Candidate revision containing the frozen protocol and checker fix:
  `ec6d1c59235cf037f44b5ad2cf1826e9095c686e`
- The checker suite passed 13/13 tests before the frozen comparison.
- The comparison-only process took 3 min 33 s on one CPU thread. This is
  execution bookkeeping, not a solver performance claim.

The first r1 stop, the selector correction, the G+Smo quadrature-option type
correction, and the earlier comparison refusals remain separately recorded.
Recovery 03 corrected only the checker’s handling of the assembly-only Rust
load moment: it reconstructs the value from canonical nodal forces and frozen
coordinates. No input, solver result, geometry, analysis space, quadrature or
acceptance limit was changed to obtain this result.

## Reproduction

Run the comparison-only command from the recovery 03 protocol. It reads the
hash-pinned q16/q32 SciPy, Rust and G+Smo outputs and writes the frozen final
JSON report; it does not launch a mechanics solver.
