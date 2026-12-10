# FieldCraft h3 q16 Rust result checkpoint

**Kind: Claim. The Rust solve succeeded; the two-engine h3 claim is still open.**

This is the first actual `solve-job` invocation under the frozen h3 protocol
and the pre-run pins. The h3 q16 job, source model, executable and run command
are identified in [`run-pins.md`](run-pins.md). The G+Smo solve has not yet
run, so this result alone is not cross-solver evidence.

## Invocation

- Candidate revision containing the pre-run pins: `ba5ea390431ba51bcd5a28690778ffb78febbf36`.
- Rust source revision: `23428ea6643b97ae2066446927c3e967866326ac`.
- Rust executable SHA-256: `2a5f1f6c9dbf51699fd2cdcc8c958e133a930de29d7db6223d74baf2181ef2d2`.
- Command: the pinned Rust q16 command in `run-pins.md`.
- Exit status: 0; result status: `solved`.
- Elapsed time: 176.77 s; user CPU 174.80 s; system CPU 1.43 s.
- Maximum RSS: 622,840 KB; no swap used by this process.
- Result JSON: `h3-rust-q16.json`, 15.6 MiB, SHA-256
  `ccadd47c7a99e19e539c31ebfcc1aba6f3b0b097de0b0e4365540eaeb4c95ebb`.
- Complete stdout/time log: `h3-rust-q16.stdout.log`, SHA-256
  `4a6db006bbf2adf5683dd79a4dae526e5e4b8f9f46a19159e7c697f7faf0afac`.

## Observed result

| Observable | Rust h3 q16 |
| --- | ---: |
| Scalar DOFs | 45,951 |
| CG iterations | 1,256 |
| Relative residual | `7.839662222903496e-11` |
| Strain energy | `151.87884083322245 N·mm` |
| External work | `303.757681667292 N·mm` |
| Relative work/energy error | `2.7886722838225196e-12` |
| Relative force balance | `6.222323056576978e-11` |
| Relative moment balance | `3.3862017783419354e-11` |
| Applied resultant | `[2000.0000000000382, 0, 0] N` |
| Applied moment | `[0, 40000, -99999.99999999865] N·mm` |
| Support reaction | `[-2000.0000001236644, -1.0183142995501271e-8, -9.98876653612868e-9] N` |
| Volume | `32144.778925399485 mm³` |
| Loaded area | `319.9999999999822 mm²` |

The energy agrees to the printed precision with the historical h3 diagnostic
`151.87884083322245 N·mm`; that historical result was not used as an input or
acceptance gate. The solver result is consistent with the frozen Rust-side
residual, work, load, force and moment limits. Cross-engine agreement,
canonical displacement agreement, and the final all-gates comparator remain
pending the independently executed G+Smo result.
