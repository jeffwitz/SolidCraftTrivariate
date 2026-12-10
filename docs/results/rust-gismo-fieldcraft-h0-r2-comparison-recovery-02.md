# FieldCraft h0 Rust/G+Smo r2 comparison-only recovery 02

**Kind: Claim. Comparison-only re-evaluation; no mechanics are rerun.**

## Reason for this checker correction

The original r1/r2 protocols, all solver outputs, the G+Smo retry protocol,
and the first comparison-only recovery remain unchanged. The prior
comparison-only run is preserved at
`docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-corrected.json`
(SHA-256
`ce171c3cb4e9411f2e5665903b0875b0e594ceb214cd1359aade22f303d18e48`). It
refused before evaluating numerical gates because the checker expected
`canonical_reduced_force` to contain only 423 free entries.

The G+Smo driver serializes this vector in the 513-entry canonical ordering:
it initializes all entries to zero, then places the 423 reduced entries at
their canonical free-DOF IDs. The actual q16 and q32 records both have 513
entries, exact zeros on all 90 fixed IDs, and exact agreement with the full
load vector on the 423 free IDs. The comparator now verifies those three
properties explicitly. It still checks the driver-reported free-force
difference and all independent matrix, residual, reaction and equilibrium
conditions.

The checker tests pass 12/12. The two comparison implementation corrections
are limited to interpreting the existing serialized contracts:

- Rust `support_reaction_n` is its 3-component global resultant, checked
  against the sum of fixed-DOF `K*u-F` residuals.
- G+Smo `canonical_reduced_force` is a full 513-entry canonical vector, with
  zero entries at fixed DOFs and the unconstrained force at free DOFs.

No input, solver result, geometry, physical quantity or threshold is changed.
The resultant comparison remains scoped to this conforming h0 system and is
not asserted for multipoint constraints or hanging interfaces.

## Frozen observation set and pins

The already observed solver outputs are read only; this procedure launches no
solver. The corrected report is written to the previously unused path
`docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-validated.json`.

Original r2 protocol SHA-256: 0918eb7f942225d2d4ffeb2bf784f5c6d7a497cc4d8e55a9ae4bd701e2a98ccb
G+Smo retry protocol SHA-256: f25af027178306106d8d7428ba0d1a70358c58117c77443be05237ef916c32ae
Prior comparison-only protocol SHA-256: 9d99ff31ffffbbc96794180791178a9579dc001fc5092f9c9ee61498408ae5aa
Retry input manifest SHA-256: b4e791ac6de0028214ef0423eec48ef96312c02dd55a3fc43d8ee8f102d7eaf1
Comparison helper SHA-256: fcb41d5e4e753f90462353cbf8cfda541a295f595d44e027954c76eac10bd0d8
R2 comparison adapter SHA-256: 3e19321a62366cba3d959b88cc5b712c475ba0bf267fc07ebe6d513468e6c7cc
G+Smo binary SHA-256: b85febd8a6202100133fba67936d4f4e5ab2b9d9ba1e9c62b254a455b383cc04
Rust q16 K/F SHA-256: cbf27d2627565e88560715951df79722b570007aac12678828d9f56e0b912309
Rust q16 solve SHA-256: 50b7784f25c4c8b3bb1f9c1d5c0b1bec6487c5f1d20b53456e2db4b39dd206a5
G+Smo q16 solve SHA-256: 6f8d64727a1f4ae5a26bdad1eeee4d0180e0430b409cd8daf4fc6ab234605e37
Rust q32 K/F SHA-256: 9500343c6e6cbd00f903d15c7eb8153e5e036a4b5d22882d160631475c5b9125
Rust q32 solve SHA-256: 28617721609347f71165a1176a5284be5fed56e89992ea0162d0b8cf6edc20c0
G+Smo q32 solve SHA-256: 3234ddd9e6c539204aae25becf993a09287c1918a0caf8c9a77db9c62535aac1

The comparator continues to use the exact frozen q16/q32 SciPy references,
NURBS bundles, analysis maps, source/audit files and all numerical gates from
the original r2 protocol. In particular, stiffness, force, displacement,
energy, independent residual, work-energy, force/moment balance, symmetry,
loaded area and resultant thresholds are unchanged.

## Comparison command

After this record and all referenced solver outputs are committed, run only
the comparator below. Pin `--protocol-sha256` to the SHA-256 of this committed
file. Do not rerun or overwrite any solver result.

```sh
env OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B scripts/benchmarking/gismo_fieldcraft/compare_h0_r2.py \
  --manifest tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json \
  --index tests/references/gismo_elasticity/manifests/index.json \
  --boundary-load-audit tests/references/gismo_elasticity/boundary_load_audit.json \
  --r2-input-manifest tests/references/gismo_elasticity/fieldcraft_h0_r2_retry_inputs.json \
  --input-manifest-sha256 b4e791ac6de0028214ef0423eec48ef96312c02dd55a3fc43d8ee8f102d7eaf1 \
  --protocol-sha256 <SHA-256 of this committed file> \
  --scipy-q16 docs/results/rust-gismo-fieldcraft-h0-pilot/q16/scipy.json \
  --scipy-q32 docs/results/rust-gismo-fieldcraft-h0-pilot/q32/scipy.json \
  --rust-assembly-q16 docs/results/rust-gismo-fieldcraft-h0-r2/q16/rust-kf.json \
  --rust-solve-q16 docs/results/rust-gismo-fieldcraft-h0-r2/q16/rust-solve.json \
  --gismo-q16 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q16/gismo.json \
  --rust-assembly-q32 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/rust-kf.json \
  --rust-solve-q32 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/rust-solve.json \
  --gismo-q32 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/gismo.json \
  --output docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-validated.json
```

The h0 numerical comparison qualifies only if every frozen gate passes. Any
failed gate must be retained as a failure; this procedure does not authorize
changing thresholds or solver observations.
