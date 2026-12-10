# FieldCraft h0 Rust/G+Smo r2 comparison-only recovery 03

**Kind: Claim. Comparison-only re-evaluation; no mechanics are rerun.**

## Purpose and frozen change

Recovery 02 remains unchanged and its output is preserved at
`docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-validated.json`
(SHA-256
`aee9b7fe2b311b48e731a32f923eee0b6d32a7fcc2567cdd0e7484d3f3dbc30c`). It
refused before evaluating numerical gates with `KeyError('rust_assembly')`.
The shared comparator reported metrics only for solved runs, while the
assembly-only Rust result has no displacement and therefore no solved-run
metrics. The FieldCraft moment audit nevertheless tried to read such metrics.

The checker now reconstructs the assembly-only Rust applied moment directly
from its canonical nodal force and the frozen rational control coordinates.
Solved-run moments continue to use their evaluated displacement-run records.
A synthetic positive/negative test verifies that the assembly moment passes
when correct and fails when perturbed. The focused comparator suite passes
13/13 tests.

This changes only how an already-reported load moment is independently checked.
It does not change inputs, solver outputs, mechanics, geometry, analysis
spaces, quadrature, or any acceptance threshold. The prior r1/r2 protocols,
the failed attempts, and all solver artifacts remain immutable.

## Frozen pins

- Original r2 protocol: `0918eb7f942225d2d4ffeb2bf784f5c6d7a497cc4d8e55a9ae4bd701e2a98ccb`
- r2 G+Smo retry protocol: `f25af027178306106d8d7428ba0d1a70358c58117c77443be05237ef916c32ae`
- comparison recovery 02: `1d92286c013b9a2a48523494c416250bdf7013e8caae5d6ee60dd20a7413203d`
- recovery 02 refused report: `aee9b7fe2b311b48e731a32f923eee0b6d32a7fcc2567cdd0e7484d3f3dbc30c`
- r2 retry input manifest: `b4e791ac6de0028214ef0423eec48ef96312c02dd55a3fc43d8ee8f102d7eaf1`
- model manifest: `44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36`
- model index: `79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7`
- boundary load audit: `de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524`
- comparator helper `compare_h0_pilot.py`: `ca172475be01ed1914f2ca2745e508c540381a0049c4991cd5325f3b29c9b7c7`
- r2 comparison adapter `compare_h0_r2.py`: `3e19321a62366cba3d959b88cc5b712c475ba0bf267fc07ebe6d513468e6c7cc`
- G+Smo solver binary: `b85febd8a6202100133fba67936d4f4e5ab2b9d9ba1e9c62b254a455b383cc04`
- SciPy q16: `b8e1168dc9a8be4c29485a0837e5e09695740b0b1b445a126bc1989e8db0b0e2`
- SciPy q32: `4e0e2e59baef5fbe7d908754cc9d68d79e2b169b6ebd7a66c90434b0699786b3`
- Rust q16 K/F: `cbf27d2627565e88560715951df79722b570007aac12678828d9f56e0b912309`
- Rust q16 solve: `50b7784f25c4c8b3bb1f9c1d5c0b1bec6487c5f1d20b53456e2db4b39dd206a5`
- G+Smo q16 solve: `6f8d64727a1f4ae5a26bdad1eeee4d0180e0430b409cd8daf4fc6ab234605e37`
- Rust q32 K/F: `9500343c6e6cbd00f903d15c7eb8153e5e036a4b5d22882d160631475c5b9125`
- Rust q32 solve: `28617721609347f71165a1176a5284be5fed56e89992ea0162d0b8cf6edc20c0`
- G+Smo q32 solve: `3234ddd9e6c539204aae25becf993a09287c1918a0caf8c9a77db9c62535aac1`

The existing frozen comparison thresholds remain unchanged. The output path
for this recovery is new and write-once:
`docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-final.json`.

## Comparison command

Commit this protocol and the pinned comparator change before executing the
command. Set `--protocol-sha256` to the SHA-256 of this committed file. This
command reads existing records and launches no Rust, SciPy, or G+Smo solver.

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
  --output docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-final.json
```

Any refusal or failed numerical gate remains part of the record. No threshold
change or solver rerun is authorized by this recovery.
