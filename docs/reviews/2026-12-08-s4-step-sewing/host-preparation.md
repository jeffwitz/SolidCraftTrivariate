# S4 SolidCraft host acceptance preparation

Date: 2026-12-08. Preparation only, based on `54e660e656bad832c44968b9fc9a3f2742855281`.

## Baseline result

Command:

```sh
cargo test --profile iter --locked --offline --test s4_cut_fallback \
  rebuilt_hole_chamfer_exports_a_closed_split_edge_step \
  -- --exact --ignored --nocapture
```

The test passed the assertion that the circle at `(3, 3)`, radius `1 mm`, is reported as `EditEngine::SectionRebuild`. It exported the rebuilt cut before the chamfer, applied the `0.25 mm` chamfer, then failed at the final export with `nonmanifold split boundary edge`. This confirms that the D10 expected engine remains correct after the nonstar ring planner reached `main`.

The command took about 6 minutes 19 seconds including first compilation; the test body took 5.70 seconds.

## Runtime and pinned build tool

- `solidcraft-cli 0.52.0` is installed.
- `wasm-tools 1.262.0` was downloaded from the versioned URL in `.github/workflows/solidcraft-trivariate-plugin.yml` and verified against its SHA-256 `655b8df67d54c3ef9b52fc237c4e94bbfbb5f5f43825245cb0940a7002a9ed65`.
- Local executable: `/tmp/sct-step-tools/wasm-tools-1.262.0-x86_64-linux/wasm-tools`.
- No GUI test was run and the live owner instance was not touched.

## Prepared runner

Run `scripts/headless_plugin/s4_step_acceptance.sh` with a new empty workspace and the verified wasm-tools path. It builds the release kernel CLI and plugin from the checked-out revision, creates an empty `.sc` container from the checked-in SolidCraft fixture, then invokes `s4_d10.py` with isolated settings and plugin data folders.

The runner records source revision, runtime versions and SHA-256 digests for every workspace artifact in `receipt.json`. It has an external wall limit per SolidCraft CLI process. On timeout it terminates the complete child process group. The test-specific plugin limits are not overridden. Each saved document is reopened by a subsequent CLI process, audited, and its companion sidecar is snapshotted. The replacement stage also measures before undo, after undo and after redo.

Local preparation checks passed: shell syntax, Python compilation, blank-document load with `solidcraft-cli eval`, timeout handling with a spawned child process, and `git diff --check`.

## Reception status

The final headless and dedicated-profile GUI checks passed on the split-edge exporter fix. See [host acceptance](host-acceptance.md) for source and artifact hashes, native audits, the STEP round-trip and the visual receipt. The GUI window showed the saved final document with the trivariate plugin loaded; the report records the visible face-orientation-repair warning.
