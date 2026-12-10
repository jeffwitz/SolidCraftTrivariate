# FieldCraft h0 Rust/G+Smo pilot — stopped run

**Type:** Claim; frozen pilot execution record  
**Date:** 2026-12-10  
**Result:** stopped at the first Rust `solve-job` refusal; no cross-solver comparison is claimed.

## Frozen scope

- Protocol: `17cb84e39a15d44f8fa58e248790ad2de18fdeba`.
- Frozen production input revision: `8f9639ebc8ab888918dc3722b052476c25911287`.
- Pilot sequence SHA-256: `f9d89b14589b066e0f74d2142a870811ad8c8e068922859641d5078091023d3b`.
- Authorization record SHA-256: `a788e2a91724e7d9c2f9e52b97c923868d65464a6df2c7e431afe14567a8da5e`.
- Environment capture SHA-256: `14ca2890b0f2fbd0166d27a5a14ee5a9631cdce927bcd4b24fc70afb9d1d1986`.
- Scope was x64_y64, h0, q16 comparison and q32 quadrature check only; no timing or corpus claim.

The authorization pinned 32 input files, three executables, both six-file bundles, and all eight q16/q32 command vectors. Before execution, the committed-input check, authorization check, bundle hashes, environment check, and solve-free G+Smo validator passed. The Python harness suite passed 78/78 tests. The C++ validator test also passed, including refusal of an argv vector outside the committed command pins; that negative test invoked no mechanics.

## Execution record

| Step | Outcome | Evidence |
|---|---|---|
| SciPy h0 q16 | Solve completed, 513 vector DOFs, strain energy 135.44475139015742 N·mm | [result](q16/scipy.json), SHA-256 `b8e1168dc9a8be4c29485a0837e5e09695740b0b1b445a126bc1989e8db0b0e2` |
| SciPy h0 q32 | Solve completed, 513 vector DOFs, strain energy 135.44475139162424 N·mm | [result](q32/scipy.json), SHA-256 `4e0e2e59baef5fbe7d908754cc9d68d79e2b169b6ebd7a66c90434b0699786b3` |
| Rust h0 q16 | K/F assembly completed; subsequent `solve-job` refused with `empty mechanical face selection` | [run log](q16/rust-run.log), SHA-256 `0d70cb52fe0c6f9d219b7aa2d93c5a030de3d67155356a3d37ad87eb600340d9` |
| Rust h0 q32 | Not run | Stopped by the frozen sequence rule |
| G+Smo h0 q16/q32 | Not run | Stopped by the frozen sequence rule |
| Cross-solver comparator | Not run | Required Rust and G+Smo outputs/receipts are absent |

The two SciPy outputs are reference observations only. They were not accepted against the frozen comparison gates because the ordered pilot stopped before all engines completed. No conclusion is made about Rust/G+Smo agreement or the pilot's quantitative acceptance criteria.

## Diagnosed refusal

The frozen mechanical job selects supports and loads with `feature: "outer/outline"`. The x64_y64 source model exposes the corresponding exterior faces under `feature: "outer/profile"` (20 such design faces, and zero `outer/outline` faces). The selection code uses exact feature-string matching, so both selections are empty before the plane tests.

The frozen parent protocol explicitly requires replacing the old `outer/outline` tag with the current source tag `outer/profile`. The Rust pilot runner's `_job_bytes_at_order` currently changes only the quadrature `order`, leaving the stale feature strings unchanged. This is a runner/job-preparation defect, not evidence that the source body lacks the design-face provenance.

## Stop and next action

The frozen sequence states that any failed, indeterminate, missing, or nonconverged gate stops this pilot. Therefore this run is preserved as failed; no selector, threshold, or input was changed, and no further mechanical run was started.

The next engineering change is a tested, deterministic job-preparation step that applies the already specified feature-tag mapping while changing only the explicitly allowed fields. Any new execution must have its exact protocol, source hashes, environment, authorization, and command vectors frozen before measurement. This report and the original failed run remain intact; this result must not be relabeled as a successful pilot.
