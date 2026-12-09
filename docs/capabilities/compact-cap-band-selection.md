# Deterministic selection of a compact cap-field band

Kind: Capability (opt-in library wrapper).

## Admitted class

This wrapper accepts exactly the input class of
`section_patches::edit_cap_compact`: a valid native body, one supported cap
contour selection, and a fillet or chamfer already admitted by that editor.
It does not widen the supported contour, support-parent, operation, or
regularity class. Input geometry and measurements are exact on the quantized
rational data.

## Selection policy

`edit_cap_compact_auto` tries a finite, fixed set of normalized parameter
bands in ascending order:

```text
1/16, 1/8, 1/4, 3/8
```

These are dimensionless candidate parameters, not geometric tolerances. The
first candidate for which the existing `edit_cap_compact` construction,
interface checks, and exact 3D certificates all succeed is returned. Every
smaller candidate is actually tried; the policy makes no assumption that
success is monotone with band width. The search is bounded by four calls.
The result reports the selected band and each attempted band with its exact
refusal code, including the accepted candidate.

Only failures tied to candidate refinement, candidate coefficient storage,
candidate parent validation/extraction, or that candidate's Jacobian proof
advance to the next band. Other failures, including invalid selection,
unsupported contour/support geometry, treatment-size limits, or operation
interaction, stop immediately and retain their original code. Exhausting the
candidate set returns an explicit search-exhausted error plus all per-band
reasons. A refusal leaves the borrowed input unchanged.

The wrapper does not replace `edit_cap`, alter `edit_cap_compact`'s explicit
band argument, change editor or plugin defaults, add history fields, or
persist a selected band. It is an opt-in library utility only.

## Geometric contract

Each accepted candidate is the output of the existing compact-support cap
editor. Its band knots are inserted exactly. Hat blending makes the edit
field vanish outside the selected bands, and tests compare the edited and
original rational maps exactly on every Bézier cell in the reported outside
region. The physical treated boundary is compared with the qualified global
editor, and the edited body retains the existing exact interface and 3D
Jacobian checks. The map-regularity status is inherited from that editor,
including only its declared parameter-boundary singularities. Analysis
admissibility remains unqualified.

No additional tolerance or approximation is introduced by selection.

## Refusals

- Any non-candidate input/editor refusal is returned immediately with its
  original code.
- Candidate-specific failures are recorded and the next fixed band is tried.
- If no candidate succeeds, the wrapper returns
  `native_cap_compact_band_candidates_exhausted` with the full ordered
  attempt list; it never falls back to the global edit.

## Qualification

The focused witness selects the smallest certified band and checks
determinism, exact outside-band map identity, equality of physical boundaries
with the global editor, and an atomic near-miss refusal. A seeded 50-case
invariance test varies exact quarter-turn pose, translation, and uniform scale
with the operation size scaled correspondingly; it checks that the selected
band remains invariant, all outputs pass structural audits, every
outside-band map remains exactly the original extrusion, and parents outside
the edit support remain exactly unchanged. These tests are in
`tests/s43_compact_field.rs`.

On the original isolated `luna/s43-band-selector` worktree, the focused
witness passed:

```bash
CARGO_TARGET_DIR=/tmp/sct-cargo-s43-band-selector rtk cargo test \
  --profile iter --locked --offline --test s43_compact_field \
  compact_band_selector_returns_smallest_certified_candidate -- --exact --nocapture
```

Result: **1 passed**, cargo runtime **6.32 s**, warmed command wall time
**6.47 s** (`real 6.47`, `user 6.34`, `sys 0.04`). The full seeded T3
invariance generator also passed:

```bash
CARGO_TARGET_DIR=/tmp/sct-cargo-s43-band-selector rtk cargo test \
  --profile iter --locked --offline --test s43_compact_field \
  compact_band_selector_is_invariant_on_fifty_seeded_poses -- --exact \
  --ignored --nocapture
```

Result: **1 passed** (50/50 generated poses), cargo runtime **165.95 s**,
wall time **166.09 s** (`real 166.09`, `user 165.89`, `sys 0.05`). Every case
selected `1/8` after the `1/16` candidate was rejected with
`native_cap_cell_folds`. Mechanical admissibility is not claimed.

Revalidation after rebasing the capability onto S4.4 `main` (`89c1078`),
source commit `0223ce1`:

```bash
CARGO_TARGET_DIR=/tmp/sct-s43-integrate-target rtk cargo test --profile iter --locked --offline --test s43_compact_field
CARGO_TARGET_DIR=/tmp/sct-s43-integrate-target rtk cargo test --profile iter --locked --offline --test s43_compact_field compact_band_selector_is_invariant_on_fifty_seeded_poses -- --exact --ignored --nocapture
```

The complete test file passed: **3 passed, 5 ignored**, cargo test runtime
**74.04 s**. The explicitly run T3 generator passed **50/50** cases in
**200.91 s**; every case selected `1/8` after `1/16` was rejected by an exact
fold witness. `cargo fmt --all -- --check` and `git diff --check` also passed
on that source tree. Mechanical admissibility is not claimed.
