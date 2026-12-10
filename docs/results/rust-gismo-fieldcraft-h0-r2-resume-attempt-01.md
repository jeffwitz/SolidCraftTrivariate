# FieldCraft h0 Rust/G+Smo r2 resume attempt 01

**Kind: Claim. Failed execution record; no cross-solver result is claimed.**

## Frozen sequence

This attempt followed the unchanged r2 protocol and its committed continuation
[`rust-gismo-fieldcraft-h0-r2-resume.md`](rust-gismo-fieldcraft-h0-r2-resume.md),
whose SHA-256 is
`0ea4b9567b8e9e1030a444f9f100da77195b9b69502209f889034ce35612fbb2`. The
input manifest SHA-256 is
`17c40a6205250a1815aa6323616e99afd60fa4e0a43328d06e4c5611add08bee`; the
runner is pinned at
`7c8b241207aafb3f98ca0f1a4bd58eedd863296544574cb4b86f48587250edc2`.
No input, solver, threshold, or geometry was changed during this attempt.

## Observed stages

| Stage | Result |
|---|---|
| Reused Rust h0 q16 K/F assembly | Verified against the committed SHA and metadata; not rerun |
| Rust `solve-job`, h0 q16 | Completed: 206 iterations, relative residual `7.538789819988163e-11`, energy `135.44475139018235 N·mm` |
| G+Smo mechanics, h0 q16 | Driver exited 1 before assembly; no G+Smo result JSON was written |
| Rust/G+Smo h0 q32 | Not run |
| Cross-solver comparison | Not run |

The G+Smo stderr reports:

```text
Ensure `it!=m_ints.end()` Invalid request (setInt): quA is not a int; it is a real (value:1).
/tmp/gismo-s51-pinned/src/gsIO/gsOptionList.cpp, line 160 (setInt)
fieldcraft_elasticity: GISMO_ENSURE
```

This is an adapter/API type error during quadrature option setup. It is not a
mechanics solve, convergence result, or evidence against the geometry or C0
analysis-space transfer. The G+Smo q16 stdout only records entry into the
requested run mode.

## Preserved artifacts

Rust q16 solve JSON SHA-256:
`50b7784f25c4c8b3bb1f9c1d5c0b1bec6487c5f1d20b53456e2db4b39dd206a5`

Rust q16 solve stdout SHA-256:
`538addef22d18e09dc3ee83ea1d71e36ebafe3420ff9fb796f470319ba2ad42b`

Rust q16 solve stderr SHA-256:
`e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`

G+Smo q16 stdout SHA-256:
`6b0b58cccdf1e62811a5c8f871dc22bca61303bb926b18c4c990bf3eaf81cf14`

G+Smo q16 stderr SHA-256:
`46d8677a8f419614fdfdbe4a4b4580bbb81c6d827768ad0e3f9002a2a6d4b64d`

The q16 K/F artifact is preserved separately and remains bound to the original
r2 continuation protocol. These artifacts are not a completed comparison.

## Next step

Correct the G+Smo quadrature option type in the adapter, rebuild and pin the
new executable, then freeze a new continuation protocol before any subsequent
mechanics execution. Keep this failure record and the original r2/r2-resume
protocols unchanged. Reuse the already completed Rust q16 K/F and solve
outputs if their hashes and metadata remain valid under the new protocol.
