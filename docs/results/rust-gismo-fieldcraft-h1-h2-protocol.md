# FieldCraft h1/h2 Rust/G+Smo cross-solver protocol

**Kind: Claim. Frozen before any h1/h2 mechanics run.**

## Claim scope

Compare independent Rust and G+Smo/gsElasticity q16 elasticity solves on the
same audited FieldCraft bracket at the existing uniform C0 Q2 refinement
levels h1 and h2. This tests solver agreement on the refined spaces already
represented by the frozen manifest corpus. It does not claim general solver
equivalence, mechanical accuracy against an analytical solution, or a
performance advantage.

The completed h0 q16/q32 comparison is the baseline. Its outputs and gates
are immutable and remain in
`rust-gismo-fieldcraft-h0-r2-comparison-final.md`. This protocol does not
rerun h0, alter its thresholds, or modify its inputs.

## Frozen geometry and analysis spaces

Source model: `docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json`
(SHA-256
`82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09`). The
frozen Q2 C0 manifests, mapper audit and boundary-load audit are:

| Level | Manifest SHA-256 | Analysis cells | Explicit C0 interfaces | Exterior sides | Support sides | Load sides | Scalar DOFs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| h1 | `da50b25fd366a2b008b69250a2ea985e95cfc7cfd934dff325b6005d8adbea00` | 80 | 164 | 152 | 20 | 4 | 975 |
| h2 | `45b4c801dff61b989699ba33c9dd7b00ae9441189e1f16bb69fe2eda5f625d34` | 640 | 1,616 | 608 | 80 | 16 | 6,399 |

Each analysis cell is a one-span Q2 tensor patch with 27 local scalar
functions. The analysis-cell count is not the count of persistent design
parents: the source remains the same 10-parent native geometry. The manifest
index SHA-256 is
`79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7`; the
G+Smo mapper audit SHA-256 is
`df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a`; the
independent boundary-load audit SHA-256 is
`de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524`.

The h1 and h2 Rust jobs are the existing `solidcraft_mechanical_job_v1`
fixture with quadrature order 16, the exact `outer/profile` selectors
resolved against the source model, and full octree refinement of every
design block at each level. The frozen job files are:

- h1: `tests/references/gismo_elasticity/mechanical_jobs/fieldcraft_x64_y64_h1_q16.json`, SHA-256 `2e434b15ec0d05e6dbe04df4dd9d77c8059bcd02a4c44931a8f419d3f4bf3776`.
- h2: `tests/references/gismo_elasticity/mechanical_jobs/fieldcraft_x64_y64_h2_q16.json`, SHA-256 `8e9bed4d60b71c51ea3de1170f5f85b0655798953e0beec53d9187f2d5de6372`.

The base mechanical job SHA-256 is
`880fc30e248a832fdc7084dbec4353e262e2e4d5e839fc9e5625de37de72b295`.
Each frozen job must produce exactly the corresponding cell/DOF count in
both engines. A mismatch refuses comparison.

## Physical problem

- Small-displacement isotropic linear elasticity.
- Young's modulus: 210,000 MPa.
- Poisson ratio: 0.3.
- Clamp all three displacement components on the design face y = 0.
- Apply traction `[6.25, 0, 0] MPa` on y = 50 mm.
- All other boundaries free; no body force.
- Expected loaded area: 320 mm²; resultant `[2000, 0, 0] N`.
- Length, stress, force and energy units: mm, MPa, N and N·mm.
- Both solvers use q16 per parametric direction for h1 and h2.

The protocol intentionally uses q16 only at the refined levels, matching the
existing Rust PA5 refinement study. The h0 q16/q32 agreement supports the
baseline quadrature choice but does not independently prove q16 convergence
at h1/h2. This limitation must remain explicit in the result.

## Frozen acceptance gates

These are solver-agreement gates on each fixed h-level, not a proof of
continuum convergence:

| Check | Limit |
| --- | ---: |
| Exact scalar DOF count, local maps, and C0 trace pairs | exact equality |
| G+Smo mapper agrees with manifest canonical map | exact equality |
| Loaded area against independent surface audit | relative error ≤ 1e-10 |
| Applied resultant against `[2000, 0, 0] N` and surface audit | relative error ≤ 1e-8 |
| Reduced linear residual, each engine | ≤ 1e-8 |
| Force balance, each engine | relative error ≤ 1e-6 |
| Moment balance, each engine | relative error ≤ 1e-8 |
| Work/energy identity, each engine | relative error ≤ 1e-8 |
| Rust/G+Smo strain-energy difference | relative error ≤ 2e-8 |
| Rust/G+Smo canonical displacement coefficient difference | relative L2 ≤ 2e-8 |

The two engines' canonical vector maps must be verified before coefficient
comparison. Do not compare raw implementation ordering. If a level's canonical
mapping cannot be proven identical, report that gate as indeterminate and do
not substitute a point sample or a visual comparison.

Historical Rust q16 energies, 149.14118735253948 N·mm at h1 and
151.5042774965778 N·mm at h2, are diagnostic regression references only.
They are not an independent oracle and are not acceptance gates for this
cross-engine agreement claim.

## Frozen protocol versus run pins

Protocol commit pins the geometry, jobs, physical problem, q16 order and
thresholds above before measurements. Before the first solver invocation,
commit a run-pin record listing the exact Rust and G+Smo executable hashes,
their source revisions, the exporter/solver adapter source hashes, generated
bundle file hashes, commands and output paths. That record must be committed
before it is used. It must not include authorization handshakes or mutate
the h0 artifacts. Any implementation change after a solver run requires a
new protocol and fresh outputs.

Do not invoke mechanics until both candidate adapters have passed their
focused tests and the h1/h2 G+Smo readback has confirmed the exact geometry,
maps, interfaces and boundary faces. In particular, do not interpret an
export or mapper audit as a mechanical solve.

## Outputs and interpretation

Write all new records under `docs/results/rust-gismo-fieldcraft-h1-h2/`.
Preserve both solved output records, the run-pin record, per-level comparison
JSON and a concise result report. Report the two levels separately, including
all gate values and any failed or indeterminate result. Do not report
performance statistics from this two-level campaign.
