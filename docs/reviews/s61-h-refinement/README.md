# S6.1 — uniform h refinement reception

Kind: Capability.

Candidate branch: `luna/s61-h-refinement`, based on `847a7a5bed78fe5622b851e65669a7ecc5652e38`.

## Scope

The certified Rust polynomial Q2/C0 solve accepts a nonnegative uniform h
level. Each level inserts exact midpoints into a temporary copy of the
replayed NURBS body, with knot multiplicity set to the geometry degree. The
resulting analysis cells are bisected in all three parametric directions.
Exact knot insertion preserves the geometry map; persistent parent controls,
IDs, interfaces, design faces and native history are unchanged. The existing
`plan.max_cells` is checked before work and after construction. Adaptive plan
steps are still refused.

The common desktop simulation request records `analysis_h_level` in its study
identity. The versioned `solidcraft_mechanical_job_v1` format is unchanged.
The Simulation workspace accepts h refinement only with the certified Rust
engine. G+Smo and MFEM remain at h0.

## Functional observation: native filleted pocket

Input history and job:

- `docs/reviews/compact-pocket-fillet-rails/native-feature.json`
- `docs/reviews/compact-pocket-singular/history-job.json`

All three runs used automatic certified Gauss/Duffy quadrature, q8 and the
same five-parent native history. Results are archived under
`/home/jeff/solidcraft-artifacts/S6.1/`.

| h level | parents | analysis cells | scalar DOFs | free vector DOFs | energy (N·mm) | relative residual | integrated volume (mm³) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 5 | 13 | 171 | 438 | 0.03451224758979441 | 9.71e-13 | 768.541385775043 |
| 1 | 5 | 104 | 1,085 | 2,988 | 0.03532772962312966 | 8.80e-13 | 768.541348231666 |
| 2 | 5 | 832 | 7,641 | 21,912 | 0.03553257062027971 | 6.95e-13 | 768.541348239027 |

These are functional solve observations. They are not an error estimate or a
convergence qualification. Integrated-volume differences reflect the
quadrature result; no geometry controls or persistent parents were changed.
The reported sampled output still has one field record per analysis cell, so
display sampling density is currently coupled to h. A separate visualization
partition remains open.

Result file SHA-256:

| Level | SHA-256 |
| ---: | --- |
| h0 | `351dfbc4f969819fb02dc97d3d90096309832cda72d822703fbc8f414c33f07a` |
| h1 | `42af3b512f44685b2fffca41b7a9f5faa0ba23c4cd0e1d983b49897fd5a7dd8c` |
| h2 | `25b0714f3bcbd5ce9841e326fd12a33a62ff4aeaaccf89a6a10cdfb1f2bf950f` |

## Reproduction

From the repository root:

```sh
cargo build --locked --offline --profile iter --example solve_polynomial_native
for h in 0 1 2; do
  target/iter/examples/solve_polynomial_native \
    docs/reviews/compact-pocket-fillet-rails/native-feature.json \
    docs/reviews/compact-pocket-singular/history-job.json \
    "/home/jeff/solidcraft-artifacts/S6.1/pocket-fillet-h${h}/result.json" \
    --certified auto --h-level "$h"
done
```

## Tests run

- Generated regular rail capability test: 50 translated, axis-permuted and
  uniformly rescaled cases pass at h0 and h1; exact axial-energy checks pass;
  the source body remains identical. Command:
  `cargo test --locked --offline --profile iter --lib mechanical_job::polynomial::tests::certified_rail_solves_generated_extrusions_under_axial_traction -- --exact --nocapture`.
- Cell-budget near miss refuses without changing the source body. Command:
  `cargo test --locked --offline --profile iter --lib mechanical_job::polynomial::tests::uniform_h_refinement_refuses_over_budget_without_changing_the_body -- --exact --nocapture`.
- Plugin tests before the Results diagnostic correction: 56 passed, 1 ignored, 0 failed (`cargo test --locked --offline` in `plugins/solidcraft-trivariate`).
- Companion bridge tests: 8 passed (`python3 -m unittest tests.test_native_simulation_bridge`).
- The `solve_polynomial_native` example built with the locked offline `iter`
  profile.

## Connected intersecting-pocket report

The saved SolidCraft witness at
`/home/jeff/solidcraft-artifacts/transverse-profile/Demonstration-poche-croisee/Poche-et-coupe-croisee.sc`
replays to 59 persistent parents. A direct Rust q16 run at h0 completed with
724 scalar DOFs, 1,947 free vector DOFs, energy 0.0021193940178121607 N·mm,
and relative residual 9.55e-13. This is a functional observation only.

On the same body, h1 currently refuses with `exact analysis knot insertion
failed`. The user's h3 request was refused before assembly because uniform
refinement exceeded the study's 1,024-cell budget. The companion marked the
study failed, but the plugin's Results action showed a generic stale-revision
message. The plugin now distinguishes a failed current study from a stale
study and includes the companion's failure detail. Added regression tests
cover the failed, queued and stale cases. These observations narrow the
current h-refinement admission: the connected repartitioned witness is not
qualified above h0.

The updated plugin passed `cargo test --locked --offline` (61 passed, 1
ignored) and the WASM release build. It was installed in the isolated
SolidCraft profile and used on this document. The h0 solve completed and the
Results action opened the actual FieldCraft 0.10.1 application after setting
its installed executable paths in the desktop environment. The resulting
archive is
`build/solidcraft-edge-test/profile/simulation-results/study-4b68hvx1/solution/rust-study-4b68hvx1.fieldcraft`.

FieldCraft displays stress and strain as cell-associated values sampled at
each visualization cell center. The values in the mechanical solution vary;
the flat appearance is caused by this export representation. No pointwise
stress or strain field was added, because values are currently not evaluated
on analysis-cell boundaries and certified singular rails. The user rejected
the piecewise-constant display as insufficient for post-processing; a
higher-order visualization representation remains open and must preserve
one-sided C0 traces and avoid fabricated values on singular rails.

The same desktop reception reproduced the edge-selection refusals without
changing the body. Picks on the transverse cut floor/intersection at z=3.5
and 4.25 mm are outside the current cap-treatment class. The later attempted
top-outline selection contained eight valid z=5.25 mm cap-boundary segments,
two z=5.1875 mm side seams, and omitted the two cap-boundary segments along
y=0. Thus the recorded `section_pick_not_a_cap_edge` is explained by the
selection resolver rejecting the side seams; it is not evidence that the
kernel attempted and failed the treatment. Treatment of the transverse cut
floor and intersection edges is not currently qualified.

`make check`, `make check-published-geometry`, and a full graphical acceptance
of S6.1 remain outstanding. The Results-to-FieldCraft launch was observed,
but the displayed stress and strain representation was not accepted.

## Limits

This adds isotropic uniform h refinement to the certified polynomial Q2/C0
Rust field. It does not add anisotropic or adaptive refinement, p/k
enrichment, internal C1 continuity, inter-parent continuity constraints, or
external-engine h support. The simulation UI and companion path have unit
coverage, but graphical reception is outstanding. Visualization mesh
resolution is not independently configurable yet.
