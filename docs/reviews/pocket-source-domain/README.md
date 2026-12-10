# Conforming analysis views of native pocket histories

**Capability.** Two sharp circular pockets with four rectangular partial
interfaces failed on `8c7188ae` while assigning a sketch subinterval to
a straight exterior stock side. The same refusal occurred after depth
replacement. Both tangents are affine translations. The saved native
lateral lineage and complete opposed extrusion caps determine which
tangent carries the sketch parameter. The regression fixtures contain
the original persisted histories and cached native bodies from
`Native-pocket-C0-admission-v2.zip`.

| Replayed state | Parents | Conforming view | Q2 preparation |
| --- | ---: | --- | --- |
| Off-center sharp pocket, initial / modified depth | 9 | 34 cells each | Pass |
| Centered sharp pocket, initial / modified depth | 5 | 9 cells each | Strict closed-span regularity unqualified |
| Centered compact fillet, initial / modified depth / modified diameter | 5 | Legacy incidence refuses the block degree tuple | Native mechanical Q2 degree gate |

The two sharp geometries pass the existing exact incidence and closed-shell
checks, including interface orientation and matching traces. The immutable
body JSON is compared before and after each derived view. The compact
center has declared boundary singularities. The strict regularity refusal
does not determine integrability for a different mechanical profile. On
the treated compact geometry some peripheral parents have degrees
(4,2,3) or (2,4,3); the legacy incidence adapter's high-degree class
requires a linear axis. These refusals precede mechanical assembly.

## Reproduction

From the checkout:

```sh
cargo test --locked --offline --test native_nurbs_body_views
cargo build --locked --offline --bin solidcraft-trivariate --example prepare_q2_body
case_dir=tests/regressions/pocket_source_domain
cargo run --locked --offline --example prepare_q2_body -- "$case_dir/regular.json" regular-q2.json
cargo run --locked --offline --bin solidcraft-trivariate -- solve-job \
  "$case_dir/regular.json" "$case_dir/mechanical_job.json" regular-result.json
```

The regression suite includes the actual 5- and 9-parent histories and
50 translated, rotated and rescaled reference cases with axis permutations.
It checks the exact two source subintervals after subdivision along both
tangents. Changing the operation of one cap must produce an ambiguity
refusal in all 50 cases.

The Rust solve on the off-center regular pocket used q8, 441 scalar
coefficients, an encastre on the lower cap at z=0 and traction
(0.35, −0.6, 2.4) MPa on the upper annular cap at z=13 mm. Strain energy
was 0.06078149906676831 N·mm, relative residual 9.66e−11 and relative
force imbalance 5.85e−12. This is a functional solve on a sharp pocket;
cross-engine agreement and convergence were not measured here.
