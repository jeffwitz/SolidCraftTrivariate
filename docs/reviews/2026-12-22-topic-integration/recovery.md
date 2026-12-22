# Historical reading guide after topic recovery

These links point to **archived revisions**, not to current instructions,
new measurements or public construction tutorials. The original reports,
protocols, counterexamples and supporting files stay together in the recovery
tag. No evidence was reclassified. See the [pre-recovery inventory](README.md).

## What was carried forward

| Current scope | Boundary |
|---|---|
| [Exact cylinder contact](../../capabilities/crossing-curved-rail-contact.md) | Two synchronized regular curves, not a closed cut. |
| [Through-wall selection](../../capabilities/through-wall-identity.md) | Current operation and sketch entity, not a legacy bore format or a host label. |
| [Temporary conforming view](../../capabilities/gismo-native-parent-export.md#temporary-conforming-transfer-regression-only) | Test bridge and [known inputs](../../../tests/references/gismo_elasticity/README.md), no new runtime reader. |
| [Perimeter factorization](../../capabilities/perimeter-factorization-guards.md) | Independent section integral and replay checks, not the abandoned singular-face constructor. |

## Evidence to consult before repeating an experiment

| Original record | How to use it |
|---|---|
| [Cartesian band control](https://github.com/jeffwitz/SolidCraftTrivariate/blob/ac169e189314faebbf7a699778ad2d84aede31f1/docs/results/cartesian-band-control.md) `ac169e18` | Keep the second-mesh and peak-support checks. Line errors are relative to a discrete FEM field. The reaction plateau is not resolved. |
| [Platen residual maps](https://github.com/jeffwitz/SolidCraftTrivariate/blob/673a1f7652ac7b3a5784256213de33660913eaa8/docs/results/platen-residual-map.md) `673a1f76` | Spatial concentration of an indicator is not attribution of the reaction error. **Restricted energy gates failed**; do not use the tube as a certified stress correction. |
| [FieldCraft pilot](https://github.com/jeffwitz/SolidCraftTrivariate/blob/8f318a22a5bc762a60ba7de566123dfbc8cd2ce3/docs/results/rust-gismo-fieldcraft-h0-pilot/README.md) `8f318a22` | **Stopped** on the first Rust solve refusal. Do not mix it with the later comparison. |
| [FieldCraft h0 retry](https://github.com/jeffwitz/SolidCraftTrivariate/blob/0bb73ff6f77a67f2b8d3e4c2773b42c42cc69544/docs/results/rust-gismo-fieldcraft-h0-r2-comparison-final.md) `0bb73ff6` | Later fixed-space comparison. The present regression reuses inputs and independently checks maps and loads, not the solver result. |
| [FieldCraft h1 and h2](https://github.com/jeffwitz/SolidCraftTrivariate/blob/0bb73ff6f77a67f2b8d3e4c2773b42c42cc69544/docs/results/rust-gismo-fieldcraft-h1-h2/README.md) `0bb73ff6` | Agreement in those fixed rational Q2 spaces is not convergence to the continuum, nor qualification of a generally constrained interface. |
| [FieldCraft h3](https://github.com/jeffwitz/SolidCraftTrivariate/blob/0bb73ff6f77a67f2b8d3e4c2773b42c42cc69544/docs/results/rust-gismo-fieldcraft-h3/rust-checkpoint.md) `0bb73ff6` | **Rust only**. Independent G+Smo solve and cross-engine comparison absent at this checkpoint. |
| [Blind-pocket quadrature](https://github.com/jeffwitz/SolidCraftTrivariate/blob/c6ab7759122ac55cd45cb7318f47932ebf02401e/docs/results/2026-12-09-blind-pocket-iga-report.md) `c6ab7759` | The original compact energy-integral check remained indeterminate for the computed cases. The separate Duffy protocol concerns one witness, not arbitrary singular maps. |
| [D10 diagnostic](https://github.com/jeffwitz/SolidCraftTrivariate/blob/b87801d92d0f715d06b45680df0316ccadb54d55/docs/results/2026-12-08-d10-runtime-diagnostic.md) `b87801d9` | Discard the inconsistent wall-clock observation, not the refusal or the underlying data. No evidence here about current sweep costs. |
| [Locality review](https://github.com/jeffwitz/SolidCraftTrivariate/blob/f193e6343cd6d46853a4ffdb950d67b5a3b6ec1c/docs/plans/2026-12-21-locality-review.md) `f193e634` | Design question: can a floor move without propagating a cut into its neighbour? A planning draft, not an approved mixed-cell route. |
| [SolidCraft identity](https://github.com/jeffwitz/SolidCraftTrivariate/blob/f69767227e6ff1d71f08b9ff91bb3a9e803fc59b/docs/cad/solidcraft-records-identity-0.52.0.md) `f6976722` | Host record numbers were not established as stable design identities. The through-wall edit regression concerns native lineage only. |
| [SolidCraft vocabulary](https://github.com/jeffwitz/SolidCraftTrivariate/blob/a0d0a3d5066f6c0591db39aff831698f12c8dcdd/docs/cad/solidcraft-records-vocabulary-0.52.0.md) `a0d0a3d5` | Version-specific probe. Even a valid spherical-octant solid changed its measures on transport. Do not generalize to all host records. |

## Read locally without restoring topic branches

Fetch the tag if needed. Use the commit and the repository-relative path
from a link above, e.g.:

```sh
git fetch origin tag archive-branches-20261222
git show 673a1f76:docs/results/platen-residual-map.md
git ls-tree -r --name-only 0bb73ff6 -- docs/results/rust-gismo-fieldcraft-h3
```

A shallow clone may need additional history for the tag. The original
commits are reachable from the tag, not necessarily from `main`. The old
implementation and private worktree contents have not been imported.

## Routine protection

`make check-fast` now includes the two source substitutions, the two-edit
replay, historical perimeter mitres, the closed-profile contact and its
invalid pairs, FieldCraft h0 loads and the partial-interface derivatives.
These eight short cases in the [fast manifest](../../../tests/validation/fast-rust.json)
supplement rather than replace the seeded suites below. Run `make check`
for the integration tier, which includes this fast manifest.

## Reproduce the recovery checks

These are engineering regressions. None of the archived draws is a new
held-out set. The production tree in `bcfce3e6` is unchanged from `3a0ccf7c`.
The tree of merge `2d60bf43` matches `bcfce3e6` exactly.
The checks below are separate from the long T3 run. Use the existing Cargo
lock, cached dependencies and a worktree-private target directory.

```sh
# 03063c08: 7 passed
cargo test --profile iter --locked --offline --test transverse_curved_rails --test transverse_circle_contact
# 3a0ccf7c: 16 passed; one full campaign ignored
cargo test --release --offline --locked --test bore_identity --test s4_typed_history --test canonical_sweeps --test local_rim --test s4_cut_fallback
# 82fa8df9: 8 passed
cargo test --release --locked --offline --test gismo_export
# f93db85a: 15 passed, including the two-stage replay
cargo test --release --locked --offline --test perimeter_factorization --test edge_treatment_complex --test edge_tangent_chain
# f93db85a: 19 passed (7 repeated contact tests); 3 full campaigns ignored
cargo test --release --locked --offline --test s4_through_cut --test transverse_curved_rails --test transverse_circle_contact --test s4_nonstar_ring --test cap_face_export
python3 -m unittest discover -s tests -p test_gismo_fieldcraft_references.py -v
EDGE_GENERALITY_BASE=de346dbf make check-edge-generality
# bcfce3e6: inventory mutation tests and both integration targets
python3 -m unittest discover -s tests -p test_station_evidence_inventory.py -v
make check
make check-published-geometry
```

On `f93db85a` also run the [protected round tests](../../capabilities/protected-rim-layout.md#independent-gates)
with the scientific Python dependencies, `PYTHONPATH` as specified there
and one BLAS thread. The first command deliberately skips the optional
STEP/assembly test; the last runs it with the independent OCCT reader:

```sh
export PYTHONPATH="$PWD/scripts/experiments/recipe_field:$PWD/scripts/experiments/recipe_hex:$PWD/scripts:$PWD/scripts/headless_plugin:$PWD/scripts/experiments:$PWD/tests:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m unittest -v test_protected_rim
mkdir -p build
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp \
  -o build/rim-occt -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
SCT_CROSS_OCCT="$PWD/build/rim-occt" python3 -m unittest -v test_protected_rim.Protected.test_edit
```

### Checks that originally failed

* On `03063c08`, reopening a cached wall with another cut operation ID
  succeeded. Replacing a selected circle with an identical curve of a
  different identity succeeded too. Both cases now refuse. See the
  [regressions](../../../tests/regressions/bore_identity.rs).
* T3 on `aa0e8316` stopped at the second operation of
  `audited_native_operand_replays_two_independent_treatments`. The old
  request selected two arcs but would have to move their unselected
  tangent runs. The test now requires refusal of that request **and**
  checks an explicit tangent-chain edit, serialized replay and STEP.
* `make check` passed on `f93db85a`, but `make check-published-geometry`
  failed on the unregistered shell ZIP from `cd3094bc`, also present on
  `de346dbf`. The in-progress T3 on `f93db85a` was stopped. The new
  [inventory check](../../capabilities/station-recipes.md#retained-shell-evidence-at-publication)
  checks the original 92 recipe/STEP pairs, without regenerating the draw.

A separate `EDGE_GENERALITY_BASE=de346dbf make check-full VALIDATION_NO_CACHE=1`
was started from the beginning on `bcfce3e6`. Do not infer completion of
T3 from these checks. See [current status](../../STATUS.md) for the latest
recorded verdict.
