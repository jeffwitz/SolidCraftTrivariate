# `sketch_layers_v2` public CLI: V-rep build/audit results

**Kind:** Capability verification. **Scope:** V-rep construction and audit only; this is not a design-B-rep export result.

## Run identity and method

The public CLI was invoked in a clean checkout at revision `4d251513b7819188ee0c0c0bfe479d909c609fc4`, with `--locked --offline`. The black-box runner did not inspect production source. The exact commands were:

```text
cargo run --quiet --locked --offline -- build <recipe.json> <model.json>
cargo run --quiet --locked --offline -- audit <model.json>
```

The runner independently evaluated each emitted Q1 homogeneous control net. For the frozen degree-(1,1,1), constant-weight blocks, it integrated the Jacobian determinant by tensor Simpson quadrature; the determinant is at most quadratic in each parameter, so this integration is exact. It required that this independent control-net volume equal both the public audit's rational volume and the closed-form recipe volume.

The versioned per-run evidence is in [`vrep_evidence/vrep_report.json`](../../tests/solidcraft_direct_records/vrep_evidence/vrep_report.json). It records each command, exit status, recipe/model/audit hashes, counts and exact volume. The corresponding recipe, model, audit JSON and command logs are stored beside each run. `run_v2_vrep_blackbox.py` reruns the public checks; `test_vrep_cli_report.py` replays the committed evidence and independently rechecks the hashes, lineage keys and control-net volumes without invoking the CLI.

## Results

All 24 positive runs passed: four fixtures, each with cyclic loop rotation, loop reversal carrying IDs with segments, translation, in-plane 90-degree rotation and uniform scale by two.

| Recipe | Blocks | V-rep exterior patches | Distinct source lineage keys | Exact volume |
|---|---:|---:|---:|---:|
| Empty rectangle | 1 | 6 | 6 | 3,840 mm³ |
| Rectangular through-hole | 4 | 16 | 10 | 3,408 mm³ |
| Rectangular blind pocket | 9 | 22 | 11 | 3,696 mm³ |
| Two through-holes + blind pocket | 62 | 138 | 19 | 13,824 mm³ |

Across all runs, each `(block, side)` patch appeared once in the model's exterior topology, and the audit's block/exterior/interface totals matched the model. The distinct patch lineage keys matched the independently derived recipe IDs. Cyclic/reversed loops retained the same ID-to-segment association; translations and in-plane rotations preserved the exact volume, and scale two multiplied volume by eight. This validates builder-authored lineage on these four polygon fixtures at the V-rep patch boundary.

A separate negative v2 input with `outer.entity_ids` removed returned typed `LineageUnavailable` (exit 1); a pre-existing output sentinel remained byte-identical. This is strict v2 input validation, not the legacy design-export refusal.

## What remains unqualified

`build` and `audit` validate the V-rep model. They do not establish design-face grouping, design edges/vertices, the design topology map, or design-B-rep export. The current legacy v1 builders still accept geometry without lineage; this run did not exercise a design-export refusal for them. No design-B-rep export command was available in the tested CLI snapshot, so all design-export checks and all 111 legacy `LineageUnavailable` export refusals remain pending.

This campaign covers only four 2.5D polygon fixtures and their listed transformations. It does not qualify SolidCraft `ImportRecords`, periodic seams, curved/NURBS profiles, Boolean interactions or multi-support bodies.
