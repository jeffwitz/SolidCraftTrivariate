# `bench_poly_seeded_convex_20`: published-geometry mismatch (diagnosis)

Date: 2026-12-08. Branch `claude/published-geometry-bench`, revision
`af90426` (`main`). Kind: Capability (diagnosis; no code or asset change).

## Symptom

`make check-published-geometry` stops in `scripts/check_gallery_geometry.py`:
`bench_poly_seeded_convex_20: model mismatch at $.blocks`. Pre-existing
(reproduced on `1658af9`, `d470934`, `af90426`). Every other gallery entry,
`check_reference_geometry.py` (38 parity checks) and
`replay_geometry_recipes.py` (243/243) pass.

## Cause: a deliberate planner rule, not nondeterminism or invalid geometry

- Deterministic: three rebuilds of the published recipe give the same model
  (sha256 `25084dd9...`); it differs from the published one (`90c37d02...`).
- Published model: method `separated_convex_quad_rings` (guide
  `convex_ring`), 30 Bézier cells, 14 NURBS patches, 40 shared faces.
  Current model: method `corner_supported_footprint`, 201 cells, 123
  patches, 349 shared faces. Both audit `valid` with the same exact volume
  1190670624 mm³.
- `git bisect` (good `172a6d7`, the publication commit; bad `a2d5788`; probe:
  release CLI build of the published recipe, block count equal to the
  published model) names `a6e9017` "Capability: reserve treatment supports
  at convex corners in the section planner" (P3, owner decision D8 of
  2026-12-05, "capacity before block count"). Its generic rule
  `sketch_layers::with_corner_capacity` replaces a selected candidate whose
  first junction on a convex outline corner's incident edge is closer than
  a quarter of the corner support rail by the triangulated candidate with
  reserved corner supports. For this polygon the convex-ring partition
  fails that capacity test, so it is replaced. No other of the 45 polygon
  specimens is affected.

## Why it is not fixed on this branch

The repository route to republish (`python3 scripts/gallery_catalog.py
--kernel-revision af90426`) refuses the case itself:
`selected NURBS partition differs from the native model:
bench_poly_seeded_convex_20`. The gallery entry is bound to the frozen
two-mode claim study `docs/results/sketch-nurbs-comparison.json` (selected
mode `optimize`: 14 patches, 30 cells, 40 interfaces, kappa_3d 60.499),
which the current planner no longer reproduces. Changing the planner rule
for this case would be special-casing (AGENTS §2.5); rewriting the frozen
study would break the claim protocol. Partial writes of the regeneration
were reverted; no published asset changed.

## Options for the owner

1. Accept the D8 outcome in the gallery: run a new frozen comparison
   (claim protocol: protocol committed first, new report, old study kept)
   with the current planner, then regenerate the polygon bundles with
   `scripts/gallery_catalog.py` and rerun `make check-published-geometry`.
   Changes published data under `docs/site/data` (this specimen goes from
   30 to 201 cells).
2. Scope the corner-capacity rule to sections that will carry edge
   treatments (a product decision about D8: supports would no longer be
   unconditional), keeping the convex-ring partition for untreated
   specimens.
3. Keep the entry as a historical publication of revision `172a6d7` and
   exclude it from the current-kernel parity check (checker change,
   documented).

## Commands and results (`summary.txt`, logs in this folder)

| Command | Result | Time |
|---|---|---|
| `make check-published-geometry` | fails only on `bench_poly_seeded_convex_20` (model mismatch at `$.blocks`) | 79 s |
| `python3 scripts/check_reference_geometry.py --cli target/release/solidcraft-trivariate` | pass | 156 s |
| `python3 tests/references/replay_geometry_recipes.py --cli target/release/solidcraft-trivariate --work build/reference-recipe-replay --output build/reference-recipe-replay.json` | pass, 243/243 | 32 s |
| `git bisect run` (probe above) between `172a6d7` and `a2d5788` | first bad `a6e9017` | ~10 builds |

## Owner decision (2026-12-08): option 3, implemented

The entry is kept as a **historical publication of its reference revision
`172a6d7`**, distinguished from current-kernel geometry, without changing
D8, the planner, the frozen study or any published data.

- Data, not logic: `tests/references/gallery_historical_references.json`
  (schema `gallery_historical_references_v1`) lists the entry with its
  reference revision, decision, reason, frozen study, partition method and
  model digest. No case name appears in the scripts.
- `scripts/check_gallery_geometry.py`: a listed entry is not rebuilt; it is
  verified instead: asset `?v=` digests, the recorded model digest, the
  published rebuild record (model, STEP, recipe digests), audit `valid`,
  cells, shared faces and NURBS patches equal to the frozen study's selected
  mode (14 patches, 30 cells, 40 interfaces), partition method, recipe and
  recorded selected mode, exact volume. It prints that the entry is a
  historical publication. A tampered digest or partition method is refused
  (checked by hand). References without a gallery entry are refused.
- `scripts/gallery_catalog.py`: listed entries are never regenerated.
- The gallery page itself is unchanged (no published data regenerated);
  the distinction lives in the reference list and the check output.

Results after option 3: `summary-option3.txt` and the `*-option3.txt` logs.

| Command (after option 3) | Result | Time |
|---|---|---|
| `make check-published-geometry` | **pass**: 67 fresh builds, audits and STEP exports matched; 1 historical publication verified; 301 downloads checked; 243/243 recipes | 191 s |
| `python3 scripts/check_reference_geometry.py --cli target/release/solidcraft-trivariate` | pass | 30 s |
| `python3 tests/references/replay_geometry_recipes.py --cli target/release/solidcraft-trivariate --work build/reference-recipe-replay --output build/reference-recipe-replay.json` | pass, 243/243 | 45 s |
