# Capability: replayable station solids

Opt in with a complete `station_solid_v1` recipe, not an old extrusion
option. [U0-S](../decisions/2026-12-22-station-solids.md) authorizes this
additive design in `native_feature_v1`. Rust only; no new native body format.

## Construct and reopen

```sh
cargo build --release --locked --offline
cli=target/release/solidcraft-trivariate
$cli compile-station-solid input.recipe.json part.json
$cli audit-native-feature part.json part.step
# Direct STEP from the very same constructor is also supported:
$cli compile-station-solid input.recipe.json direct.step
```

The CLI initializes the identity from the standalone design. Use
`NativeFeature::compile_station(uuid, design)` with an allocated identity
and `edit_station(next_design)` to preserve identity across edits. A JSON
output is a sidecar, not the input recipe. Its `section.base` contains the
whole design and `body` the sole canonical geometry. `section.replay`
records single coverage, strict closed-span positivity, separate spatial
condition status and limit, matrix deviation bound, domain, station knots
and deferred analysis. A reader rebuilds and compares the *whole revision*,
including ownership, digest and status. Neither a matching digest nor a
stale context can skip that comparison. No analysis or legacy prefix edits.

## Input

By default `{"schema":"station_solid_v1","frame":null,"law":{...}}`. Replace
`null` by `{"origin":[x,y,z],"axes":[X,Y,Z]}` for an orthonormal right-handed
frame with column vectors. Components and law lengths (mm), heights and
ratios take exact decimal numbers or `[numerator,positive_denominator]`.
Axes, shifts and quadrant counts are integers. Each `section` is the
through-only `sketch_layers_v2` of [L1](regular-sections.md); the section
height encodes through extents, **not** the station distance. Law fields:

| `kind` | Other required keys | Limits |
|---|---|---|
| `extrusion` | `section`, `length` | positive |
| `revolution` | `section`, `axis`, `offset`, `quarters` | [L2](station-operator.md), off-axis only |
| `loft` | `levels` | array of `{height,section,shift}` per [L3](ruled-lofts.md); shift 0 unless forcing rectangular correspondence |
| `sweep` | `section`, `closed`, `steps` | tangent [L4](path-sweeps.md) lines and bends |
| `polyline` | `section`, `points`, `radii` | world points, one interior radius per vertex, open only |

A step has `kind` equal to `line` with `length`, `line_to` with world `end`,
or `arc` with material-plane unit `normal`, positive `radius` and `half_tan`
(tangent of half the turn, in (0,1]). Unknown fields or laws refuse. Exact
on quantized input except for L4's separately certified common-matrix bound
at `APPROX/100`. No sampled acceptance or fallback to another route.

## Identity and output

Start and end caps exist only on open paths. Each lateral face carries a
segment index and its generating sketch identity or loft rail pair. Multiple
regions may share that design identity. Recompile a candidate before any
mutation. Require the same law structure, entity IDs, parent IDs, degrees,
knots, shapes, partial interfaces and owned regions. Retain straight extrusion spans as below;
any actual grid change refuses. This does not promise maximal edit range
or an incremental solve.

`export_feature_step` removes redundant axial subdivision knots exactly on
a private copy, retaining design breaks. The stored partition and certificates
are not changed. A full closed revolution of a section with an opening can
have an enclosed void: never omit its second shell to meet a one-shell test.

Run `cargo test --profile iter --locked --offline --test station_recipes`:
50 generated reopens, motion and scale, accepted dimensions, refusal atomicity,
CLI and tamper checks. The [frozen campaign](../plans/2026-12-22-general-sweeps.md)
uses an independent OCCT reader and a separate single draw.

## Retained axial spans

[Approved replay policy](../decisions/2026-12-22-retained-station-grid.md).
The ordinary three-key form still selects the automatic subdivision on
insertion. For **extrusion only**, a fourth, top-level `retained_axial_spans`
key specifies a positive integer number of uniform linear spans for *all*
parents. This is a compilation constraint, not a length, tolerance, sketch
attribute, persistent partition dump or new law. The count must differ from
the automatic one when reading a saved design. An explicit count must meet
the normal span, control and integer budgets. It does not imply a certificate:
prove the section bound and both ratios involving `length / count` on all
closed spans at the new dimensions (κ₂ ≤ `SHARED_MAX_KAPPA`). Missing proof
refuses retention; no alternate grid is attempted. This is not solver admission.

An edit uses the already verified prior extrusion's count. The caller may
omit the key or supply the **same** count, never choose a new one. On
success the compiler records it in `section.base` iff the natural count would
differ. Returning to the original dimensions therefore restores the original
bytes. Pass this complete saved design, not just the requested dimensions,
to reproduce it from the recipe alone. On read the body cannot choose the
count, and complete revision equality still applies. Older readers reject
the new key rather than silently repartitioning. Unpinned designs, other laws,
the native volume format and STEP presentation are unchanged.

The retained-grid tests include the disk and perforated plate, 50 seeded
length changes with moved, rotated and scaled copies, stale grids, wrong law,
invalid budgets, lost quality and body substitution. The separate offline
[height check](../blockers/2026-12-22-station-axial-replay.md#reproduction)
checks the full axial deformation, rational wall identities, OCCT readback
and exact revision restoration; use `--retained` for this policy.

## Retained shell evidence at publication

`make check-published-geometry` authenticates the [archived shell
checks](../results/station-shells.md) without drawing new inputs. The
frozen hash of the original `audit.tsv` binds each key to exactly one
recipe and one STEP file in `evidence.zip`. Require a unique member name
and the recorded hash of the **original bytes**, including STEP headers.
A changed table, missing, duplicate, unlisted or altered entry fails the
publication audit. Container order is immaterial. This is not a geometry
rebuild, another solver qualification, or a revision of either L5 gate.
The accessible examples still undergo native reconstruction and STEP replay.

`python3 -m unittest discover -s tests -p test_station_evidence_inventory.py -v`
checks the published set and 50 seeded synthetic pairs with negative controls.
