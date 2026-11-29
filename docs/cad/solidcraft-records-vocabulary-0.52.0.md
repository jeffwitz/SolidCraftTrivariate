# SolidCraft 0.52.0 direct-record vocabulary rebaseline

**Kind:** Capability probe; this is a host compatibility result, not a kernel
capability claim.

## Host and environment

- Host: `solidcraft-cli 0.52.0`.
- Source revision: not exposed by `solidcraft-cli --version` or the inspected
  command metadata. The executable contains a Rust compiler build hash; that
  is toolchain provenance and is not reported as a SolidCraft source revision.
- Executable: `/usr/bin/solidcraft-cli`, SHA-256
  `b1bab82ffd952a23f734dd68b52d8768fc26aa051249bc91219c7b89327c6cb9`.
- Platform: Linux `7.0.0-43-generic`, x86_64, glibc 2.39; Python 3.12.3.
- STEP reader: FreeCAD 26.3.0, revision `48429 (Git)`, source commit
  `eef6e751dc82d110117ed8b0284c5748200db891`.
- Machine-readable output: `tests/solidcraft_direct_records/vocabulary-0.52.0.json`.

## Replayed R1.1–R1.5 results

The same analytic records and independent expected values as the 0.51.2
baseline were replayed without edits. All five bodies were accepted and
closed; all 97 face/edge selection attempts succeeded; `timeline.compute_all`
reported zero errors; save/reopen passed. The four STEP exports for R1.2–R1.5
were each read by FreeCAD/OCCT as one valid solid with the expected topology,
volume, and area.

| Case | Faces / edges / vertices | Volume (mm³) | Area (mm²) | Result |
|---|---:|---:|---:|---|
| R1.1 unit cube | 6 / 12 / 8 | 1 | 6 | pass |
| R1.2 rectangular through-hole | 10 / 24 / 16 | 3408 | 1720 | pass |
| R1.3 rectangular blind pocket | 11 / 24 / 16 | 3696 | 1600 | pass |
| R1.4 full cylinder, radius 5, height 12 | 3 / 3 / 2 | `300π` | `170π` | pass |
| R1.5 box with circular through-bore | 7 / 15 / 10 | `4800−300π` | `1760+70π` | pass |

The independent rational/closed-form oracle ran as
`python3 tests/solidcraft_direct_records/test_analytic_oracle.py`: 4 tests,
all passed. Numerical host values are recorded separately in the JSON matrix;
the formulas and topology expectations are not derived from SolidCraft output.

## Schema and identity observations

The 0.52.0 `--schemas` responses add an optional `finished_sketch` property to
the output definitions for `ModelFace`, `ModelEdge`, `BodyFeature`, and
`FeatureInfo` in `timeline.inspect`. In this direct `ImportRecords` probe, the
runtime face and edge objects do **not** contain `finished_sketch`. The field
therefore does not provide lineage for synthetic imported records. The
runtime face and edge fields remain geometric/display data plus host handles;
no semantic name or per-face/per-edge attribute field is exposed.

`face_origin` still round-trips sequential, permuted, and sparse unsigned
integer values. It does not change the generated host handles or appear on
`model.faces`/`model.edges`; strings are still rejected as non-`u64`. It remains
source-file provenance, not a semantic identity mechanism. This replay did
not test downstream references under topology edits, so it does not qualify
WP-R2.

## Reproduction

Run from the repository root, supplying the executable SHA-256 for the
installed host:

```sh
SCT_DIRECT_RECORDS_VERSION=0.52.0 \
SCT_DIRECT_RECORDS_BUILD=build/solidcraft-direct-records-0.52.0 \
SCT_DIRECT_RECORDS_MATRIX=tests/solidcraft_direct_records/vocabulary-0.52.0.json \
SCT_DIRECT_RECORDS_UPSTREAM_REVISION=unknown/not-exposed \
SCT_DIRECT_RECORDS_BINARY_SHA256=b1bab82ffd952a23f734dd68b52d8768fc26aa051249bc91219c7b89327c6cb9 \
sh tests/solidcraft_direct_records/run_shape_probes.sh
python3 tests/solidcraft_direct_records/test_analytic_oracle.py
```

Generated CLI responses, schema snapshots, saved document, STEP files and
FreeCAD readback are under the ignored
`build/solidcraft-direct-records-0.52.0/` directory. The 0.51.2 matrix remains
unchanged.

## Extended probes

R1.7 is a closed quarter-cylinder prism whose section arc is supplied as a
quadratic rational B-spline with weights `1, sqrt(1/2), 1`; the swept face is
also supplied as a rational tensor-product surface. The host accepts and
closes the body with 5 faces, 9 edges and 6 vertices. Its reported face types
are one cylinder and four planes, showing that the host recognizes this exact
rational circular geometry as a cylinder. Closed-form volume `75*pi` mm³ and
area `120 + 42.5*pi` mm² agree with host measures to floating-point precision.
All 14 face/edge selections resolve once, recomputation reports zero errors,
and save/reopen preserves topology and volume. FreeCAD/OCCT reads the exported
STEP as a valid one-solid, one-shell body with matching counts; relative
volume and area differences from the analytic values are below `4e-12`.

R1.8 is a closed prism with a cubic polynomial Bézier outline arc (all
homogeneous weights are one) and a tensor-product swept surface. SolidCraft
accepts a closed body with 5 faces, 9 edges and 6 vertices. The independent
polynomial line-integral oracle gives cross-section area `205/12` mm² and
volume `205` mm³; the arc-length contribution is integrated independently by
composite Simpson quadrature (`n=4096`) for the total area. All 14 face/edge
selections resolve once, recomputation reports zero errors, and save/reopen
preserves topology and volume. FreeCAD/OCCT reads a valid one-solid, one-shell
STEP with the expected counts and volume. Its surface area differs by
`3.48e-8` relative, so this is recorded as accepted with geometric change,
not an exact STEP round trip.

R1.6 tests a non-periodic rational half-cylinder with one cylindrical carrier,
two planar caps and one planar diameter face. SolidCraft accepts the direct
records as a closed body with 4 faces, 6 edges and 4 vertices. Host measures
match the independent closed forms exactly to the recorded floating-point
precision: volume `150*pi` mm³ and area `85*pi + 120` mm². All 10 face/edge
selections resolve once, recomputation reports zero errors, and save/reopen
preserves the topology and volume.

The host STEP export is a valid one-solid, one-shell B-rep with the same face
and edge counts, but FreeCAD readback differs from the analytic measures by
more than `1e-9` relative (the exact differences are in
`extended-vocabulary-0.52.0.json`). Per the probe contract this is recorded as
**accepted with geometric change**; this STEP round trip is not qualified as
exact transport.

R1.13 accepts the box-bore record when exact p-curves are supplied and refuses
it during input decoding when they are omitted (`missing field 'pcurve'`).
R1.14 accepts the three tested vertex/edge tolerances (`1e-9`, `1e-8` and
`1e-6` mm) with unchanged topology and measured geometry. Their full results
are kept in `extended-vocabulary-0.52.0.json`.

R1.9 is a quarter-bend tube represented by one rational tensor-product torus
patch and two planar end caps. SolidCraft accepts a closed three-face body
(one `other` carrier and two planes); all six face/edge selections resolve
once, recomputation reports zero errors, and save/reopen preserves topology
and volume. The independent exact formulae are `20*pi^2` mm³ and
`20*pi^2 + 8*pi` mm²; direct-record measures agree to floating-point
precision. FreeCAD/OCCT reads the host STEP as a valid one-solid, one-shell
three-face body, but the STEP measures differ by `3.68e-4` in volume and
`1.83e-4` in area relative to the exact torus. This is accepted direct-record
geometry with a **geometrically changed STEP export**, not exact torus
transport.

R1.10 is a closed conical frustum with one rational tensor-product ruled side
and two planar caps (radii 5 and 2 mm, height 4 mm). SolidCraft accepts a
closed three-face body with 3 edges and 2 vertices; the direct-record
measurements match the analytic `52*pi` mm³ volume and `64*pi` mm² area.
All six face/edge selections resolve once, recomputation reports zero errors,
and save/reopen preserves topology and volume. FreeCAD/OCCT reads a valid
one-solid, one-shell STEP with the same counts and exact measures to the
reported precision.

R1.11 is a spherical octant represented by a regular stereographic rational
tensor surface trimmed by exact p-curves, plus three planar quarter-disk
faces. This avoids a collapsed pole edge. SolidCraft accepts a closed body
with 4 faces, 6 edges and 4 vertices; direct measures match `125*pi/6` mm³
and `125*pi/4` mm². All 10 selections resolve once, recomputation has zero
errors, and save/reopen preserves topology and volume. FreeCAD/OCCT reads one
valid solid and shell with the same counts, but the STEP measures differ by
`2.42e-7` in volume and `1.14e-7` in area relative, so transport is recorded
as geometrically changed.

R1.12 has not been measured on 0.52.0. R2 S1 is exploratory only and is not
included in this vocabulary matrix. No conclusion about full record
vocabulary coverage or reference identity follows from these completed cases.
