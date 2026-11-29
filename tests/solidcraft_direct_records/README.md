# Direct SolidCraft ImportRecords probe

These are disposable host-integration probes, not a production design-B-rep
exporter. They verify a STEP-free route into SolidCraft 0.51.2 and record its
current identity limits.

## Run

Requirements: `python3` from the standard library, `solidcraft-cli` 0.51.2 on
`PATH`, and the `--validation each_feature` option. From the repository root:

```sh
sh tests/solidcraft_direct_records/run_probe.sh
sh tests/solidcraft_direct_records/run_shape_probes.sh
```

Generated inputs, SolidCraft responses, sidecars, saved `.sc` documents, STEP
files, FreeCAD readback and verification JSON are written under ignored
`build/solidcraft-direct-records/`. No user document is opened or modified.

## What the probe checks

`run_probe.sh` creates a closed unit-cube `ImportRecords` object and inserts it via
`timeline.add` with `type: "import"`, `step: ""` and inline `records`. No STEP
file is read. It then checks the exposed faces and edges, face/edge selection,
full recompute, an edit that doubles the cube, undo/redo, save/reopen and the
canonical record hash used by the sidecar map.

The synthetic map is keyed by `(host_feature_id, SHA-256 of SolidCraft's
canonicalized ImportRecords, record_face_index/record_edge_index)` and maps to
synthetic operation, role and sketch-entity IDs. Hashing the records read back
from SolidCraft matters because its serializer normalizes some integral-valued
floats. The observed `F1:face:index` and paired edge names are host identities;
the sidecar, not those display strings, supplies the synthetic semantic IDs.

`run_shape_probes.sh` adds the WP-R1.2–R1.5 rectangular through-hole, blind
pocket, full cylinder and circular through-bore records. It checks analytic
volume/area, topology, selection of every face and edge, recompute, save/reopen
and independent STEP readback by FreeCAD/OCCT. It also varies `face_origin`
(sequential, permuted and sparse u64 values), checks the host inspection
schemas and verifies that string values are rejected. The tracked result matrix
is `tests/solidcraft_direct_records/vocabulary.json`; the result discussion is
`docs/cad/solidcraft-records-vocabulary.md`.

These probes are not evidence for kernel-generated design lineage, general
curved carriers, topology-changing edits, face splitting/reordering, or
production persistence of semantic IDs. Those remain required before using
this path for chamfer/fillet selection. The installed host tested was
SolidCraft 0.51.2, built from upstream revision
`765f26e0d1fc7c66a0d03ea2dae28ee3b65270b8`.

The separate `run_extended_v052.sh` runner adds R1.6–R1.8, R1.13 and R1.14
without changing the 0.51.2 baseline. R1.6 and R1.8 STEP conversion differences are kept distinct from their
accepted direct-record host measurements.

## Replaying another host version

The runner accepts `SCT_DIRECT_RECORDS_VERSION`, `SCT_DIRECT_RECORDS_BUILD`,
and `SCT_DIRECT_RECORDS_MATRIX` overrides so a newer host gets a separate
output directory and matrix without replacing the 0.51.2 baseline. For
SolidCraft 0.52.0, use the command and environment recorded in
[`solidcraft-records-vocabulary-0.52.0.md`](../../docs/cad/solidcraft-records-vocabulary-0.52.0.md).
Record the executable SHA-256. Set the source revision to
`unknown/not-exposed` unless the host reports a source revision; a Rust
toolchain build hash is not a SolidCraft source revision.

The WP-R2 reference-lifecycle probe for SolidCraft 0.52.0 is
`r2_identity_probe.py`; its host observations and limits are documented in
[`solidcraft-records-identity-0.52.0.md`](../../docs/cad/solidcraft-records-identity-0.52.0.md).
