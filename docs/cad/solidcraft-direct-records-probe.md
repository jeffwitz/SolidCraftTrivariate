# SolidCraft direct-record transport probe

**Kind:** capability integration probe (not a production operator capability).
**Host:** SolidCraft 0.51.2, upstream revision
`765f26e0d1fc7c66a0d03ea2dae28ee3b65270b8`.
**Reproduction:** [tests/solidcraft_direct_records/README.md](../../tests/solidcraft_direct_records/README.md).

## Result

A synthetic closed cube entered a blank SolidCraft design through
`timeline.add` as `type: "import"`, with an empty STEP payload and inline
`ImportRecords`. SolidCraft exposed the six input faces and twelve input edges
in record order, accepted face and edge selection by index, and completed
`timeline.compute_all` with zero errors. The record topology was edited to a
uniformly doubled cube; face areas changed from 1 to 4 mm² and edge lengths
from 1 to 2 mm. Undo restored the original areas, redo restored the doubled
geometry. Save/reopen retained the record data, indices, generated host names
and tested selections.

The probe therefore establishes that **STEP is not required for live geometry
transport into SolidCraft**. It does not yet connect the kernel's audited
V-rep or a real `DesignTopologyMap` to the host.

## Identity contract exercised

The synthetic sidecar maps

```text
(host_feature_id, SHA-256(canonical ImportRecords), record index)
    -> (operation_id, role, sketch_entity_id)
```

The map uses records read back through SolidCraft's own serialized timeline,
because integral-valued floating-point fields may be normalized on read/write.
The host returns names such as `F1:face:1` and
`F1:face:1|F1:face:5`; these are verified as host selection handles in this
probe, not treated as semantic identities. Semantic identity lives in the
sidecar map.

## Qualification boundary

Only a planar synthetic cube and a topology-preserving uniform scale edit were
tested. The probe does not qualify curved faces, operation-derived lineage,
face splitting or reordering, or a kernel-produced design B-rep. The direct
transport route is viable; design-B-rep generation and lifecycle identity
remain open kernel/plugin work. The parallel STEP importer still drops
semantic face labels and remains unsuitable as the live selection route, while
STEP remains the portable export format.
