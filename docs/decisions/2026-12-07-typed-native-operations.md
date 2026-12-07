# Decision: typed native operations in the native history (S4.2)

Date: 2026-12-07. Status: **approved by the owner** (brief "Clôture S3 et
poursuite S4", 2026-12-07: "J'approuve l'extension du modèle paramétrique
aux opérations topologiques", additive extension of `native_feature_v1`
preferred). This record states the contract as implemented on branch
`claude/s42-typed-history`.
Amends: `2026-12-07-native-history-storage.md` (D-S3.1 to D-S3.3, D9).
Unchanged: D3 storage (immutable sidecar revisions addressed by digest,
flat names), identity claims, the reference `native_feature_ref_v1`.

## Model

A native feature is a base section (planner, built once) and an ordered
list of **typed operations**:

```
enum NativeOperation {
    CapTreatment { selection: NativeCapSelection, operation: EdgeOperation },
    ThroughCut   { request: ThroughCutRequest },
}
```

An operation is never assumed to be a fillet or chamfer. Each recorded edit
carries, independently:

- the **engine** that built its state: `native_parent_edit` (existing
  parents deformed in place), `native_topology_edit` (local replacement of
  parents required by a topological change), `section_rebuild` (complete
  rebuild, reported, D-S3.2 and D10);
- the **partition change**: `unchanged`, `local_replacement`,
  `repartitioned`;
- the **provenance**: `changed` (new or edited parents) and `deleted`
  (parents of the operand that no longer exist). They are results; they are
  never used as geometric inputs of a replay.

## Through cut request (persisted definition)

Enough to replay the cut after save without the host interface:

| Field | Content |
|---|---|
| `sketch_feature` | host sketch feature id (dependency, provenance) |
| `entities` | host sketch entity ids of the profile |
| `profile` | `{kind: circle, centre: [q, q], radius: q}`, exact rationals (`{numerator, denominator}` as decimal strings) in the section frame of the native body, quantized host input (`QUANTUM`) |
| `plane` | `{kind: cap, cap: end|start}`: the cap plane the sketch lies on (its outward normal is `+z` for `end`, `-z` for `start` in the section frame) |
| `direction` | `into_material` |
| `extent` | `through_all` |
| `hole` | semantic identity of the created hole: `contour` (design feature `feature/<contour>/wall`), `operation_id`, `entity` (lineage of the wall) |

Replay re-resolves the cut on each state: the parent whose section contains
the circle is found again; if a replaced earlier operation moved that parent
(or the circle no longer fits one untreated parent), the replay refuses and
the whole transaction is refused (history and host reference unchanged).

## Persistence: additive discriminant in `native_feature_v1`

Decision: **additive extension**, no schema revision. Every edit written now
has an explicit `kind` (`cap_treatment` or `through_cut`), `engine`,
`partition_change`, `changed` and `deleted`. A cap edit written by S3 has
the exact key set `{wall_feature, cap, operation, engine, changed}` and no
`kind`; it is read as a cap treatment, with `partition_change` taken from
its engine (the rule S3 used to report it) and `deleted` empty (S3 cap edits
delete no parent). This is a local read adaptation only: no geometric
migration, no second implementation, no ambiguous convention (the key sets
are exact and disjoint), so a revised schema is not needed (D7 would allow
one). Unknown `kind`, engine, partition change, profile, plane, direction or
extent values are refused.

## Rebuild and fallback

The section path rebuilds cap treatments only. A definition containing a
through cut is not rebuilt by it: a later cap edit that folds on the native
partition is refused (not rebuilt), and the D10 fallback for cuts is not
implemented yet. Both are reported refusals, never silent.

## Host

The plugin reports a cut as `edit_engine = native_topology_edit`,
`partition_change = local_replacement`, with the deleted and created
parents. It never uses a SolidCraft Boolean to build the native body.
