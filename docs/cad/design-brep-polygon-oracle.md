# Independent polygonal design-topology oracle

**Kind:** Capability oracle specification. **Status:** Frozen input and rules; expected values are checked by the independent script in `tests/references/design_brep_polygon_oracle.py`.

## Scope

The positive oracle covers only explicit `sketch_layers_v2` inputs with a single connected extrusion, simple pairwise-disjoint polygon loops, one operation per cut loop, no touching/overlap/partial-face intersections, and one floor region per blind pocket. Its frozen fixtures include an empty prism, a through-hole, a top-open blind pocket, and a body with two through-holes plus one blind pocket. Every segment and operation ID is authored in the fixture; none is synthesized from geometry.

The legacy polygon corpora are inventoried separately. Their v1 schemas provide vertices and loop/feature labels but do not provide stable operation IDs and per-directed-segment `entity_ids`. Their geometric topology may be measurable, but semantic design topology is therefore expected to refuse with `LineageUnavailable`. The oracle does not upgrade these recipes by assigning IDs from coordinates or ordinals.

## Derivation rules

For outer loop with `m` entities, cut loops with `n_i` entities, `T` through loops and `B` top-open blind pockets, under the restricted topology above:

- faces: `2 + m + sum(n_i) + B`;
- edges: `3 * (m + sum(n_i))`;
- vertices: `2 * (m + sum(n_i))`;
- inner loops: `2*T + B`; shell count 1; genus `T`.

The Euler check is `V - E + F - R = 2(1-G)`. Per-edge length groups are derived from the source vertices with exact integer/rational arithmetic. Volumes and boundary areas use polygon shoelace area and perimeter formulas; the fixtures use orthogonal integer segments so all published lengths are rational integers. The expected face lineage is derived directly from the frozen v2 IDs: cap start/end from the base operation, one lateral face per outer entity, one wall per cut entity (`through_wall` or `pocket_wall`), and one floor per blind pocket region.

## Coverage inventory

`tests/solidcraft_direct_records/polygon_topology_manifest.json` is the machine-readable frozen manifest. It inventories 111 legacy cases across five corpora and defines four explicit v2 positive fixtures. Geometry families whose recipe schemas do not give explicit directed sketch entities remain outside positive semantic-lineage coverage; this includes circular-bore, orthogonal feature-program, NURBS, Boolean arrangement and multi-support recipes unless they are extended by a separately approved explicit lineage contract.

The host encoding of periodic seams, face/edge record ordering, and whether host records preserve the canonical semantic identities remains unresolved by this oracle. Those questions are measured only by Luna-F's host probes. This file makes no claims about SolidCraft `ImportRecords` acceptance.
