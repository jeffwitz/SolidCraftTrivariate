# U0 — One compiled trivariate per design revision

Kind: Capability. **Approved by the owner, 2026-12-20.** Amends
[D6](2026-12-01-native-nurbs-parents.md) for migrated constructors. It does
not change [D4](2026-11-30-cad-first-singular-geometry.md), approve a new
wire format or relax the host, approximation, or verification contracts.

## Authority

The complete ordered parametric definition is the design authority. Compile
one certified native volume from that definition and a geometry policy. That
volume, not a second fit of the design, is the geometric authority of the
revision for display, exchange, physical measures and analysis. Storing both
the definition and the materialized revision is intentional. Replaying a
revision to verify its certificates is not permission to use a different
atlas for analysis. On mismatch refuse; never solve a prefix.

Preserve D6's distinction between logical parents, knot spans, temporary
extractions and semantic boundary regions. Global planning may select the
parents for the final material rather than freeze the partition of the first
operation. Preserve design identities, supports, source intervals, orientation
and operations. A topology change is explicit. Never promote integration
cells to persistent volumes just because the solver wants them. An
incremental implementation may reuse parents and proofs only with verified
unchanged dependencies and interfaces.

Prefer certified regular maps among geometrically admissible constructions.
Distinguish material coverage, map regularity and suitability of the actual
field and quadrature. Failure to certify a regular atlas is **not** a proof
of invalid material. Geometry does not depend on material law, loads, field,
order, refinement or job limits. Budget may refuse a view, never influence
which solid was built. Fields, including immersion as a control, are derived;
no requirement to use geometry basis functions for displacement.

[U0-M](2026-12-26-iga-treatment-cells.md) clarifies the scope of local
analysis volumes at treated edges. They belong to the meshing recipe
and must derive from the certified design revision.

## Dimensional edits

[U0-E](2026-12-21-deform-before-repartition.md) governs changes to existing
dimensions. Global planning at first construction does not grant permission
to select a different topology at every edit. Replaying all operations and
preserving the existing connectivity are compatible.

## Migration, not a blanket switch

[U0-R](2026-12-21-rust-production.md) requires Rust for delivery. Python
experiments are not a production dependency after migration. This does not
waive the retirement gates below.

Start with [straight sweeps](../capabilities/canonical-sweeps.md). Admit
classes by geometric predicates. Keep the existing route for unmigrated
classes. Before retiring a class's old path require independent material and
mechanics checks, STEP and host presentation, selection lineage across edits,
save/reopen and undo/redo, refusals, and regeneration resource evidence under
a frozen protocol. Never silently change engine on an edit of a compiled
revision. No change to old research controls or published measurements.

Next extend station/contour planning, then crossing families and treatments,
then justified mixed topology, incremental dependency invalidation and
retirement of superseded paths. Generalized crossing coverage and edit cost
are open questions. Defer new hierarchical field development in this series.
