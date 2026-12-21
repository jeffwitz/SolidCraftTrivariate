# U0-E — Deform before changing topology

Kind: Capability. **Approved by the owner, 2026-12-21.** This governs
changes of dimensions of existing native operations, not the addition or
removal of design features. It complements [U0](2026-12-20-single-compiled-volume.md),
[D6](2026-12-01-native-nurbs-parents.md) and [D8](2026-12-05-planner-treatment-supports.md).

**Treat a dimensional edit first as a deformation of the existing
trivariate complex. Change topology only when the requested geometry and
the applicable map regularity requirements cannot be met with the existing
connectivity.**

## Decision procedure

1. Start from the audited revision and the full edited definition. Keep the
   prescribed dimensions, targets, design identities, user constraints and
   protected traces. On initial construction, reserve treatment supports and
   consider the intended range of edits where known. This is not a guarantee
   over an untested interval.
2. Move the controls, contacts and automatic guides together. Adapt the
   neighbouring cells, including spacing along the edge, before considering
   a new partition. A full replay may compute this deformation; the invariant
   is the resulting correspondence, not how much code ran.
3. Check logical parent contacts and fine connectivity **separately**. Verify
   the correspondence of cell types, oriented interfaces, boundary owners and
   construction roles. Equal counts are insufficient. Moving controls is not
   rewiring; adding a repeated span changes the fine partition even if no
   logical parent splits. Temporary proof or integration cuts do neither.
4. Revalidate the actual material, closure, interfaces, approximation bounds
   and map regularity under the selected capability. Respect declared
   singularities under [D4](2026-11-30-cad-first-singular-geometry.md).
   Qualify the field and integration separately. A correspondence alone
   authorizes no reuse of numerical data; verify each dependency.

## If preservation fails

A bad candidate, an inconclusive bound, a budget limit, or a more convenient
solver layout is not evidence that the topology must change. Without a
justified alternative, report the obstruction or indeterminate result and
leave the previous revision byte-identical. Never alter the dimension,
weaken a certificate or silently switch constructors.

Only a capability admitting a justified change may repartition. Record the
geometric or regularity obstruction for the admitted class, the affected
region, old-to-new lineage and changed incidence. Keep unaffected supports,
revalidate the entire result and invalidate dependent certificates and
analysis data. A local change must not silently become global propagation.

## Implementation boundary

The [protected outer round](../capabilities/protected-rim-layout.md) enforces
preservation or atomic refusal for radius-only edits. It has **no** automatic
repartition path. This decision sets the rule for dimensional editors; it
does not certify other edit classes, retroactively change stored revisions,
or extend legacy reconstruction permissions to new operators. Existing
reported rebuilds are not evidence of topology preservation.
