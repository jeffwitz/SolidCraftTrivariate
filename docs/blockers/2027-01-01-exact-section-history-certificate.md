# Blocker · Exact section-to-history correspondence

**Kind: Capability. Status: active.** No production implementation or host
integration is admitted. PR #424 remains the section-to-body assembly stage.

## What was attempted

The first Rust prototype parsed the supported SolidCraft timeline, classified
every supplied block/layer cell with exact rational predicates and Bernstein
subdivision, and checked one interior witness for each additive source loop.
It also derived and certified the occupied section contours before building a
body. `cargo check --offline --locked --profile iter` passed for this prototype.

The approach is not a complete correspondence proof. The counterexample in
[`tests/counterexamples/section_history/half_stock`](../../tests/counterexamples/section_history/half_stock/README.md)
has one section cell covering half of an additive stock rectangle. Every point
of the section cell has the expected material, and the stock-centre witness is
inside the cell, but half of the source stock lies outside the section. A local
cell check plus one source witness can therefore accept a false body.

The adaptive cell proof also remained active for several minutes on one
fixture test. That experiment was interrupted; it has no pass/fail result. The
static check passed, but no runtime qualification was completed.

## Obstruction

The current tests establish only section-to-history inclusion over supplied
cells and a small set of witnesses. They do not prove history-to-section
coverage. A source component may extend outside the entire block complex, or a
small omitted component may lie in a hole of the section. Source-loop
membership samples cannot distinguish these cases in general. A tolerance
allowance around a source curve also does not by itself prove that the
corresponding section boundary is within that allowance.

## Options to resume

1. Build a bidirectional exact boundary/coverage certificate. Derive the
   effective final history boundary after ordered add/cut operations, then
   certify both directed curve enclosures and the winding/material state of
   every component and hole.
2. Use a certified exact arrangement of source curves and section boundaries,
   classify each arrangement cell under both representations, and bound the
   unmatched cells by the owner-approved local tolerance.

Either path must refuse or return `indeterminate` when topology, boundary
matching, or the tolerance envelope is not proved. Do not retain the current
local-witness result as `certified`, and do not route it into SolidCraft or
FieldCraft.

## Owner input

No new product decision is required to continue: the approved relative
rounded-planar tolerance remains `10^-6` of local curve size. A reviewer should
choose one of the proof constructions above before implementation resumes;
performance can be optimized only after the soundness argument is complete.
