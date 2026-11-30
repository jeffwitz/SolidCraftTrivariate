# D4: geometric validity takes priority over parameter regularity

**Status:** approved by the owner on 2026-11-30.
**Supersedes:** the rail-only CAD singularity restriction in D4 and the
analysis-first wording in `2026-11-29-singular-iga-admissibility.md`.

## Decision

Chamfer and fillet construction is a CAD geometry task first. A parameter-map
singularity does not by itself invalidate a construction. In particular,
collapsed control rows, collapsed rails, degenerate parameter edges or faces,
and other declared singularities on the parameter-domain boundary are allowed
when the represented physical solid is valid. Admissible singular sets are not
limited in advance to contact rails. The Jacobian is not required to be
strictly positive on the entire closed parameter domain.

Every accepted construction must still establish the geometric properties it
claims:

- the boundary matches the ideal treatment exactly or within its certified
  geometric error bound;
- interfaces have identical shared traces, the shell is closed, and every
  material region is covered exactly once;
- the map does not fold over, reverse orientation in the material interior,
  self-intersect, or create volumetric overlap;
- design-face and edge lineage is retained or updated explicitly.

Use a proof appropriate to the construction. Exact control-net identities,
constructive decompositions, monotone/radial arguments and non-overlapping
coverage proofs are valid routes. A strict positive-Jacobian certificate is
useful when available, but failure or indeterminacy of that certificate alone
does not reject a geometrically valid boundary-singular construction. Sampling
alone never proves geometric validity.

## Analysis scope

Analysis admissibility remains a separate property and is deferred for this
work. Do not gate CAD construction on field-space regularity, singular
quadrature, stiffness integrability or a reconstructed regular IGA map. Record
the singular locus and mark analysis qualification `deferred` or `unresolved`.
This decision does not claim that every singular parameterization is suitable
for simulation; a later analysis task may qualify it, rebuild a local
representation, or refuse it.

## Construction selection

Among physically valid candidates, prefer preservation of existing supports
and fewer logical volumes. Span count and control-net size may be considered
as geometric-representation costs. Analysis cost is diagnostic only in this
phase; do not add volumes or repartition solely to improve a deferred solver.

## Scope and implementation effect

This decision applies to `AGENTS.md` section 5, D4 in `docs/STATUS.md`, and
the active edge-treatment, design-B-rep and collapsed-corner contracts. It
does not weaken shell closure, exact interface conformity, geometric error
bounds, injectivity/no-fold requirements, material coverage or provenance.
