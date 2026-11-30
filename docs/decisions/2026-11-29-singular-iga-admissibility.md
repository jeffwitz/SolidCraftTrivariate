# Decision: qualify singular IGA maps by the actual analysis

**Status:** superseded on 2026-11-30 by
[`2026-11-30-cad-first-singular-geometry.md`](2026-11-30-cad-first-singular-geometry.md).
**Date:** 2026-11-29
**Supersedes:** the strict-positive-Jacobian-only analysis gate in D4.

## Previous decision (historical)

Keep geometric validity, map regularity and analysis admissibility as separate
properties. A zero Jacobian on a declared fillet contact rail is not by itself
a geometric rejection or proof that an IGA solve is invalid. A strict
positive-Jacobian certificate remains sufficient evidence in many settings,
but it is not a universal prerequisite for IGA.

For a singular parameter map, qualify the actual field space and bilinear
form: orientation and material coverage, the singular set/order, local
integrability of the stiffness integrand, finiteness of assembled entries,
and quadrature behavior/convergence for the requested basis. An unqualified
case remains unresolved or receives a typed refusal whose reason identifies
the missing analysis evidence. Sampling alone cannot admit the map, and
failure of a strict closed-span certificate alone cannot reject it.

CAD design export and SolidCraft display follow geometric validity and are
not gated on a strict analysis certificate. Reports must state the separate
status of map regularity and analysis qualification.

## Scope

This decision updates D4 in `docs/STATUS.md`, section 5 of `AGENTS.md`, and
the edge-treatment/design-B-rep capability contracts. It does not assert that
every singular map is admissible and does not change the accepted construction
or its geometric certificate requirements.
