# Blocker: closed circular rim volume reconstruction

**Kind:** Capability blocker
**Audited revision:** `03f2ef9ecd2b55d8229b12fbd8d724eb3b9107c2`
**Scope:** a native fillet on a geometrically classified closed circular cap/bore crease.

**Update on `luna/collapsed-corners`:** collapsed-face incidence, corner
preparation, exact cut propagation, an exact swept polar-tile primitive and a
four-sector orthogonal chamfer/fillet mitre witness now exist. The witness is
audited and tested, but remains test-only; the generic local replacement
constructor and whole-model operation are still missing. This note describes
that remaining production blocker, not a strict-Jacobian or IGA restriction.

## Available interfaces

- `edge_ops::local_edge_span::selection::resolve_design_chain_spans` returns
  the ordered shell-edge chain and, for each segment, the exact incident
  `BlockEdgeSpan` records with orientation. It does not construct replacement
  blocks or treatment-face lineage.
- `mapped_cut_propagation::propagate_exact_cuts` propagates rational
  isoparametric cuts through admitted conforming interfaces and returns the
  subdivided block list plus source-to-child and boundary-child maps. It does
  not replace a child control net or rebuild the boundary shell and lineage.
- `local_edge_span_profile::construct_local_edge_profile` returns a planar
  rational profile. The branch now also has an exact swept polar-tile
  primitive, but it does not yet replace edge-adjacent spans in a body or form
  a closed treatment band in the original complex.
- `spatial_certificate::certify_cap_contact` and the boundary-rail
  certification routines qualify restricted map cases. There is no complete
  post-edit audit here that proves modified interface traces, shell closure,
  material coverage and volume for a reconstructed rim.
- `edge_ops::request::treat_edges` resolves the selection, then returns
  `SectionPlannerRefused` because the complete local volume reconstruction
  and rail-aware solid audit are unavailable.

## Reproducible obstruction

The circular-rim request can be classified as a closed C chain and its edge
spans can be resolved. `propagate_exact_cuts` can split the incident complex,
but its input cuts are parameter coordinates, not physical distances. On the
curved Coons collar around a bore, a requested radial setback does not in
general correspond to a constant parameter value. No exact inverse from
physical radial distance to the collar parameter is provided. A z cut can
create a cap band but does not construct the radial contact trace.

A toroidal surface made from the circular source arc and the exact meridional
conic would provide the desired new boundary. The polar-tile primitive and
mitre witness demonstrate a local swept map, but do not determine every other
face of a replacement volume in a general operand. Those faces must match,
coefficient for coefficient, the unchanged cap, bore wall, split collar and
neighboring sectors. There is still no generic replacement-net operation or
complete child-face trace map for that reconstruction. Consequently,
propagating cuts and adding a torus alone cannot establish a closed conforming
solid.

The missing step is therefore explicit: **reconstruct each edge-adjacent
corner volume with all shared traces constructed once and copied to its
neighbor**, then prove geometric validity with a construction-specific
no-fold/injectivity argument and run a whole-complex audit of exact interfaces,
shell closure, orientation, material coverage and volume. D4 does not require
the singular set to be only a contact rail or require a strict positive
Jacobian on the closed domain. Until these operations exist, returning
`Accepted` from this case
would be unsupported. The current atomic typed refusal is the correct outcome.

## Minimal implementation prerequisites

1. A physical-setback-to-parameter solver for the admitted collar class, with
   an exact result or a certified bounded approximation and a typed refusal.
2. A generic local block-net replacement API that takes the target block,
   replacement boundary traces and their semantic owners, and derives the
   interior controls without changing any externally shared trace.
3. A whole-complex post-edit audit that checks every interface, boundary
   coedge incidence, declared singular locus, material coverage and volume.
4. An independent volume oracle for the circular rim and a test that proves
   the selected closed chain remains closed after replacement in the operand.

This note does not qualify general NURBS rims, open chains, concave edges,
chamfers, or SolidCraft acceptance.
