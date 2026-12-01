# Multiblock J1: original fold and geometric resolution

Date: 2026-12-01  
Branch: `luna/edge-multiblock`  
Reproducer commit: `95c9313e8ecee348dc0beda213405278e8c50c88`

## Resolution on the repair branch

The J1 construction is repaired on `codex/fix-edge-multiblock-j1`, based on
`8786848`. Central tiles keep their source longitudinal planes and exact
terminal-fan wedges complete the edge. Convex-sector preparation extends
through supporting layers. A stored-control certificate admits the declared
boundary singularities, including radial descendants, while the original
interior fold remains invalid. No strict-certificate threshold was changed.

The 0.25 mm fillet and chamfer, and a second 0.05 mm nonadjacent fillet on the
same perforated multiblock body, now pass native geometry, analytic volume,
replay, and independent STEP checks. See the
[correction report](../cad/edge-multiblock-j1-validation.md) for the
current generated-corpus and integration-gate results and remaining scope.
SolidCraft desktop qualification is separate and was unavailable here.

The following record describes the historical failure at the reproducer
commit; it is retained so the resolved construction defect is not confused
with an allowed boundary singularity.

## Historical reproducer

Run:

```sh
cargo test --release --test edge_treatment_multiblock multiblock_cap_edge_refuses_folded_candidate_atomically -- --exact --nocapture
```

The test builds a 40 x 40 x 12 mm `sketch_layers_v2` plate with an exact
rational circular through-bore. It selects the class-C edge between the upper
stock cap and one straight outer sketch entity. The resolved design edge has
multiple V-rep block spans. A 0.25 mm fillet request reaches the candidate
construction and is refused atomically as `CertificateNegative`; the strict
geometric certificate reports a nonpositive determinant bound on a generated
cut child (including `face0_z0_768_a0_1of2_a2_47of48`). The original operand is
byte-identical in the refusal.

## Attempts and findings

- The request now passes every resolved block span, and the constructor makes
  one global cut-closure call seeded from the first span's two exact cuts.
- Source-face provenance is transferred through `boundary_children`, and a
  polar treatment tile is prepared for each selected source span.
- Smaller fillet size and a chamfer still fail the strict geometric
  certificate. Removing contact-row recaling instead produces a non-manifold
  boundary. Neither candidate is accepted.
- The chain is open and terminates at stock vertices. The present construction
  has no qualified J1 terminal patch that closes the treatment into adjacent
  untreated faces. The current folded result must not be reclassified as an
  allowed collapsed boundary singularity: the certificate detects a negative
  Jacobian away from the declared polar rail.
- A separate test replays two nonadjacent fillets on a single-block prism. It
  is a useful baseline but does not demonstrate a second treatment on this
  multiblock body.

## Original required next construction

Add and qualify a terminal closure for the open chain (J1), or choose a
multiblock chain whose terminal junctions already have a supported closure.
The next candidate must pass the complete incidence, shell, material coverage,
geometric certificate, and independent volume checks before `treat_edges`
returns `Accepted`. The second treatment must then be applied to that same
accepted multiblock result. STEP orientation and plugin qualification remain
subsequent work.

This is a reproducible construction blocker, not a decision to weaken the
geometric audit or to treat a folded map as acceptable.
