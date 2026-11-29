# Parametric NURBS edge treatment

## Status

This is a kernel-level constructor for treating one edge of a restricted
rational swept Bezier volume. It has been exercised directly on a curved edge
from the bracket. The constructor does **not yet** produce an accepted edit
for the complete multi-block bracket: exact propagation to the neighboring
volume traces is still required. The model-level selection path rejects that
edit transactionally.

Starting revision: `d25b6b6e17f1c95b8371a9ae714298fd87861677`.

## Admitted local inputs

- One tensor Bezier volume with the selected edge degree in `1..=3`.
- Both transverse degrees are one.
- The section can be normalized exactly as a ruled sweep without raising the
  supported degree above three.
- The transverse frame is noncollapsed and orthogonal. The fixed-frame path
  uses rational identities; its sampled frame diagnostics are not presented
  as a proof for arbitrary NURBS data.
- The variable-frame path currently admits a near-circular edge with a
  constant second frame direction. It fits the circle in floating point,
  rationalizes its center and radius, then checks 257 curve stations and 65
  frame stations against the declared tolerances.

This is not an exact constant-distance offset for an arbitrary NURBS curve.
The general offset of an arbitrary NURBS curve is not generally rational NURBS.
The variable circular path therefore reports an approximation bound and
refuses candidates above `0.001 mm`.

## Construction

The constructor normalizes the source section, extracts the rational edge and
its frame, and composes a two-span local fillet or chamfer profile with those
homogeneous controls. The two spans are assembled as one tensor NURBS parent;
the operation does not create new design-volume identities.

The rational profile coefficients are first computed as exact fractions. One
common homogeneous scale is then chosen for every control in both spans. A
different projective scale at each control would change the represented
rational map. Integer output quantization reserves headroom for downstream
degree elevation and checks a control-net-derived positional bound. The
reported bound includes normalization, output quantization, and circle-fit
errors where applicable.

A zero Jacobian on a tangential contact rail is permitted by this constructor
and is not, by itself, classified as an IGA failure. The bracket regression
checks finite positions and consistent nonzero Jacobian sign at interior
sample points away from that rail. This is a sampled orientation check, not a
closed-domain injectivity certificate.

## Bracket evidence

`published_bracket_circular_nurbs_edge_accepts_fillet_and_chamfer` applies
both a `0.25 mm` fillet and a `0.25 mm` chamfer to both axial ends of the
circular NURBS edge in `elbow_east_z30_40`. It checks:

- the implicit torus or bevel equation on the generated treatment face, with
  maximum sampled residual below `0.001 mm`;
- positive homogeneous weights and successful two-span NURBS assembly;
- preservation of the remote cross-section rail within the reported bound;
- finite interior evaluations and consistent sampled orientation.

The synthetic rational quadratic sweep also passes both operations. A
deliberately nonorthogonal frame is refused.

These results qualify the isolated parent map only. They do not qualify an
edit to the complete bracket.

## Reproducible model-level blocker

`selected_bracket_nurbs_edge_is_refused_until_neighbor_traces_are_propagated`
selects the corresponding shell edge in
`docs/site/data/models/filleted-bracket.model.json` through the kernel's
`treat_model_selection` API. The local constructor returns a candidate, but
the complete-model audit correctly rejects it with:

```text
parametric edge-treatment output requires exact propagation across neighboring block faces
```

The affected original interfaces include the two elbow sectors, their axial
neighbors, and the connectors. For the tested edge the audit identifies these
five parent pairs:

| First parent | Second parent |
|---|---|
| `connector_x_14_16_z30_40` | `elbow_east_z30_40` |
| `connector_y_14_16_z30_40` | `elbow_north_z30_40` |
| `elbow_east_z10_30` | `elbow_east_z30_40` |
| `elbow_east_z30_40` | `elbow_north_z30_40` |
| `elbow_north_z10_30` | `elbow_north_z30_40` |

The missing capability is exact propagation of the newly composed face traces
through the adjacent blocks, followed by re-certification of every resulting
map and interface. The interface audit must not be bypassed or weakened: doing
so would accept a locally plausible treatment that is not yet a valid edit of
the assembled solid.

## Verification

Run the focused tests with:

```sh
cargo test --locked --offline --test nurbs_edge_treatment
```

The passing local-constructor tests and the expected model-level refusal are
separate criteria. Full-bracket fillet/chamfer support is not complete until
the latter becomes a successful, exactly conforming edit.
