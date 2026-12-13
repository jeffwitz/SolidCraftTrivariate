# Composed volumes for shape control

**Experimental Rust capability.** A borrowed native body G and one or more
physical deformation envelopes H define Hₙ(…H₁(G(u))…). This follows the
distinction between shape control and field support in
[Guerder, ch. 4, pp. 84–90](https://theses.hal.science/tel-03859679/document#page=85).
The Q2 field belongs to the underlying solid. There are no cut cells here.

## Contract

Start with an audited native body. Each envelope is x + d(x) on an
axis-aligned physical box. Specify the box endpoints and displacement controls
in integer QUANTUM units (nm), w fastest. Each axis has polynomial Bernstein
degree 1–3. The same chain applies to every parent. This preserves existing
coincident traces, including partial interfaces, without introducing knots.
No independent per-parent warps are admitted. Source closure, material
coverage and non-overlap are prerequisites. The constructor checks structure,
orientation and positive weights. It does not repair invalid source geometry.

For a box length L along axis i, each control difference Δ along that axis
must satisfy pᵢ ‖Δ‖₁ < L. These are the derivative control bounds, so convexity
gives a uniform bound q < 1 on the induced 1-norm of Dd. Integration on a
segment bounds physical distances above and below by factors 1+q and 1−q.
I+t Dd is invertible for 0 ≤ t ≤ 1 and its determinant remains positive.
Source control hulls plus accumulated coordinate-wise displacement intervals
must fit inside every incoming box. Bounds use integer arithmetic. This is
sufficient and conservative. Failure does not establish a fold. In particular
a large rigid rotation may fail. Evaluation uses binary64 and refuses points
outside the box without clipping. Leave headroom for rounding at box limits.

Each invertible outer derivative preserves rank, and its determinant is bounded
above and away from zero on the compact box. Thus the original determinant
vanishing orders and integrability of admitted physical gradients persist.
No conditioning or quadrature accuracy guarantee follows. Use the existing
Gauss/Duffy policy and check order sensitivity for the particular job.

## Metric and analysis

The affine test compares all first control differences in each direction.
For constant derivatives, the exact Gram matrix distinguishes rigid motions,
similarities (with squared scale), and other affine maps. A free-form map can
change curvature despite smooth matching. Call require_rigid when physical
lengths must be preserved everywhere. It conservatively requires every layer
to be rigid. A local constant-radius construction requires additional evidence.

Use volume_composition::Envelope::new, ComposedBody::new, then span(parent,
index).evaluate(uvw) for a local extracted span. For a mechanical job call
mechanical_job::solve_composed_body with the borrowed view and an existing
solidcraft_mechanical_job_v1 job. Only certified h0 polynomial Q2 C0 with
automatic quadrature is exposed. Physical gradients and surface measures
use the pushed-forward tangents. Tractions are prescribed in world axes.
Feature selections travel with the source. Plane filters require the coordinate
axis to be unchanged by every layer, even if a particular plane is stationary.

The experimental output identifies rust-composed. Coefficients require the
same in-memory view for interpretation. Do not feed them to a viewer using
the original body alone. No document, plugin, STEP or solver default changes.

## Reproduction

```sh
cargo test --profile iter --locked --test composed_volume -- --nocapture
cargo test --profile iter --locked --lib mechanical_job::polynomial
```

Seed 0x9fe0a773 exercises 60 translated, scaled and axis-permuted quadratic
envelopes against analytic positions and tangents. Near misses include a
collapsed derivative, incomplete lattice, insufficient enclosure, moved plane
selector and one-quantum loss of affinity. The native compact pocket history
checks an oriented fillet interface through its rail, an independently
materialized anisotropic stretch, nonlinear shear and its inverse, and a
polynomial warp anchored on six exterior planes. The three-point circumradius
is a counterexample to automatic radius preservation, not a local curvature
certificate. Tests report engineering diagnostics, not a convergence study.
