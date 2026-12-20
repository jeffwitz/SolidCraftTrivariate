# Recipe annulus — certified through sweep (S1–2, offline capability)

**Interface.** `analysis_annulus::plan(Request)` constructs a disposable
analysis view. Input: identified stock and removal, a CCW strictly convex
affine outer polygon with one equal-weight line per edge, a single through
opening with oriented [original NURBS rails](analysis-rails.md) in either
sense, positive height, axial count, interior radial fraction, speed and
κ₂ caps and chart/element budgets. Coordinates are in the oriented sketch
frame. Carry that proper orthonormal frame into space; rotation, translation
and common length scaling do not change the kappa or correspondence tests.
`examples/recipe_annulus.rs` is a readback for the integral-height,
untreated through subset of existing base recipes. It rejects extra edits,
other operations and partial depths; no automatic stripping of a history.
The caller must supply protected events explicitly via the Rust API. No
cut, material or contact interface is inferred from spatial proximity.

## Design and proofs

1. Apply S0, then try two through eight equal local parameter subintervals
   per chart, in order, within the supplied budget. This is sizing of the
   **analysis** view, not a division of logical parents. Reverse the sequence
   and each net together when needed. Use the mean of the starts as the fan
   centre. Require the projected inner controls strictly inside all outer
   edges. In each sector all earlier/later control pairs have strictly
   positive cross product relative to the centre. This puts them in a
   wedge narrower than π. For `R = X - cW`, the paired terms of `R × R'`
   have factors `(j-i) B_i B_j / (t(1-t))` for i<j, with positive one-sided
   endpoint limits for adjacent end pairs. Thus each polar angle increases
   strictly. Exactly one upward crossing of the reference ray proves the
   closed opening is simple and winds once. This is sufficient, not necessary.
2. Match each stock corner to its nearest forward ray by exact angle order;
   require different spokes in cyclic order. Intersect intermediate rays
   with the assigned side, then try equal outside spacing if necessary.
   Reject non-increasing intervals. No angular station is obtained by
   silently moving a sketch vertex or rounding an intersection. This is a
   two-layer interpolated front, **not** a constant-distance offset or medial
   axis. Break it at the requested radial fraction. Prefer the first fully
   proved candidate. This avoids inherited synchronized micro-arcs but
   does not promise optimality or topology invariance across template changes.
3. For inner `A=X/W`, outer affine `B`, normalize each inner homogeneous
   endpoint to unit weight by constant scaling or an exact positive linear
   gauge. Elevate as needed to store `A` and `(BW,W)` in the same angular
   degree. Each layer has the form `F(r,t,z)=((1-r)A₀(t)+rA₁(t),z₀+hz)`.
   Radial and axial degree two by elevation, genuinely curved where the
   angular boundary is curved. Record actual degree, not a promise of Q2
   trace compatibility. No adjustment of any physical boundary.
4. [Closed-cell proof](../../src/exact/sweep.rs): write both planar columns
   with denominator W² at one common Bernstein degree. Take the radial
   column hull R and the union hull T of both tangential endpoint columns
   (affine in r). All denominator controls are positive by construction.
   With `d=min(R_i × T_j)>0`, `f=max |R_i|² + max |T_j|²`, the full map
   has `det J ≥ h d` and `κ₂² ≤ (f+h²)(h⁻²+f/d²)` by the Frobenius norms
   of J and its inverse. Subdivide **coefficients** in t at most eight
   times, keeping derivatives on the original unit cube. These leaves are
   not elements. Each axial translate reuses its proved planar columns.
5. Connectivity is the product of a radial interval, cyclic chain and axial
   interval. Exact same homogeneous nets, no swap, opposite induced face
   orientations; verify all pairs including the closing seam. In section,
   each sector is locally orientation preserving, and along a shared spoke
   the two sectors lie locally on opposite sides by the positive end
   determinants. The unsplit radial strip has no interior vertices; a layer
   break is its exact restriction. Thus the glued open annulus is a local
   homeomorphism. Its degree off the two simple boundary loops is the
   winding of the outer polygon minus that of the opening: one in material,
   zero elsewhere. All preimages contribute +1. Openness excludes an
   interior point mapping to either boundary. Hence no overlap or gap;
   the positive straight extrusion gives the 3D result. A numerical volume
   alone cannot replace this proof.

## Readback and limits

`Mesh` retains both S0 cycles. A sector identifies the inner entity and chart,
its **oriented** chart interval, and the outer entity and interval. On r=0
follow the removal, r=1 the stock; both cap restrictions belong to the stock
at z=0 and z=height. Face continuity lower bounds by logical side: axial and
radial are restrictions of one analytic map after restoring interval lengths;
angular joins C⁰ only unless separately proved. No inferred U-spline or
physical gradient claim. Geometry valid and maps regular for returned cases;
analysis admissibility **deferred**. The C⁰ field qualification is later.

Nonpositive dimensions, invalid rails, incompatible outer topology,
uncertified winding, ordering, determinant, quality, correspondence or
resource exhaustion refuse before returning any mesh. Insufficient proof
is not an impossibility result. Do not retry by weakening the user request.
Seeded proof and motion tests: `cargo test --locked --offline --release --test analysis_annulus`.
See [J1 freeze](../results/recipe-annulus-protocol.md) for the numerical vetoes.
