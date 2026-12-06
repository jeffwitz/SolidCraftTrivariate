# Mathematics of the kernel constructions

Kind: reference documentation (LOT 0). Companion of
[`docs/architecture/kernel-history.md`](../architecture/kernel-history.md),
which explains why each construction exists. Written on 2026-12-07 from
`main` at `d470934`. Where an existing note already proves a statement,
this page cites it and keeps its notation instead of re-deriving it.

## 0. Conventions

### 0.1 Status of each statement

Every statement on this page carries one of four labels:

| Label | Meaning |
|---|---|
| **[exact]** | An algebraic identity. It holds exactly on the quantized input, and the code computes it in exact rational or integer arithmetic. |
| **[certified]** | An inequality or bound proved by an exact procedure on the actual data (Bernstein coefficients, exact subdivision). A failed proof yields a refusal, never an acceptance. |
| **[numerical]** | A floating-point measurement (quadrature, sampling, an external CAD kernel). It is evidence, not a proof. |
| **[open]** | Not yet demonstrated, or demonstrated only on a witness that does not cover the production construction. |

"Exact" always means exact on the quantized input (`QUANTUM` = 1 nm for
straight and rational host spans; the dyadic grid 2^-10 mm for curved
polynomial host spans, see §3.4). Tolerances: `QUANTUM`, `APPROX` = 1 µm
and `host_match` in `src/tolerance.rs` (AGENTS §3.6).

### 0.2 Notation

- Parameters: `(u, v)` in the section, `w` along the height of a parent,
  `t` in `[0, 1]` the local linear parameter of one treatment span.
- Planar homogeneous map `h = (X, Y, W)`, physical point `P = (X/W, Y/W)`.
  Spatial homogeneous map `H = (X, Y, Z, W)` with `W > 0`, physical point
  `x = (X, Y, Z)/W`. Subscripts denote partial derivatives.
- Bernstein basis `B_i^n(t) = C(n, i) t^i (1 - t)^(n - i)`. A rational
  Bézier cell has integer homogeneous controls `[X, Y, Z, W]`, last
  parameter fastest (`NurbsVolume::controls`).
- Contour data of a cap treatment: horizontal size `a`, vertical size `b`
  (`a = b = r` for a circular fillet), offset `delta(t)` into the
  material, physical height `z`.
- `D = (Dx, Dy)`: displacement of the section per unit offset;
  `sigma`: localization field; `S = W sigma`.

## 1. Homogeneous volumes and the sign of the Jacobian

### 1.1 Determinant identities [exact]

Let `H = W (x, 1)` with `W > 0`. Then `H_u = W_u (x, 1) + W (x_u, 0)`;
subtracting `(W_u / W) H` from `H_u` (and likewise for `v`, `w`) does not
change a determinant that contains the row `H`, so

```
det(H_u, H_v, H_w, H) = det(W (x_u, 0), W (x_v, 0), W (x_w, 0), W (x, 1))
                      = W^4 det(x_u, x_v, x_w) = W^4 J.
```

In the plane, with `h = (X, Y, W)`, the same reduction gives
`det(h, h_u, h_v) = W^3 J_2`. Hence the sign of the Jacobian is the sign
of a polynomial `N` whose degree is `(4p - 1, 4q - 1, 4r - 1)` for a cell
of degrees `(p, q, r)` (planar: `(3p - 1, 3q - 1)`). Row order matters:
`det(H, H_u, H_v, H_w)` is `-W^4 J` (three row transpositions); the code
uses `det(H_u, H_v, H_w, H)` (`jacobian3.rs`, `certify`; contract §5).

### 1.2 Integer scaled Bernstein basis [exact]

Write `f = sum_i c_i B_i^n` as `f = sum_i c'_i t^i (1 - t)^(n - i)` with
`c'_i = C(n, i) c_i`. Since `t^i (1-t)^(n-i) * t^j (1-t)^(m-j) =
t^(i+j) (1-t)^(n+m-i-j)`, the scaled coefficients of a product are the
plain convolution of the scaled coefficients, in integers when the
controls are integers; derivatives are integer combinations too. The
binomials are positive, so the signs of `c'_i` and `c_i` agree. `N` is
therefore formed without rationals and converted to the ordinary Bernstein
form only for subdivision (`jacobian3.rs`, `Scaled`; same technique in the
former planar family certificate, `3653647`). This removed the dominant
cost in Wasm (3.6 s to 57 ms for the planar family certificate; contract
§3, P2) [numerical, timing].

### 1.3 Face-support criterion with declared rails [certified]

Let `N = sum B_ijk c_ijk` on a box `L` (a leaf of the subdivision). For a
closed face `F` of `L` (each axis fixed at its low end, its high end, or
free: 27 faces including `L` itself), the restriction of `N` to `F` is the
tensor Bernstein polynomial whose coefficients are those carried by `F`,
and every Bernstein function of `F` is strictly positive in the relative
interior of `F`. Therefore, if

1. every coefficient is nonnegative, and
2. every face `F` not contained in a declared rail carries a strictly
   positive coefficient,

then `N > 0` on the relative interior of every such face. The relative
interiors of the 27 faces partition the closed box, so `N > 0` on `L`
minus the rails and `N >= 0` on the rails. The certificate
(`jacobian3::certify`) applies this to the leaves of at most
`MAX_DEPTH = 4` exact halvings (axes cycled); a negative coefficient at a
leaf corner is a negative value of `N` and refuses the cell exactly.

A **rail** is a face fixed on two or three axes, given as
`[Option<bool>; 3]`. Rails are *declared by the construction* (fillet
contact rail, cell corners on the treated contour at the cap, vertical
rails over flat section corners), never discovered from the data. The
criterion admits zeros of any order on a rail, including where two rails
meet.

Before the exact proof, a floating evaluation at 9^3 points and at the
Greville points of negative coefficients refuses cells with a clearly
negative value [numerical, refusal only]. A refusal never needs a proof;
an acceptance always comes from the exact criterion.

### 1.4 What the certificate proves, and what it does not

The certificate proves, per Bézier cell, that the map preserves
orientation everywhere except on the declared rails: no interior fold, no
reversal. It does **not** prove global injectivity of a parent, absence
of overlap between parents, material coverage, or analysis admissibility.
See §7 for the other evidence used for those properties.

The planar certificate (`jacobian.rs::certify`) is the 2D analogue with
`N = det(h, h_u, h_v)` and a zero admitted only at one designated patch
corner (D4): a patch corner placed on an exactly smooth boundary point has
`h_u` parallel to `h_v`, so `J_2 = 0` there. Every other Bernstein
function is positive at that corner, so positivity elsewhere is proved by
the same face argument [certified].

## 2. Rational Coons maps and exact conformity

### 2.1 Homogeneous Coons patch [exact]

A ring-planner face has four sides `B(u)`, `T(u)`, `L(v)`, `R(v)` (bottom,
top, left, right), each a chain of rational Bézier pieces joined C0, in
homogeneous form. After an exact gauge (constant scales and at most one
linear weight factor per side, so that every patch corner has the *same*
homogeneous representative on its two sides; `coons.rs`, `gauge`), the
homogeneous Coons combination

```
h(u, v) = (1-v) B(u) + v T(u) + (1-u) L(v) + u R(v)
        - (1-u)(1-v) h00 - u (1-v) h10 - u v h11 - (1-u) v h01
```

restricts exactly to each side curve on the boundary of `[0, 1]^2`, so the
physical boundary of the patch is exactly the face boundary (curves stay
curves). Inside a cell (a product of the merged breakpoints of opposite
sides) every term is a polynomial of bounded degree, so each cell is one
rational Bézier net obtained by exact elevation and summation
(`coons::patch_nets`). A cell with a nonpositive weight coefficient is
refused (`section_patches_nonpositive_weight`). The extrusion over a
layer `[z0, z1]` is `(X, Y, z W, W)` with `z` linear in `w`.

Validity of a patch is not implied by the formula: every cell is certified
(§1.4, planar then spatial) [certified]; the corner sets are chosen by
floating turning angles [numerical, selection only].

### 2.2 Linearity in the side data [exact]

The Coons combination is linear in `(B, T, L, R)` once the corner terms
are expressed from the sides. Hence, for side data moved by a homogeneous
displacement `delta W D` (§3), the moved patch minus the base patch is the
Coons patch of the displacements. The cap constructions use this twice:
for `D` (moved section) and for `sigma` (§4.4). The contract required a
unit test of this linearity before relying on it (contract §4, S2); the
construction checks, at every control, that the weights of the moved and
unit patches equal the base weights, and refuses otherwise
(`cap_treatment_weights_changed`, `cap_parent.rs::grids`).

### 2.3 Integer conforming parametrization [exact]

Every part of the arrangement gets a positive integer length shared by the
two faces it separates; lengths are balanced so that opposite sides of
every patch have equal totals `T_u`, `T_v`. Breakpoints and knots are the
integer positions `k / T_u`, `k / T_v`. Across an interface the parameter
correspondence is a shift or a reflection of integers, so both sides
carry the same knots, and the closure of the knot sets under all
interface correspondences stays inside a finite integer set
(`conforming.rs`, module comment; `conforming_knots`). The lengths are
chosen from floating geometric lengths [numerical, selection]; the
resulting knots are exact.

### 2.4 Exact interface comparator [exact]

`VolumeInterface::compare` (`src/nurbs_interface.rs`) checks that two
parent sides represent the same map under an affine, separable parameter
correspondence (swap and flips): both traces are restricted to the cells
of a temporary common knot refinement, elevated to common degrees, and
compared by homogeneous cross products (`exact::projective::rational_tensor_equal`:
`X1 W2 = X2 W1` and so on as polynomials; positive weight coefficients
prove that the denominators do not vanish). Consequences:

- different knot vectors, degrees and positive polynomial gauges of the
  same map are accepted (for example the gauge `q` of §4.3);
- a different parameter-to-point map is refused even if the image surface
  is the same set (for example a rational height law against a linear one:
  difference `3b/10` at `t = 1/2`; [local cap map review](../reviews/2026-12-06-local-cap-map.md));
- trace equality proves neither injectivity nor coverage nor that the two
  interiors lie on opposite sides (module comment of `nurbs_interface.rs`).

## 3. Offsets of contour pieces

A cap treatment moves the contour into the material by `delta`. The
displacement per unit offset `D` is built on the contour, then extended to
the section by Coons (§2.2).

### 3.1 Straight pieces [exact]

For a segment with direction `d`, the unit normal towards the material is
`n = R d / |d|` (`R` a quarter turn). It is rational exactly when `|d|` is
rational; otherwise the cap treatment is refused
(`cap_treatment_irrational_edge_normal`, `native_cap_irrational_edge_normal`).
At a vertex between two straight pieces with normals `n1`, `n2` the node
displacement is the miter

```
m = (n1 + n2) / (1 + n1 . n2),     m . n1 = m . n2 = 1,
```

so the moved vertex is the exact intersection of the two offset lines
(`caps.rs::Field::displacement`). Along a piece the displacement is linear
between its nodes. Refused when `1 + n1 . n2 = 0`.

Example of the irrational case: after a vertical chamfer, a 45 degree
segment has normal `(1, -1)/sqrt(2)`, so a cap treatment of that contour is
refused today (contract §4b item 6).

### 3.2 Circular arcs [exact]

An arc span is detected from its three rational quadratic controls: the
centre `c` is the intersection of the end normals, the ends and the
mid-parameter point must be at the same squared distance `rho^2`, and
`rho` must be rational (`caps.rs::Field::new`). The offset scales the
homogeneous controls about the centre:

```
h' = h + k (h - c W),   k = s delta / rho,   s = +1 or -1 (material side).
```

The physical point becomes `c + (1 + k)(P - c)`: the image is the
concentric arc of radius `rho + s delta`, with unchanged weights and
parametrization. The construction admits `rho + s delta >= 0`
(`Field::admits`); `rho + s delta = 0` is the collapse of §6; a negative
value is refused (`cap_treatment_offset_reaches_arc_centre`). An arc whose
radius is irrational is not recognized as an arc; it then needs the
polynomial fit of §3.3, which refuses rational (unequal-weight) curves
(`cap_treatment_rational_curve_offset_unsupported`) [exact refusal].

### 3.3 Polynomial curves: certified offset directions [certified]

The unit normal of a polynomial curve is not polynomial, and exact
offsets of general curves are impossible in the fixed-partition setting
(genus-3 obstruction, [`s3-native-edge-feasibility.md`](../results/s3-native-edge-feasibility.md)).
`offset_fit.rs` replaces `n(s)` by a polynomial direction `d(s)` with
prescribed end values (the node directions shared by every part and cut
meeting there, rounded to the dyadic grid 2^-14) and interior controls on
the grid 2^-12, fitted by least squares in floating point [numerical,
fit only]. The bound is then proved exactly. With `L2 = |c'|^2`,
`g = d . R c'` and `h = d . c'`, the four polynomial inequalities on
`[0, 1]`

```
g > 0,    h^2 < eta^2 L2,    (1 - eta)^2 L2 < g^2 < (1 + eta)^2 L2,
```

are proved by Bernstein coefficients with exact subdivision (depth 12).
They say that the tangential component of `d` is at most `eta` and its
normal component lies in `[1 - eta, 1 + eta]`, so
`|d - n|^2 <= 2 eta^2`. With `eta = 7 eps / 10`, `2 eta^2 = 0.98 eps^2 <
eps^2`. The code takes `eps = APPROX / a`; the moved curve
`c + delta d` then deviates from the ideal offset `c + delta n` by at most
`delta eps <= APPROX` for `0 <= delta <= a`, pointwise at equal
parameter (module comment of `offset_fit.rs`). Degrees 3, 4, 5, 6, 7, 9,
11 are tried in order; failure is a refusal
(`cap_treatment_offset_approximation_failed`). Treated faces record
`offset_approximation {method: certified_normal_fit, bound_mm: APPROX}`.

The bound is proved on the closed interval of each part, ends included;
an end value that is a rounded miter (a sharp joint involving a curve)
must therefore itself satisfy the bound, otherwise the part is refused.

### 3.4 Host curve input [certified]

Curved polynomial host spans are rounded to the dyadic grid 2^-10 mm
(`sketch_input.rs`). By the convex hull property the curve moves by at
most the largest control displacement, `sqrt(2) 2^-11` mm (about
0.69 µm), which is checked against `APPROX`. Straight and rational spans
are quantized at `QUANTUM`. The dyadic grid keeps the exact parent nets
inside the i64 control format (contract §5).

## 4. Cap treatment maps

### 4.1 Exact profiles [exact]

On a treatment interval `[z0, z1]`, `z1 - z0 = b`, with the linear
parameter `t`, a profile is a triple of Bernstein rows `(q, p, h)` (weight,
offset numerator, height numerator) so that `delta = p / q` and
`z = h / q` (`cap_parent.rs::profile`; contract §5):

| Operation | `q` | `p` | `h` |
|---|---|---|---|
| upper fillet | `(1, 1, 2)` | `(0, 0, 2a)` | `(z0, z1, 2 z1)` |
| lower fillet | `(2, 1, 1)` | `(2a, 0, 0)` | `(2 z0, z0, z1)` |
| chamfer (upper) | `(1, 1)` | `(0, a)` | `(z0, z1)` |
| chamfer (lower) | `(1, 1)` | `(a, 0)` | `(z0, z1)` |

For the upper fillet, in power form `q = 1 + t^2`, `p = 2 a t^2`,
`h - z0 q = 2 b t`, so with `t = tan(psi / 2)`

```
delta = 2 a t^2 / (1 + t^2) = a (1 - cos psi),
z     = z0 + 2 b t / (1 + t^2) = z0 + b sin psi,       psi in [0, pi/2]:
```

an exact quarter ellipse, a quarter circle when `a = b`. The lower fillet
is the reflected profile; it ends with weight 1 at the untouched side, so
the neighbouring extrusion span keeps its linear height map (correction
`7e8bb07`, [cap strategy review](../reviews/2026-12-06-embedded-cap-strategy.md)).

### 4.2 Shared height law (superseded) [exact]

The construction of `953b2a4` used, for every point of a cap layer, the
map `(X q + W Dx p, Y q + W Dy p, W h, W q)`: the fillet's height law
`z = h / q` everywhere. Then

```
dz/dt = 2 b (1 - t^2) / (1 + t^2)^2,
```

which vanishes at `t = 1` for every `(u, v)`: the whole cap face of the
layer is a singular set of order one, and two treatments on one cap face
are coupled through one law (contract §3, P3). Superseded by §4.3.

### 4.3 Localized map, one treatment [exact]

With `z_l` the linear height of the parent and `S = W sigma`, the
treatment span is

```
F = (X q + Dx' p,  Y q + Dy' p,  W q z_l + S (h - q z_l),  W q),
```

with `(Dx', Dy') = W D` (`native_cap.rs` module comment; review
*General homogeneous form*, which writes `Dx`, `Dy` for the homogeneous
displacement). Two exact consequences:

- where `sigma = 0` and `D = 0` (protected sides, other contours),
  `F = q (X, Y, W z_l, W)`: the original linear extrusion times the
  positive gauge `q`, which the interface comparator accepts (§2.4);
- where `sigma = 1` (the treated contour), `z = h / q`: the profile of
  §4.1, and the section point is `P + delta D`.

For the straight strip `P = (L u, v)`, `sigma = 1 - u`, `L > a > 0`, the
review derives the Jacobian in closed form and its Bernstein rows; it is
positive except on the contact rail `u = 0, t = 1`, and the strip is
globally injective ([local cap map](../reviews/2026-12-06-local-cap-map.md),
*Orientation and global injectivity*; executable witnesses
`tests/localized_cap_map_proof.rs` and `scripts/check_local_cap_map.py`,
rerun on 2026-12-07: all symbolic checks pass) [exact, witness only].
For a general Coons parent the review gives the structure

```
J = z_t det(A_u, A_v) - h delta' [sigma_u det(D, A_v) + sigma_v det(A_u, D)],
A = P + delta D,   h = z_f - z_l,
```

so the planar certificate alone is insufficient; positivity in production
is established cell by cell by §1.3 [certified per cell]. A general
injectivity argument for arbitrary Coons parents is [open].

### 4.4 Several treatments in one parent [exact]

With treatment groups `g` (contours sharing one operation on one cap side),
the parent's height parameter is linear and broken at every treatment
height `cap +- b_g` (rational knots), each profile is restricted exactly to
each sub-span (`exact::polynomial::restrict_bernstein`); in a sub-span
where `g` is inactive its row is `(1, 0, z_l)`. With `Q = prod_g q_g`
(`cap_parent.rs` module comment and `span`):

```
X Q + sum_g Dx'_g p_g prod_{h != g} q_h,
Z = W Q z_l + sum_g S_g (h_g prod_{h != g} q_h - Q z_l),
W Q.
```

On a contour of `g` (`sigma_g = 1`, `sigma_h = D_h = 0` for `h != g`) this
is `prod_{h != g} q_h` times the single-treatment map of `g`, so
`z = h_g / q_g`; on every other contour the height stays linear. Hence
treatments of different contours are independent: no shared law, no
irrational knot. Consecutive spans share their joint control row exactly
(checked, `cap_treatment_span_joint`). Overlapping upper and lower
intervals are refused (`cap_treatment_layers_overlap`).

### 4.5 The localization field sigma [exact construction, range not proved]

`sigma_g` is built like `D`: translate the treated contours of `g` by one
unit along `x` with unchanged weights, take the Coons patch, subtract the
base patch; by §2.2 the result is `(W sigma_g, 0, 0)` (`caps.rs::unit_patch`).
Side data: one on the treated contour; on every other part (cuts) only the
end controls move (one if that end is on the treated contour), interior
controls stay (a straight part is degree-elevated first). Without this, a
cut with both ends on the contour would carry `sigma = 1` and make the
whole cap face of the patch singular.

*Interior bubble.* On parents with a fillet, interior controls of `S` are
replaced by `S - W/2`, sides unchanged (`cap_parent.rs::parent`). A
parent between two treated walls of one contour would otherwise have
`sigma = 1` everywhere. This forces degree at least 2 in `u` and `v`.

The review recommends `0 <= S_i <= W_i` (which gives `0 <= sigma <= 1`).
That range is not checked by the code after the bubble (not found in
`cap_parent.rs` or `native_cap.rs`); the gate is the per-cell certificate
of §1.3 [certified per cell; range property open].

### 4.6 Singular sets of the cap maps (D4) [exact location, certified elsewhere]

Declared rails (`cap_parent.rs::certify`):

1. the **contact rail** of each fillet: its treated wall at its cap, where
   the fillet surface is tangent to the cap (in the strip witness `J`
   vanishes exactly on `u = 0, t = 1`);
2. **cell corners on the treated contour at the cap** (`sigma = 1`): end
   points of a neighbouring cell's contact rail;
3. **vertical rails over flat section corners**: where the planar section
   has a patch corner on an exactly smooth boundary point (§1.4), its
   extrusion has a vertical line of zeros.

AGENTS §5 asks to record geometric validity, map regularity and analysis
admissibility separately: the treated cells are certified orientation
preserving off these rails; analysis admissibility of these singular maps
is deferred (D4, [`2026-11-30-cad-first-singular-geometry.md`](../decisions/2026-11-30-cad-first-singular-geometry.md)).

### 4.7 Volume oracles used by the tests [exact formula, numerical comparison]

For an offset `delta` of a convex polygonal contour of perimeter `P`
with mitered corners, the material area removed from the section is
`P delta + K delta^2` around a hole and `P delta - K delta^2` inside an
outline, where `K` sums `tan(theta_i / 2)` over the corners (`theta_i` the
turning angle; 1 for a right angle); a concentric arc of angle `alpha`
contributes `alpha / 2` (the reviewer's `K = 3 + pi/4` for a square
outline with one rounded vertical edge, review §5). Integrating over the
profile of §4.1 gives the removed volumes used by the tests, for a square
hole of perimeter `P` (`K = 4`):

```
fillet:  P r^2 (1 - pi/4) + 4 r^3 (5/3 - pi/2),
chamfer: P c^2 / 2 + 4 c^3 / 3,
```

since `integral_0^r delta = r^2 (1 - pi/4)` and
`integral_0^r delta^2 = r^3 (5/3 - pi/2)` for the circular profile
[exact]. The kernel volumes are computed by Gauss-Legendre quadrature of
the signed Jacobian of every extracted cell, with finite-difference
derivatives (`tests/section_patches.rs::body_volume`), and compared at
`1e-5 k^3` mm³ [numerical]. A signed volume integral cannot detect an
overlap compensated by a fold elsewhere; it complements, and does not
replace, the certificate.

## 5. Vertical fillets and chamfers (section operations)

A vertical edge treatment replaces the contour corner between two straight
sketch entities by the exact profile of `local_edge_span_profile` (an arc
for a fillet, a segment for a chamfer) and shortens both entities to the
exact contacts (`treatments.rs::treat_vertex`) [exact on the quantized
input]. The new contour is re-planned (§2). An off-grid corner is computed
in coordinates scaled by the corner denominator and the weights are scaled
back; the test `corpus_fillet_profiles_are_exact_circles` checks an exact
circle through five points of every corpus fillet [exact check]. After a
fillet the boundary is smooth at the contacts, so the planner never puts a
patch corner there (a corner on a smooth boundary point would have
`J_2 = 0`); rounded corners are split at their exact middle instead
(few-patch plan, rules 3 to 5).

## 6. Torus junction, sphere limit and the three-fillet vertex

This section keeps the notation of the reviewer note
[`three_equal_fillets_math_and_spec.md`](../reviews/2026-12-06-three-fillet-vertex/three_equal_fillets_math_and_spec.md):
`R` the vertical fillet radius, `a` the cap fillet radius, `c` the centre
of the horizontal arc of the vertical fillet, `n(phi)` the unit radial
direction, `H` the cap height, `theta` in `[0, pi/2]` the cap profile angle.

### 6.1 Torus [exact]

The cap treatment moves the vertical fillet's arc concentrically (§3.2,
with the material towards the centre, `s = -1`) by `delta = a (1 - cos
theta)` at height `z = H - a + a sin theta` (§4.1 with `psi = theta`,
`b = a`). The treated surface over the arc is therefore

```
S(phi, theta) = (c - rho(theta) n(phi),  H - a + a sin theta),
rho(theta) = R - a + a cos theta,
```

the reviewer's equation (1). For `a < R`, `rho > 0` on the closed
interval: a regular piece of torus with major radius `R - a`. The kernel's
arc parametrization is its own rational one, not the half-angle `s` of
the review; only the image is the same.

### 6.2 Sphere limit `a = R` [exact image, collapse on a declared rail]

For `a = R = r`, `rho(theta) = r cos theta` vanishes only at the boundary
`theta = pi/2`, and

```
| S - (c, H - r) |^2 = r^2 cos^2 theta + r^2 sin^2 theta = r^2:
```

the corner surface lies on the sphere of centre `(c, H - r)` and radius
`r`, tangent to the three cylinders (review §2-3). In the kernel the arc is
one side of the corner cell; at the cap (`t = 1`) the whole side maps to
the point `(c, H)`: a collapsed side, which is exactly the declared
contact rail of that cell (§4.6), so the certificate can accept it.
`Field::admits` accepts `rho + s delta = 0` for that reason (`b7ece21`).

Why the corner position matters: if a patch corner lies in the middle of
the arc, both halves of the arc lie on two adjacent sides of one cell and
both collapse to `c` at the cap. Near that corner the Coons blend is of
second order (`P - c ~ u v (...)`) and the exact certificate found a
negative coefficient at a cell corner: a true fold [exact refutation,
recorded in contract §4b item 6]. `coons::corner_sets` therefore prefers,
at equal total turning, patch corners at junctions over corners inside a
curve (`d470934`), and a single side collapses.

On the produced controls, the statement "the corner surface is the exact
sphere" follows from the exactness of the concentric offset and of the
profile; an explicit test on the controls of the produced body is [open]
(contract §4b, lot C). The kernel's corner volume agrees with the oracle
of §6.4 [numerical]. A floating evaluation of the produced `cap_fillet`
region over the arc (cube 20 mm, `R = a = 2 mm`, 21 x 21 parameter grid)
stays within about 2e-13 mm of the sphere of centre `(18, 2, 18)` and
radius 2 mm (`scripts/figures/kernel_figures.py`, figure
`three-fillet-vertex.svg`) [numerical].

### 6.3 The reviewer's octant witness [exact, not used in production]

The review gives an exact rational ball-octant volume of degrees
`(1, 2, 2)` with 18 integer homogeneous controls and Jacobian

```
J(lambda, s, t) = 4 r^3 lambda^2 (1 - t^2) / ((1 + s^2)(1 + t^2)^2),
```

positive inside and zero only on the declared parameter boundaries
`lambda = 0` and `t = 1` (review §4, equations (3)-(5)). Its independent
SymPy oracle `verify_spherical_corner.py` was rerun on 2026-12-07 (all
assertions pass). The implementation does not use this witness: the
sphere arises inside the existing ring parent (§6.2), which keeps the
neighbouring parents and interfaces unchanged.

### 6.4 Whole-cube oracle [exact formula, numerical comparison]

For a cube of side `L` and height `H` with one vertical fillet `R` and the
whole top contour treated with `a <= R` (review §5, equation (6)):

```
P = 4L - (2 - pi/2) R,   K = 3 + pi/4,
V_removed = H R^2 (1 - pi/4) + P a^2 (1 - pi/4) - K a^3 (5/3 - pi/2)   (fillet),
V_cap     = P a^2 / 2 - K a^3 / 3                                      (chamfer).
```

For `L = H = 20`, `R = a = 2`: 82.200612200851 mm³. Kernel 82.200612 mm³,
SMLib's measure of the exported STEP 82.20061220085 mm³, SMLib's own
rolling-ball fillet 82.20061220085 mm³ (contract §4b item 6) [numerical].
Test `cube_vertex_with_three_treated_edges` asserts equal radii 1 and 2
and two unequal cases in four poses against this oracle.

### 6.5 Beyond the limit `a > R` [exact refusal]

`rho` vanishes at an interior angle and changes sign: the toroidal map
reverses orientation. This needs another topology and is refused before
construction (`cap_treatment_offset_reaches_arc_centre`). Equal chamfers
(a cone apex) and partial cap contours are [open].

## 7. Scope of the evidence

| Evidence | What it establishes | What it does not establish | Where |
|---|---|---|---|
| 3D Jacobian certificate | Orientation preserved in every certified cell, off declared rails | Global injectivity, overlap between parents, coverage, analysis admissibility | `jacobian3.rs` (§1.3) |
| Planar certificate | Same for planar sections, with one D4 corner | Same limits | `jacobian.rs` |
| Interface comparator | Exact equality of the two trace maps under the declared correspondence | Injectivity, coverage, opposite interiors | `nurbs_interface.rs` (§2.4) |
| Structural validation | Every parent side is covered exactly once by interface or design rectangles; exact traces | Global material coverage | `NurbsBody::validate_structure` (`nurbs_body/validation.rs`) |
| Coverage of a planned section | Holds by construction of the arrangement; selection uses floating tangents and areas | Not certified [open] | `section_patches/mod.rs` module comment |
| Volume comparisons | Agreement of the signed volume with an analytic oracle or an external kernel | Absence of compensated folds; exact shape | `tests/section_patches.rs::body_volume`, SMLib |
| Host import (SolidCraft, SMLib) | The exported shell closes and measures the same volume in an independent kernel | Exactness; the P5 "faces turned over" warning is a known writer issue | contract §4 S1, §4b |
| Sampling | Fast refusal of folded candidates | Never an acceptance | `jacobian3::clearly_negative`, `coons::sampled_positive` |
| Certified offset fit | Deviation from the ideal offset at most `APPROX` | Exactness | `offset_fit.rs` (§3.3) |

Construction-specific injectivity arguments exist only for witnesses: the
localized strip (§4.3) and the reviewer's octant (§6.3). For the
production cap maps, global injectivity of a parent and coverage of the
material by the edited parents are argued from the construction (the
section moves by an offset that the certificate shows to be locally
orientation preserving, and the protected interfaces are unchanged) and
checked by volumes; a general proof is [open], consistent with D4's
requirement that "sampling alone never proves geometric validity".
