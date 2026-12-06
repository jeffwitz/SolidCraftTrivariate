# Local cap-height map: exact executable witness

Kind: capability prototype. Base: `bb52166f573caf669b4f2d3fb24725d35e7f7c9b`.
This is a mathematical and interface witness, not the general embedded cap
operator and not a qualification of arbitrary Coons parents.

## The actual incompatibility

For an upper fillet span of horizontal extent `a` and height `b`, the current
profile uses `q(t)=1+t^2`, offset `delta=2 a t^2/q` and height
`z_f=z0+2 b t/q`. On a protected interface, applying this height instead of
the source `z_linear=z0+b t` changes the parameter map. At `t=1/2` the
difference is `3b/10`. Degree elevation and common knot refinement cannot
make two different maps equal. The existing interface comparator already
accepts different positive homogeneous polynomial gauges of the same map.

## A local height construction

Take a strip `P(u,v)=(L u,v)` with treated wall `u=0`, protected wall `u=1`,
`L>a>0`, and localization `sigma=1-u`. Use

```
x = L u + (1-u) delta(t)
y = v
z = z_linear(t) + (1-u) [z_f(t)-z_linear(t)].
```

The treated wall carries the exact quarter ellipse; `a=b=r` gives the
requested circular fillet. The protected wall retains exactly
`(L,v,z0+b t)`. The ordinary extrusion below the treatment span is unchanged.
The whole parent has two w spans but keeps its original identity.
Its homogeneous denominator is still `q(t)` and its tensor degree is
`(1,1,3)`: no additional product of rational denominators is required.

### Orientation and global injectivity

The exact determinant is

```
J = b/q^2 [2 L (1-u)(1-t^2)
           + u q (a(1-t^2)+(L-a)q)].
```

For `0<=u,t<=1`, each term is nonnegative, and `J>0` except at the single
parameter rail `u=0,t=1`. This is the contact rail, not the whole cap face.
The formula is checked symbolically by `scripts/check_local_cap_map.py`.

Global injectivity of this strip follows as well: `x_u=L-delta>0`, so for a
fixed physical x there is one u for each admissible t; along that curve,
`d z/dt = J/x_u > 0`. The independent coordinate `y=v` completes the 3D
argument. The protected side and the lower join retain their source maps;
the other boundaries are the cap, intended fillet and corresponding end
sections. This strip therefore covers the intended material.

There is also an exact Bernstein sign certificate. For `K=q^2 J/b`, of
tensor degree `(1,4)` in `(u,t)`, the two coefficient rows are

```
u=0: [2L, 2L, 5L/3, L, 0]
u=1: [ L,  L, (4L-a)/3, 2L-a, 4(L-a)].
```

Under `L>a>0`, every coefficient is strictly positive except the indicated
contact-rail coefficient. Multiplication by the positive Bernstein polynomial
`q^2` and degree elevation preserve the required property for the homogeneous
Jacobian numerator. The companion script checks these exact coefficients too.
The existing internal `spatial_certificate::certify_boundary_rails` is a
candidate for the production 3D certificate; this prototype does not call
that private API or claim a general certificate has already been wired in.

### General homogeneous form to implement

Let the source planar map be `(X/W,Y/W)` and let `(Dx/W,Dy/W)` be its
displacement field. Choose a localization `sigma=S/W` with the same planar
basis as W, with `0 <= S_i <= W_i` in its positive-weight control net.
Then `0<=sigma<=1`. Set `S=W` on the treated boundary and `S=0` on protected
interfaces; neighboring edited parents must use identical rational S/W traces.

With `p(t)` the offset numerator, `h(t)` the fillet-height numerator and
`q(t)` the profile denominator, the homogeneous map is

```
(X q + Dx p,
 Y q + Dy p,
 W q z_linear + S [h-q z_linear],
 W q).
```

This adds no planar degree when S is already in W's basis, and needs at most
degree three in height for a quadratic profile and linear source height.
It preserves the source parameter map where `S=Dx=Dy=0`; the remaining q
factor is a harmless positive homogeneous gauge handled by the comparator.
Constructing compatible S/W traces for arbitrary ring layouts remains work.
An interface containing a genuinely moved contour endpoint cannot be
protected: its neighbor belongs to the editable support. All four parents
of a ring can therefore legitimately be edited by a hole-rim treatment.
An exterior neighbor beyond a trace where displacement and S vanish need
not be edited.

For a general planar map and mask, the old planar-family certificate alone
is insufficient: derivatives of sigma add cross terms to the spatial
Jacobian. With `A=P+delta D`, `h=z_f-z_linear`, its determinant is

```
J = z_t det(A_u,A_v)
    - h delta' [sigma_u det(D,A_v) + sigma_v det(A_u,D)].
```

The resulting 3D map needs a suitable exact sign certificate and
a construction-specific injectivity argument. The positive strip proof above
must not be extrapolated to all masks or all Coons maps.

## Connecting the existing 3D certificate

This connection has been reviewed in the source but is not implemented here.
The current internal entry point is

```
certify_boundary_rails(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> Result<Vec<[(usize, bool); 2]>, &'static str>
```

Give it each actual output cell from `NurbsVolume::extract_bezier`: use the
cell's `block.degrees` and `block.controls`, not a proof net whose Z coordinate
has been replaced by a linear extrusion. The control order is u-major,
then v, with w fastest, and each point is `[X,Y,Z,W]`. All W must be positive.
Extraction preserves the original parent and reports the original parameter
domain; its local domain changes the determinant by a positive scale only.

The routine's rail detector accepts each input degree from 1 through 8,
requires the exact tensor control count, and proves rail degeneracy by exact
integer homogeneous equalities. A rail is either a collapsed curve or has
its control row and both adjacent rows in one physical coordinate plane.
The latter is an axis-aligned coplanarity check, not a general-plane test.
The remaining determinant-sign computation uses outward-rounded intervals.
It requires strictly positive Bernstein lower bounds off the detected rails;
coefficients on a rail may contain zero because their exact vanishing has
already been proved. Its rail branch does not subdivide a failed net.

Rail discovery must not itself authorize a new singularity. For the new cap
operator, derive an explicit allowed set from the intended fillet contacts
and previously certified singular rails, transfer it into each extracted
cell's local coordinates, and reject any detected rail outside this set.
The pairs describe two fixed parameter endpoints; the third axis runs along
the rail. Normalize pair order before comparing sets. For this upper-cap
witness the only allowed rail is `{(0,false),(2,true)}`. The detector's actual
enumeration stores that same rail as `[(2,true),(0,false)]`. No entire face,
interior line, or new coincidental degeneracy is authorized by this example.
An inherited rail must come from the source certificate and retain its exact
geometric proof after editing; it must not be inferred merely from a failed
strict certificate. This wrapper need not replace legacy callers.

There is a material degree asymmetry in the current implementation. If at
least one rail is found, `certify_boundary_rails` computes the numerator for
input degrees 1..8. If no rail is found, it calls `certify_spatial`, whose
`supported_degree_family` list rejects `(1,1,3)` and other new cubic-height
families. The unchanged lower span in this witness therefore cannot simply
be passed through that fallback and assumed supported. An unsupported
degree is a capability limit, not evidence that the volume is inverted.

The common numerator builder already exists: `homogeneous_jacobian` forms
`det(H_u,H_v,H_w,H)`, with degree `(4p-1,4q-1,4r-1)`, and its sign is that of
the spatial Jacobian because W is positive. Thus the cubic-height witness
uses numerator degree `(3,3,11)`; planar degrees p,q with height 3 require
`(4p-1,4q-1,11)`. The existing per-input-axis ceiling 8 corresponds to a
numerator ceiling 31, or at most 32^3 coefficients. It is not a degree-8
limit on the numerator. The direct degree-(1,4) proof above is a reduced
identity for this witness, not the degree of the generic implementation.

The bounded follow-up is to share the same validated numerator construction
and sign machinery for strict positivity and explicitly declared rails,
then qualify the cubic-height input families actually produced by this
operator. `certify_positive_numerator` already provides the strict search
implementation with a subdivision budget. Do not silently widen all public
degree policies or add stationary-face exceptions to make this example pass.
Keep the current degree bounds unless a measured input needs more, retain
the exact rail checks, and report a failure to prove the sign as an unresolved
certificate. Neither mode proves global injectivity, boundary compatibility,
material coverage, or IGA admissibility.

## Executable checks

```
cargo test --offline --locked --profile iter --test localized_cap_map_proof -- --nocapture
python3 scripts/check_local_cap_map.py
```

The Rust witness uses the real `NurbsVolume` and `VolumeInterface` APIs. It
keeps the neighbor data exactly unchanged, checks the protected interface
with the existing exact comparator, retains the edited parent's identity,
and evaluates the requested circle. The negative control gives the same
parent a global rational height: the comparator correctly reports a trace
mismatch. No interface relaxation, production change or new numeric tolerance
is used.

Observed on the base revision: both Rust tests pass (0.02 seconds excluding
compilation); six width/height/radius combinations retain the parent ID,
keep the neighbor data equal, pass the exact interface comparison, and
represent the requested circle. The edited parent has 28 controls rather
than 8 and the assembly retains two parents. The symbolic checks pass.
These are local capability checks, not a corpus, plugin or arbitrary-spline
validation.
