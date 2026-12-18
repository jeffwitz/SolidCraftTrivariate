# A global spline net for intersecting sweeps

Capability planning note at [6e31a82a](https://github.com/jeffwitz/SolidCraftTrivariate/commit/6e31a82aab1b79c82f6b45c0baebd852bde18efb).
The constructions below are proposals. The one-fibre identity is a derivation.
This note predates the [implementation](../capabilities/mixed-global-net.md)
and [measurements](../results/mixed-global.md). The selected midpoint
construction uses one simple knot for orders two and one. The two-knot
derivation below is for two second-order ends. No mechanical advantage
has been measured.

## Which global object?

The target is one sparse extraction from a common set of homogeneous controls
to all the local Bernstein elements, with local control supports. The input
is the sketch and extrusion plan. Material, design boundaries, orientations,
partial incidences and approximation records come from that plan. No surface
Boolean, reverse fit from a tessellation or propagation of a working partition
into design history. Exact recovery below means recovery of the certified
fitted solid built from the quantized input.

Three objects answer different questions.

* The [standalone compatible net](../capabilities/mixed-compatible-lines.md)
  already connects the volume. A global basis can include C⁰ interfaces.
  The remaining issue is which knots and creases are necessary.
* The [local strips](../capabilities/mixed-local-strips.md) keep 24 partial
  joins on the rounded case. They can stop at a degree transition or prism.
  They do not form one extractable global basis on those 449 pieces.
* [Physical vertex jets](../capabilities/mixed-vertex-jets.md) construct
  smooth changes of a reference shape. The [automatic THB calculation](../results/mixed-auto.md)
  instead carries displacements on an independent Cartesian lattice.
  Neither changes the continuity of the standalone geometric basis.

## Where the cubic construction loses smoothness

The [face ledger](../results/mixed-compatible-lines.txt) and
[account of first failures](../results/mixed-compatible-lines.md) use the
523-element temporary closure. The 982 joins between distinct input pieces
include 479 C², 275 C¹ and 228 C⁰. Internal closure cuts are excluded.
The 6,535 distinct homogeneous controls have median support four and
maximum support sixteen elements. Counts do not measure physical area.

| C⁰ group | Faces | First question |
|---|---:|---|
| Sweep, no common positive homogeneous derivative ratio | 154 | Do the Cartesian derivatives disagree, or only the weights? If the derivatives differ, is the difference a shear? |
| Height, ratio varies over the face | 58 | Can one prescribe a shared speed function instead of one speed across the sheet? |
| Incompatible transverse extraction columns | 10 | Which previously selected direction prevents the join? |
| Prism incidence | 6 | Can the restricted simplex crease stay local? |

The first two groups account for 212 of 228. That is a diagnostic
classification. A missing scalar ratio does not imply a removable seam.
The classification also does not count how many distant faces an excluded
sheet affects. The [current pass](../../src/section_patches/transverse_profile/synchronized/mixed/post/compatible.rs)
orders the directions height, depth and sweep. Ten previously smooth
faces lose an order. The earlier order experiment retained 502 creases
instead of 228. A global choice can matter even when the controls stay local.

## 1. Separate physical compatibility from homogeneous compatibility

Transport both traces to one face chart and orient both normal parameters
in the same crossing direction. At each regular face use the exact
homogeneous nets H = (P,W), X = P/W. Evaluate the polynomial identities
for X′ = (P′W − PW′)/W² after clearing positive denominators, on the full
trace. Do not compare only corners or a few normal samples.

* If the Cartesian jets match after a constant positive rescaling, test
  the remaining homogeneous weight gauge. A positive multiplier on all
  four components preserves X. It can change degree and support. Require
  a representable gauge, compatible edge cycles and fresh extraction.
* Otherwise let S be the common trace, u and v its tangent parameters,
  and dL and dR the crossing velocities. Test the decomposition

      dR = λ dL + μ S_u + ν S_v,     λ > 0.

  On a regular face the mere existence of this decomposition is cheap.
  The difficult questions are the degrees, denominators, sign, compatibility
  round incident edges, and whether a trace space survives. Constant λ
  and zero shear are the scalar knot case. A varying λ can motivate
  new speeds. A nonzero μ or ν cannot be cured by scaling alone.
* Identify which controls come from an exposed sketch or a real sharp
  feature and which belong to a movable internal section. For the latter,
  share station positions and cross derivatives of the internal rails
  across every incident box. Solve for these quantities together before
  knot extraction. Check the original exterior traces and certify ordering
  of all section bounds over whole intervals. For genuinely different
  one-sided exterior tangents, keep the design crease. Singular faces
  need their own map analysis before using the regular-face equations.

A geometric transition can define a different space of smooth functions.
A scalar field f then needs the same relation for its derivatives with
the same λ, μ and ν. This is a separate G¹ construction until a U-spline
extraction has been verified. [Wang, Chen and Zhang (2026)](https://doi.org/10.1186/s42492-026-00217-1)
classify volumetric connections and adjust neighbouring NURBS controls.
Their aspect-ratio limitations matter for thin bands. Their procedure does
not supply our material-preservation certificate. The [algebraic framework
for geometric splines](https://arxiv.org/abs/2305.09096) gives a language
for transitions and the resulting linear constraints.

## 2. A constructive change for straight fibres

The [current sheet rule](../../src/section_patches/transverse_profile/synchronized/mixed/post/compatible/fibres.rs)
skips a whole connected group if any member fails its straight-box test.
Try smaller subregions with the exact old trace pinned on the frontier.
If those pins conflict, enlarge the subregion or retain the old mapping.

At fixed tangential coordinates let L and H be the scalar endpoints of
a straight fibre, w = H − L > 0. Keep the two other coordinates fixed.
Choose positive end speeds a and b in the local unit parameter. They may
vary over the face. The neighbours must agree as functions after division
by the respective knot lengths. Start with one cubic Bézier segment

    L,   L + a/3,   H − b/3,   H.

Its derivative has Bernstein coefficients a, 3w − a − b, b. Strict
positivity of these three quantities proves orientation. Unequal widths
do not force unequal endpoint speeds. At both ends zero acceleration
would require a = b = w on this single cubic. That restriction motivates
a second candidate only where a second derivative is valuable.

### Two simple knots instead of increasing the degree everywhere

Take a quadratic B-spline **velocity** with clamped knot vector
(0,0,0,1/3,2/3,1,1,1) and coefficients

    a,   a,   3w − a − b,   b,   b.

The integral of each basis function is its support length divided by three
([Lyche, Manni and Speleers, theorem 12](https://www.mat.uniroma2.it/~speleers/cime2017/material/notes_lyche.pdf)).
Thus the integration weights are (1,2,3,2,1)/9, and the total distance
is w. Integrate from L. The resulting three-span cubic is C² at the
simple knots. Its endpoint speeds are a and b. Its two endpoint
accelerations vanish because the first two and last two velocity
coefficients coincide. Under a > 0, b > 0 and a + b < 3w, the velocity
is strictly positive. Every physical point of the segment occurs once.

For example, adjacent unit-parameter fibres of widths 1 and 2 can both
use a = b = 1. The first is affine. The second has velocity coefficients
(1,1,4,1,1). They match through order two at their common endpoint.
This changes the parameterization. Knot insertion alone would preserve
the old one. The second candidate costs six scalar control sites per
univariate line instead of four before sharing.

This derivation uses standard B-spline identities. It is a proposed
specific construction for the current modeler. At the reference revision
a symbolic check with SymPy 1.12 integrated the five quadratic functions,
verified both endpoint jets and verified the value and first derivative
of the velocity at both internal knots. It exercised no volume constructor.

For the volume extension start with polynomial straight fibres or a
common positive tangential denominator constant along each fibre. Keep
the new quantities in a common trace space. Prove the inequalities on
the entire tangential domain by Bernstein bounds, subdividing for proof
if necessary. Preserve the lateral traces shared with the other sheets.
The mapping is triangular only under these conditions. Recheck all
tangential and mixed derivatives after composition. Treat collapse,
changing directions, a varying axial weight and conflicting prescribed
jets as separate cases. Multiplying homogeneous polynomials and matching
only their Cartesian endpoint speeds is insufficient. New internal
knots are local to the derived net and can require further closure.

### A whole face where the scalar ratio fails

Consider three adjoining slabs with transverse coordinates t and z in
[0,1] and sweep coordinate s in [−1,2]. For a nonnegative rational
number c let the maps be (X,t,z). Set X=s on the left slab and
X=s+c t on the right slab. For 0 ≤ s ≤ 1 take

    X = s + c t F(s).

All three choices below have F(0)=0 and F(1)=1. Every fibre covers
[0,1+c t] exactly once. The middle slab is a wedge of positive
thickness. The two outside slabs, both station faces, their traces and
the exterior as a set stay fixed.

* F=s gives a transverse speed of 1+c t on the middle side. For c>0
  neither face has a constant knot ratio relative to its neighbour.
* F=3s²−2s³ matches first derivatives at both stations. Its second
  derivative is 6 at the left and −6 at the right.
* With x₊ = max(x,0) use

      F = ((3s)₊³ − 3(3s−1)₊³ + 3(3s−2)₊³) / 6.

  This is the integrated velocity construction above with a=b=1.
  The quadratic Bernstein coefficients of F′ on the successive thirds
  are (0,0,3/2), (3/2,3,3/2), (3/2,0,0). Thus the volume determinant
  1+c t F′ is at least one. F′ and F″ vanish at both end stations.
  The truncated cubics have two continuous derivatives at both internal
  knots. All trace equations are identities in t and z, so mixed
  derivatives also agree. X belongs to a tensor spline with simple
  cubic sweep knots at 0, 1/3, 2/3 and 1, and linear transverse factors.

SymPy 1.12 verified the determinant identity, the derivative controls
and the value, first and second sweep derivatives at all four stations
for symbolic c,t,z. This is a regular tensor example. The example changes
the transverse speeds of straight fibres only. It proves no admissibility
result for a mesh with an extraordinary edge or a triangular prism.

## 3. Choose the smooth layout jointly

[Thomas et al., sections 9–11](https://coreform.com/products/coreform-iga/reports/usplines/usplines2022.pdf#page=40)
give admissibility conditions for transition ribbons, degree changes
and extraordinary edges. In particular their three-dimensional grading
condition (114) can crease neighbouring faces. These are sufficient
conditions for the published construction. A failed sufficient test is
not an impossibility theorem for all smooth spline spaces.

For fixed parameter lengths, make a graph of candidate smooth faces and
their shared constraints. Include cycles of length ratios, complete edge
stars, changes of degree and transverse column compatibility. Candidate
states can share an extraction restriction many faces away. Pairwise
compatibility alone is insufficient. In each coupled component try the
current layout first. Search alternatives with cuts for invalid combinations,
then recheck all constraints against the final extraction.

Prefer fewer C⁰ joins on original interfaces, then more C² where attainable,
under explicit budgets on support, control count and temporary closure.
Compare areas as well as counts. Protect already smooth interfaces and
list any trade. Count new internal cuts separately. Reuse unchanged
components only when their input traces, incidence and neighbouring
constraints agree. A time limit yields a feasible incumbent or an
indeterminate result. It cannot certify optimality.

Require exact recovery, positive weights, unity, nonnegative extraction,
local independence, connected supports and derivative identities on
every active scalar column. Test the U-spline layout itself before using
that designation. A dense nullspace or a smooth undeformed shape alone
does not meet these requirements.

## 4. Fallbacks and related results

| Work | What can transfer | Limit for this kernel |
|---|---|---|
| [Speleers, multi-degree B-splines](https://arxiv.org/abs/1809.01598) | Join different degrees along compatible sweep lines by extraction. | One-dimensional construction. Does not resolve a prism star. |
| [Görmer and Morgenstern](https://arxiv.org/abs/2112.05055) | Check T-junction extensions and analysis suitability in structured subregions. | A general partial face need not belong to one tensor grid. |
| [Wei et al.](https://doi.org/10.1016/j.cma.2018.07.013) | Use regular C² regions, a C¹ transition and localized C⁰ near extraordinary entities. | A different blended construction on quadrilateral or hexahedral meshes. |
| [Peters, refinable trivariate splines](https://www.cise.ufl.edu/research/SurfLab/papers/1720sing.pdf) | Isolate irregularities locally with cubic macro-elements. | Hexahedral layouts and vanishing derivatives at irregularities. Map admissibility and exact recovery remain to prove. |
| [Grošelj et al., 2024](https://doi.org/10.1016/j.amc.2023.128278) and [2026 preprint](https://arxiv.org/abs/2611.40788) | Construct C¹ functions on compatible mixed sections with C² vertex data. A genuine product extrusion can tensor the section with a depth spline. | Surface results. A moving or trimmed depth interval invalidates a direct product argument. C² at vertices does not give C² across faces. |
| [Kapl and Vitrih](https://osebje.famnit.upr.si/~vito.vitrih/papers/Volumes_web.pdf) | Organize trivariate constraints by volume, face, edge and vertex. | Trilinear parameterizations. The round and prisms exceed this class. |
| [Birner, Jüttler and Mantzaflaris](https://gs.jku.at/pubs/NFNreport86.pdf) | Check approximation power after enforcing continuity. | Their cubic locking result concerns trilinear two-patch geometries. It does not predict the errors on these cuts. |
| [Yuksel, 2026](https://doi.org/10.1145/3799902.3811063) | Local curve splits and degree increases can inform a future certified fitting stage. | Similar shape is insufficient for an exact change of the represented solid. |

## Next decision

First classify the 154 sweep failures by physical jets and boundary
ownership. Also try the smallest straight-fibre
change on the 58 height failures. Only spend support on extra knots when
the complete layout benefits. Keep the six prism joins in the ledger.
A successful direct extraction on one direction can still damage another.

Freeze a separate protocol before reporting gains. Include the two
histories, transformed instances, fresh knot placements and independent
changes of taper, degree and topology. Verify material and positive
orientation before continuity. Preserve the original and the new face
ledgers, support distribution, number of controls, time and failed cases.
Any fitted mechanics study must separately test affine reproduction,
approximation under refinement and stress. The immersed field and its
defaults stay unchanged.
