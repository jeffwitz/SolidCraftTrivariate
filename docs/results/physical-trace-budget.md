# Can a basis guarantee continuous strain before solving?

**Yes on an interface, but do not constrain every interface of the current
fitted L0 space.** [Protocol](physical-trace-budget-protocol.md) `96638695`,
executable `12475dd5`. No solve, load selection, adaptive refinement,
production geometry or manuscript change. H is the complete [J3-R after
solid](recipe-cross-web.md); A changes only the [blind-floor end
fans](blind-floor-prisms.md). This is a new **space diagnostic**, not a
stress comparison. In particular it cannot reverse the previous [local
failures](mixed-bezier.md) or the immersed-control decision.

![Extra independent normal derivative constraints between trace nodes](physical-trace-budget/traces.png)

[Download both ParaView maps](physical-trace-budget/maps.zip) · [Local obstruction and options](../blockers/2026-12-20-physical-trace-budget.md)

| Scalar quantities | H | A |
|---|---:|---:|
| Cells | 6,574 hexes | 6,542 hexes + 16 prisms |
| Internal faces | 18,354 | 18,302 |
| C⁰ dimension before supports | 58,165 | 57,949 |
| Faces where C⁰ alone guarantees C¹ for this basis | **0** | **0** |
| Faces with provably more constraints than trace nodes | 7,378 | 7,362 |
| Upper bound on global C¹ dimension using only trace nodes | 2,323 | 2,323 |
| Upper bound including quarter points | **2,116** | **2,116** |
| Plug nodal slots with non-plug nodes fixed | 2,007 | 1,791 |
| Independent changes there if all *interior plug* faces must be C¹ | **0** | **0** |
| Explicit plug modes C¹ *only across layers*; C⁰ elsewhere | **1,050** | **942** |

All-face C¹ would remove **more than 96.3%** of the starting scalar
freedom on either partition. Equal upper bounds do not imply equal
spaces or exact dimensions. The local zero is stronger: with exterior
nodal data fixed the plug has **at most one** compatible extension, which
need not exist. This does not mean that the plug cannot move with the
rest of the part. Conversely the last row is a constructed lower bound,
not the dimension of a maximal basis. The result is not an argument
against C¹ splines on regular grids or against prisms.

## What the normal trace guarantees

On a regular internal face let the common displacement trace be C⁰,
with differentiable one-sided restrictions. Its two tangential
derivatives agree. With **one** oriented unit normal n on both sides,

\[
 [\nabla_X u]=a\otimes n,\quad a=[\partial_n u],\qquad
 \|[\varepsilon]\|_F^2=(\|a\|^2+(a\cdot n)^2)/2.
\]

Thus continuous small strain and continuous normal derivative are
equivalent here. For identical homogeneous linear isotropic material,
with traction defect \(j=[\sigma]n\),

\[
 J_E=\tfrac12[\sigma]:[\varepsilon]
 =\tfrac12j\cdot a=\tfrac12\left(j_n^2/(\lambda+2\mu)+\|j_\tau\|^2/\mu\right).
\]

The basis-level test is a **zero operator**: all assembled scalar columns
must have zero normal derivative jump (or the operator must vanish after
restriction to an admitted subspace). This suffices for zero jumps of
strain, stress, traction and \(W=\sigma:\varepsilon/2\) for *all*
coefficients under the stated assumptions. It is not necessary for
continuity of W alone. Opposite one-sided normal slopes give equal W
and unequal strains. Bonded layers with different moduli at the same
normal stress have *different* strains; no blanket smoothing of material,
contact or physical singular interfaces is justified. No energy error,
force balance, stability or pointwise stress accuracy follows from C¹.

## Which space is measured?

Use the unrefined **matched upper-platen** stencils of the P/U comparison,
including the special base and top fits. This is not a readback of an
already refined pressure field. Original geometry, weights and clocks are
retained. A uses the certified planar footprint and straight sweep; the
triangular polynomial extension to the square is for evaluation, never a
collapsed element or extra integration domain. Rebuild adjacency after
substitution. Pair by exact corner orbits, compare oriented homogeneous
faces after exact elevation, check opposite interior sides, and match the
six or nine trace IDs. On the wedge diagonal use exact interpolation at
the sum-of-degrees bound. Both meshes retain 452 base and 304 top faces;
floor and back counts change from 64/368 to 60/364. Geometry and closed-cell
regularity are inherited from the earlier audits, not inferred from probes.

Nodal coordinates are a change of basis from Q2 Bernstein or triangle P2
× axial Q2. Denote the map by G, nodal interpolation by I, vertex hats by
Hᵥ and vertex gradient reconstruction by Rᵥ. A scalar field is

\[
 u_h\circ G=I d + (G-I G)\cdot\sum_v H_v R_v d .
\]

The second term is zero at all interpolation nodes. It is **not** zero in
general at a face or in its derivative. Its trace is shared: G, the
interpolant trace, vertex hats and the **same global** vertex stencils
agree. This establishes C⁰ by construction; off-grid residuals below are
cross-checks. Include all one-ring columns in both the field and the
product rule before applying \(J_G^{-T}\). The intended edge fit solves
weighted least squares with weights \(1/\|x_i-x_v\|^2\), using the planar
fit first at supported vertices and then the transverse residual. These
normal equations are rational; their nonsingularity is checked at each
vertex. For affine data Rᵥ returns the true gradient, so partition of unity
and physical affine reproduction follow even for high degree rational
maps. The finite-field result is for this exact intended lift, **not** an
assertion that a floating SVD has exact rational coefficients.

### Why a rank witness is enough to reject

Let D stack scalar first-derivative constraints on all common faces in the
same global numbering. On each face use the Q2 nodes first, then the union
with the quarter grid: 9 → 25 sites on squares, 6 → 15 on triangles.
At a site pick a physical coordinate with nonzero component of the cross
product of the two tangents. Its derivative jump is equivalent to the
normal test there, without taking a square root. Check the full tangential
products, D0 and affine null vectors as well. Reduce only independent
rows **within** a face, then eliminate again globally. Never sum face
ranks to get the global rank.

The two prime images 1,000,003 and 1,000,033 agree on every face and
aggregate rank. All input denominators, reciprocal weights, fit pivots and
Jacobian determinants must be units; no failed reduction was skipped.
A nonzero minor modulo p proves a rational minor nonzero. Therefore

\[
 \operatorname{rank}_{\mathbb F_p}(D_{\rm sites})\le
 \operatorname{rank}_{\mathbb Q}(D_{\rm sites})\le
 \operatorname{rank}(D_\Gamma).
\]

A zero in a sample or reduction is **not** proof of an identity. Here
every coarse face rank equals its number of sites, so any larger fine
rank certifies a missed constraint. The change in *global* modular rank
is 207; it is not a certified difference of two unknown rational ranks.
All 136 mantle faces go from rank 9 to at least 15 in both variants.
In A all 48 hex–prism quadrilateral joins (16 mantle, 32 internal) do so
as well. All 12 prism–prism triangles go from 6 to at least 11. The
largest local rank witnessed on retained hexes is 24. A high rank is
not a large physical jump under a particular load.

A two-box counterexample needs no roundoff. For \((t,u,v)\in[0,1]^3\),
use \(G_-=(t-1,u,v)\) and \(G_+=((1+u)t,u,v)\). Use scalar fields
\(\frac23(t-1)4u(1-u)\) and \(t4u(1-u)\). The common trace and all vertex
data are zero, so the lift vanishes. The physical x-derivative difference
is \(4u(1-u)(1/(1+u)-2/3)\): zero at all nine trace nodes but **0.1**
at \(u=1/4\). Equal parametric derivatives alone are not the test either.

## Global rank and locality

| Constraints | H: rank / columns | A: rank / columns | Remaining scalar dimension ≤ |
|---|---:|---:|---:|
| Q2 trace nodes | 55,842 / 58,165 | 55,626 / 57,949 | 2,323 |
| Quarter grid | 56,049 / 58,165 | 55,833 / 57,949 | 2,116 |
| Quarter grid, base fixed | 54,337 / 56,255 | 54,121 / 56,039 | 1,918 |
| Quarter grid, base and top component fixed | 53,094 / 54,937 | 52,878 / 54,721 | 1,843 |
| Only data owned by a single cell may vary | 9,522 / 9,522 | 9,474 / 9,474 | 0 |
| Only nodes of top-face cells may vary | 3,901 / 3,954 | 3,901 / 3,954 | 53 |
| Only plug-exclusive nodes; inside joins alone | 2,007 / 2,007 | 1,791 / 1,791 | 0 |

These are ranks **in the two images** of the indicated column
restrictions. The globally shared quarter-grid system has 201,402 / 200,910
rows after local compression. The plug-only conclusion already uses just
7,356 / 6,864 rows. Keeping all non-mantle rows, or putting the mantle rows
back, also gives full column rank. A nodal restriction need not confine
the actual support when a stencil reaches past the region; every genuinely
compact mode must nevertheless be zero at exterior nodes. The full-column
rank therefore rules out such a mode in the plug.

There are 1,910 fixed base slots per component, and 1,318 prescribed
vertical slots on the top. Vector counts at C⁰ are 168,765 / 168,117
free after the clamp and 167,447 / 166,799 under the extra travel mask.
With C¹ everywhere the corresponding ceilings are 5,754 and 5,679 for
either layout (two sliding components and one prescribed normal). This
is not an equal-budget win. Inhomogeneous travel is consistent: the
physical affine field \(u_z=d(z-z_b)/(z_t-z_b)\), zero other components,
is a common lift. It is not proposed as a solution. Its existence says
nothing about the ability to bend locally. No claim for partial masks.

## Reproduction and tests independent of the rank bound

For each monomial in \((x^2,y^2,z^2,xy,xz,yz)\) the nodal vector is
**forced** by interpolation. Stack the pointwise representation errors
on the inner quarter grid of each cell, omitting points outside a triangle.
The six-column matrix has a nonzero 6×6 minor in each image. Thus **no
nonzero homogeneous quadratic combination** is globally reproduced, even
before gradient constraints. This is a limitation of the starting field,
not a demonstrated consequence of smoothing. In the plug 240 H cells
show rank 3 (16 have no detected defect); in A all 224 hexes and 16
wedges show rank 3. In both bodies the uncorrected space misses physical
affine values on at least 3,520 cells. None of these are convergence tests.

12 fresh off-grid points per interface (220,248 H; 219,624 A), plus
four interior points per cell. The independent H path scatters random
nodal data into the existing solver's L0 Bernstein readback. Vector tests
use arbitrary C⁰ coefficients, not a loaded displacement. All numerical
residual gates pass at 1e−8; largest absolute entries:

| Residual | H | A |
|---|---:|---:|
| D0 | 6.05e−14 | 6.05e−14 |
| Jump applied to tangents | 1.14e−12 | 1.14e−12 |
| Full scalar gradient jump minus normal reconstruction | 1.11e−12 | 1.11e−12 |
| Vector gradient jump minus normal reconstruction | 1.24e−13 | 1.20e−13 |
| Squared strain-jump norm identity | 1.28e−13 | 7.64e−14 |
| Energy product vs normal identity, divided by μ | 1.81e−13 | 1.07e−13 |
| Energy product vs traction formula, divided by μ | 2.67e−15 | 2.67e−15 |
| Corrected affine gradient | 2.70e−13 | 1.80e−13 |
| **Uncorrected** affine gradient (negative control) | 0.03824 | 0.03577 |
| Original H solver: gradient | 1.96e−14 | not applicable |

Rounded up for residuals; exact readouts, including the partition,
Dirichlet leakage and physical-site coordinates in the face chart, are
in [H](physical-trace-budget/H-readback.json) and
[A](physical-trace-budget/A-readback.json). 50 reserved nonuniform,
sheared, translated, cyclically rotated and rescaled box grids recover
the analytic tensor-product C¹ dimension \(\prod_i(n_i+2)\) from both a
normal-jump Gramian (3×3 Gauss rule) and the modular constraints. The
unit tests also check rigid motion, signed-slope and material exceptions,
small-prime and geometry refusals, exact nodal/derivative tables at all
quarter sites, wedge chart against a separate footprint implementation,
and rank witnesses against dense elimination on small integer matrices.

## A constructive positive result, and a transfer trap

For each footprint node neither on the mantle nor a footprint vertex,
follow its exact axial line through the four layers. This gives 175 / 157
lines. Permit variation **only** on those lines; all vertex data and hence
the entire lift variation are zero. With widths hᵢ use independent first
and last endpoint controls and one middle Bernstein control bᵢ per span.
Set the common endpoint of spans i and i+1 to

\[
 P=\frac{h_{i+1}b_i+h_i b_{i+1}}{h_i+h_{i+1}}.
\]

Then \((P-b_i)/h_i=(b_{i+1}-P)/h_{i+1}\) exactly. The verified maps
are tensor products with a linear physical sweep; hence the complete
cross-section trace and physical gradient agree across layer planes,
including the wedge caps. Other faces remain C⁰. The six modes per line
are independent by their free controls and disjoint nodal lines. Their
supports cover **one to six cells**, not the whole part. Exact subdivision
commutes with differentiation after interval scaling. A random combination
gives maximum off-grid value/gradient residuals 1.09e−13 on 192 axial H
faces and 2.49e−14 on 180 A faces (including 12 triangles).

These are supported test functions, **not** a complete trial space or
an additive cure for an arbitrary C⁰ field: adding smooth functions to a
field with jumps does not cancel its jumps. Constants and affine fields
can be included as separate global functions. Constructing a useful
whole-body space with compatible boundaries, stability and enough
variation is still open.

**Do not recompute the vertex lift after subdivision and assume nesting.**
On an extrusion of \(X(t)=t+t^3\), the coarse field \(4t(1-t)\) has zero
vertex data and hence zero correction. After a half split, the new vertex
value is one. On the first child the rebuilt gradient fit is nonzero and
the interpolation defect is nonzero at \(t=1/8\). The forced new nodal
vector no longer reproduces the function. This counterexample does not
invalidate the earlier fitted transfers which kept the macro correction
fixed. It blocks a naive extension to a new mixed hierarchy.

**Decision:** keep the first-trace audit. Reject unrestricted C¹ on this
base and do not refine it. Before THB, design a complete selectively smooth
space with frozen or explicitly transferred correction, test local richness,
then compare full P/U on unchanged H and A with newly reserved local
references. The positive strip result alone does not choose a partition.

## Replay

Run from the root with CPython 3.12, gmpy2, NumPy, SciPy, Matplotlib, a
C++17 compiler and optionally VTK. No NGSolve, FEM results, displacement
archives or commercial solver required. `-s` for the plot uses the system
Matplotlib here. Pick a fresh output directory, not the tracked archive.

```bash
export E=$PWD/scripts/experiments
export T=$E/recipe_trace O=$PWD/build/trace-replay
export PYTHONPATH=$T:$E/recipe_field:$E/recipe_hex:$E:$PWD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$O/data"
export TRACE_LIB=$O/rank.so
g++ -Wall -O3 -std=c++17 -fPIC -shared src/exact/sparse_rank.cpp -o "$TRACE_LIB"
python -m unittest -v test_traces test_floor_prisms test_rim test_imposed
for k in H A; do
  python "$T/verify.py" "$k" "$O/data"
  for p in 1000003 1000033; do
    (ulimit -v 15728640; python "$T/budget.py" "$k" "$p" "$O/data" "$TRACE_LIB")
  done
done
python -s "$T/trace_plot.py" "$O/data" --vtk "$O"  # omit --vtk and its argument if unavailable
(cd docs/results/physical-trace-budget && sha256sum -c SHA256SUMS)
```

[Data](physical-trace-budget/) are in internal face assembly order.
`*-faces.npz:ranks` holds the two ranks per face. `*-readback.npz` has
`centers` (means of the mapped sites for display) and `diagnostics` (peak
absolute scalar normal column and peak random-vector jump energy divided by
μ). Those site maxima depend on the chosen coordinates and coefficients,
not load errors. In ParaView, `zone` 0/1/2 denotes retained/mantle/plug,
`wedges` counts incident prisms, `extra` is the difference of the two
modular ranks, `face` is zero-based, `owners` gives the cell indices.
Use a clip or threshold to see the interior. Each face is displayed as
four linear facets; neither file replaces the exact analysis map. The two uncompressed `.vtp` files
are also bundled together in `maps.zip` for convenience.

The rank executable and fresh-site controls ran on `12475dd5`. Largest
rank-process RSS 719,704 KiB, below the protocol cap. Two additional
checks (the nodal counterexample and exact comparison of every basis
table with independent cardinal formulas) plus the plot were added on
`61423817`. Its 22 targeted tests, Ruff, `make check` and
`make check-published-geometry` (41 parity checks and 255/255 recipe
replays) passed. The
first VTK **appended** encoding failed readback with the local XML parser;
use inline binary (`2015b65f`). Rechecked ranks, face IDs and maximum normal columns
against the archives on all 73,416 / 73,208 displayed facets, including
with ParaView's own Python reader. No probe, rank or geometry change.
