# Can a true triangular operation replace hexahedra before smoothing?

Claim, not a production or article edit. Freeze before any C5 selection count,
new sampling or solve. Reference revision `ee34fa92` (P and U previously exposed).

## Candidates and geometry

Use J3-R C5, `recipe-cross-web/after.jsonl.gz`, uncompressed SHA-256
`a28ec0f337f32592f09862934e68c6a9da48777cf3692d910dcff208439dcbe8`.
Keep **every** non-rim map. Replace the three-quadrilateral meridian of
each mitered round segment by **one curved triangle** swept along that
same segment. Use the same parameter at both end triangles. No faceting,
no treating hex quadrature points as a prism, no change to physical design.
Use r = u(1+v)/(1+v²), h = v(1+r) on u,v >= 0, u+v <= 1, scaled by the
radius. Check exact cylinder, positive weights, orientation, full leg
parameterization, miter incidences, disjoint cover and finite gradients.
Prove bounds on the simplex using the closed map, not a Duffy sampling
Jacobian. Record shape separately (report conservative condition bounds and
sampled diagnostics; do not extend the earlier 50 threshold claim). Freeze:

* H: all delivered hexahedra and the existing pressure-graded L3 THB field.
* W: all such triangles are prisms. Use C0 quadratic triangular Bernstein
  times quadratic axial modes; preserve the two rectangular trace polynomials
  by exact restriction on the existing hexa subfaces. Retire the redundant
  hex coefficients, do not add a penalty. No global T or U-spline.
* M: as W, but split every tapered segment at the miters into three staircase
  tetrahedra. Use genuine C0 P2 tetrahedra plus **dependent** higher-degree
  trace extensions for the two straight legs. No trace projection by sampling.
  Preserve shared end triangles; verify actual changed interior modes. P2
  alone cannot carry all biquadratic face traces. Check orientations and
  prism–tet, tet–tet, prism–prism, prism–hex and tet–hex interfaces including
  the ridge junction. Do not select or reject elements by their stresses.

## Fixed mechanics and cost

Use [C5-P](recipe-turn-thb.md) and [C5-U](recipe-dirichlet.md) separately,
P = 1 MPa on the plane, U = −0.001235415760227482 mm uniform vertical
travel on that plane, tangentially free and zero pressure. Same clamp and
material. Keep the L3 levels on retained hexes, original adapted stencil for
both P and U away from the remeshed region; no new THB markers. Reference H
is adapted P4 and U4 in `recipe-dirichlet` (q means integration order here).
Keep q4 on untouched hex spans; use independent collapsed Gauss orders 6
and 9 on triangular regions (q9 primary). Reassemble/refactor globally;
reuse unchanged stiffness blocks, not prescribed displacements from H. Keep
P and U controls on identical mixed space. Include affine correction and
check every new block for reproduction. Compare W and M at equal free counts;
all candidates <= H free count and 15 GiB per solve process. No efficiency
claim vs other methods. Hold back M solutions and new physical FEM probes
until the implementation is committed. Record any truncation or failure.

Numerical gates: positive factorization, force/energy and free residual errors
<1e-8, max affine gradient error <1e-8, trace gap <1e-8 mm, relative U trace
and P resultant errors <1e-8, volume and area relative <1e-4 to J3-R. Require
at least 50 seeded transformed rational section tests plus a named analytic
patch and refusals. Check jumps on **changed interfaces**, report area RMS
and sample maximum by type, not a global regularity claim. Quadrature q6/q9
agreement <0.1% for P energy and U reaction; <1% on new RMS tensor lines.

## Accuracy and held-out control

P: <1% difference to P5 energy; U: <1% to U FEM reaction. A/B lines at
0.5 and 1 mm each <3% VM Euclidean difference, same coordinates as the
original controls. These are known, far-field checks, **not** the decisive
local comparison. Report both the relative error and change vs H. Do not
claim peak accuracy from profile norms.

**New, primary near-rim probe:** on each original upper round meridian at
12°, 28°, 44°, 60°, 76° from outward horizontal, radii 0.45R and 0.8R,
axial fractions 0.23, 0.53 and 0.81 of each local strip (including taper).
Physical points fixed by the design and station schedule, before seeing
any stresses. Group tapered/straight separately, never combine P and U.
No sampling a trace tie: require unique material inverse including the
original hex readback and all three FEM coordinates. Use unaveraged full
tensor and VM differences in Euclidean norm vs independent tetrahedral L5
at each group. Also compare L4 vs L5. Require each mixed RMS tensor and VM
difference <=10% and no more than 2 percentage points worse than H, for
**each** load/group. Declare inconclusive for that group if L4/L5 tensor
spread >5%. Distinguish relative non-degradation from adequate absolute
accuracy. Preserve misses; new data are not an error bound or h-study.

Re-evaluate NGSolve using the P4/P5 displacements, L4/L5 meshes and digests
from `recipe-turn-thb-protocol.md` and `opening-bevel-fit/inputs.sha256`.
U L5 `platen-fem.npy` SHA256 4db456b978825bb95ac0cd4390a17ca013262dee1677b937395cd18a6899d887;
L4 4d56a45beedd920f699c371da21b1f0cf55f25cb8bdfbee5e0a47b9f1176e897.
Require recovery of the archived P4,P5,Uref tensors within 1e-7 MPa on all
old probes. Freeze code before new measurements. No decisions on patents,
article edits, product generality, stricter anisotropy or fatigue.
