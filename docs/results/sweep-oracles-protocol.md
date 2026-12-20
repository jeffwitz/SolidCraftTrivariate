# Straight sweeps — analytical qualification freeze

**Claim. Before measurement.** Field `ed72e256`, not the C5 displacement
lift or an adaptive hierarchy. No analytical solutions below have been run
on this implementation. Geometry and an affine compression are exposed
engineering checks. Use Rust exact input/certificates and the unchanged
`Space` choice: p ≥ 4 on solids, ≥ 5 with a cut, axial cubics C¹ except at a
floor; q8 and q12 tensor Gauss (score both); assembly in 3D. No field fit,
profile-specific repartition, stress recovery or dropping a trace. Use
LP64 MKL, one sparse factor per solve. No timing, comparative speed or
convergence claim. Report free components and the dimension that a cubic
C⁰ stack with identical section, cuts and constraints would require; no
accuracy claim about an unsolved space. Preserve immersion separately.

## Primary cases

1. The published `docs/site/box-cylinder/tall/cylinder.recipe.json` tool,
   translated to z=0 at its base. Four exact projective quarters, not a
   conversion of the analysis mesh. Reuse the [torsion](../../tests/references/cylinder_torsion.py)
   parameters: E=2.6, ν=.3, G=1, twist rate α=.001/mm, full base clamp,
   exact shear traction Gα(−y,x,0) on top, coordinates relative to the axis.
   Compare displacement αz(−y,x,0), shear stress, and energy
   Gπα²R⁴H/4. No prescribed top rotation.
2. Full square minus the circular bore from `tests/references/j4_pilot_corpus.json`,
   first mandatory case. Half-width 10, height 8, radius 4; E=210000, ν=.3,
   remote 100. Apply exact Kirsch traction on **all four** outer sides
   (existing `immersed_kirsch.kirsch_tensor`), free bore. Plane strain by
   zero axial components throughout, in-plane field still depends on z;
   remove two translations and one rotation by three corner components
   at z=0. Check against an independently coded polar stress formula with
   σzz=ν(σxx+σyy). Score **both** one-sided σxx at (0,a) at every layer
   midpoint; theory 300 MPa. This is not a rerun of the J4 resource race.
3. Blind ellipse with semiaxes 4,3 at (1,−1), stock [−12,12]²×[0,8],
   floor 4. E=70000, ν=.33. Full base fixed, (0,0,−1) MPa on the upper
   land only. Exact force (0,0,576−12π) N at the clamp. **No** analytic
   stress or energy oracle; do not infer stress accuracy.

## Reserve (only after committing solver and scoring code)

Repeat unchanged tests on R=7,H=23 solid centred at (−3,5); the second
mandatory Kirsch radius 3.5 (homogeneous integer controls, no rounding);
and a blind ellipse 5,4 at (−1,1), floor 2 (force 576−20π). Run even if
primary fails. Do not select or retune after seeing primary results.

## Per-case gates and policy

Every cell certified; relative volume error ≤1e−7 to closed forms, free
relative residual ≤1e−8, load plus reaction norm ≤1e−7 times applied force
scale (GαπR³, 100·20·8 or land area), relative work vs twice energy ≤1e−7;
positive energy and relative q8/q12 energy difference ≤1e−4. Fewer free
components than cubic C⁰ at the same section. Score displacement and
full 3×3 tensor at all 3³ products of {.17,.5,.83} per chart, relative
unweighted RMS over all components. Require ≤1e−6 for each torsion field
and energy, ≤5% for Kirsch tensor and ≤3% worst Kirsch point difference.
No torsion displacement score for Kirsch, no grading a blind lip by a
resultant. Retain every failed or unresolved gate. Require all numerical
and analytical gates for the general certified-sweep preference, plus
engineering tests including input integrity, exact interface/volume
readback, affine patch, explicit legacy options, negative history tests
and no retry after assembly. Scope of the common driver is **narrower**
than test loads: one full start clamp and one constant end traction,
order 8–32, unrefined. A failure is not license to change the thresholds.
These experiments do not authorize a generic advanced edit, mixed-element,
local stress, THB or U-spline claim.
