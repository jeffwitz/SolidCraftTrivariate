# Claim: crossed spline opening, bevel and outer fillet together

Freeze at 1810e39c before measurement. Named owner archive `Ouverture-chanfrein-025.sc`
(SHA256 f4b35263416561950778f6b70ab5a89421abcaf70784f7a9499477d9c702c56e),
revision 5d015001c7c793759af7dfc2015928326636c173af46ad803abe628a3251f57e.
Not the lower outside bevel variant, nor the previously analysed unchamfered
model. Require native definition replay, body equality, audited STEP export,
certified span cover; distinguish singular maps from geometry failures.
Use [the same job](atlas-global-fem/job.json), clamp base, flat end pressure,
E=70000 MPa, nu=.33. Reuse **only** xyz of the four frozen lines in
`probes.npz` fec7dc53edffb77e712a9f071acf61a74a16f7f8d3366a0de3876a906ded3028.
Recompute independent NGSolve FEM P4 and P5 via [the original scripts](../../scripts/experiments/crossed_localization/README.md)
on this STEP, original L4 and L5 sizes and enrichment. P5 primary. Check P4/P5
sensitivity on all profiles and energy; retain peak ambiguity and prior A
1 mm reservation. Never substitute old stresses. Withhold P5 lines until
assessment code freeze. Single known shape, not independent validation across designs.

Test existing native fitted certified Q2 with selective continuity (h0) as a
baseline. Separately test native-domain **immersed** physical THB, count 21,
five transverse levels, Gauss orders 6 and 8, Rust moment backend, load 16,
small-support threshold .001. No order tuning. No claiming the immersed
control as fitted. No extrapolation or smoothed stresses. Compare unchanged
[wall criteria](wall-field-fem-protocol.md): volume and area 0.1%, external
half-work 1%, free residual and imbalance <1e-8, VM relative L2 and peak
errors <=5% on each line, same end and <=0.75 mm on both half-mm lines,
energy change <0.2%, profile change <2% between terminal integration orders.
Check tensor and traction jumps <=1e-5 MPa, gap <=1e-7 mm, geometric mismatch
<=1e-7 mm on 4x4 interior points per native contact fragment, plus independent
leaf traces for THB. Record failed or unavailable gates. No assertion on
global extrema, continuous quadrature accuracy, or singular stiffness by sampling.

## Additional fitted arm, frozen before its solve and before opening the probes

The controls above are polynomial or immersed. Also run the existing rational
`affine_space.solve` on the same certified cell domains at orders 6 and 8,
minimum degree 2 (raise to geometry degree on each axis), selective smooth
matched joins, rail constraints, no products or balance penalty. Use original
load and clamp. Require the same gates and affine reduction checks. This
is not a native mixed prism extraction. Do not select by probe scores.
If the two distinct fitted paths fail, preserve the failures and stop for a
partition decision; an immersed pass does not imply a fitted pass.

## Geometry cross-check (secondary, before computing the volume difference)

Verify the prefix of the native history against 64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81.
Integrate all knot boxes of both native bodies directly at orders 10 and
16. Compare their volume loss to the ideal parallel-strip integral using
original spline length L, depth b and maximum offset a: Lab/2 + pi a²b/3.
Diagnostic only: the approximate offset and corners need not obey that
ideal law exactly. Not an additional pass criterion.
