# Claim: does the saved station solid have the intended shells and material?

**Prospective follow-up, not a rescore.** The [original L5](../results/general-sweeps.md)
remains failed at 78/80, and its controls remain incomplete. This test of
option 1 of the [sealed-void decision request](../blockers/2026-12-22-station-shells.md)
changes neither the kernel nor the old reader. It tests a scientific
hypothesis for products, not a general exchange policy or an IGA claim.

## Population, freeze and gates

Use `aa0e8316` plus only this protocol, its drivers and status. Reuse the
untouched generator and quadrature reference in `tests/references/stations`.
The **first commit adding this protocol** freezes all code. The seed is
its first 16 hex digits read as an unsigned big-endian integer. One run,
no redraw, no selection, no replacement of failures. Development seed 211.

- **80/80 required**: first 20 profiles used for both extrusion and rotation,
  first 20 moderate lofts and first 20 wide paths, using this new seed.
  These draws are correlated, not 80 independent random designs. Rectangular
  stock, optional centred square or circular hole in rigid motion, one to
  nine changing holes in rectangular stock for lofts. Only quarter bends.
- **12/12 required separately**: the ten fixed named lofts (including both
  directions of polygon/circle transition with and without a through hole)
  and the same off-axis two-hole design rotated by three and four quarters.
  One circular and one rectangular hole of unequal areas. These known
  controls are not fresh observations.
- Count every failed, missing or inconclusive check against its gate. Keep
  the keys, reasons and observations, including edit disposition, shell
  counts, probes, quadrature counts and volumes for completed rows. No
  time, condition, old L1–L4 coverage or general CAD claim. No old draw.

## Required checks per recipe

1. Compile and verify saved bytes and geometry on native reopen. Change
   length, axis distance, last height or first bend radius by +1 mm. Require
   a changed, replayable revision preserving parent IDs, degrees, shapes,
   knots, interfaces and design boundaries, **or** byte-identical refusal.
   Report refusals separately. The material tests are on the original body.
2. At 12³ Gauss nodes per extracted span, independently evaluate Bernstein
   maps, derivatives and moments; require positive sampled determinants and
   inverse membership in the source. Invert axial height, polar angle or
   transported line/arc frames. For mixed named lofts bisect the polar angle
   of the interpolated source rail. Compare volume with area times length,
   Pappus or Simpson in physical height (including the Green cross term for
   affine edges paired with rational arcs). No production inverse or STEP
   tessellation is used as reference.
3. Read the exported STEP with OCCT, no sewing or repair. Require a single
   root transferred to one valid positive-volume solid. The connected section
   has *h* simple disjoint through holes and the motion is injective up to
   the specified seam. Caps join all the walls of an open product: **one**
   positive shell. In a full turn away from the axis, each boundary loop
   generates a distinct shell: **1 + h**, one positive outer and *h* negative
   inner shells. Check the multiset of signed shell volumes analytically and
   compare solid volume and centroid with native integration. Numerical
   tolerance `2e-7 max(1,abs(reference))` in mm units, OCCT GK request 1e-10.
4. Check paired material/empty probes 0.001 mm radially either side of each
   loop (four rails at parameter 0.413), plus hole centres, at height fractions
   0.17, 0.47 and 0.83, or at 0.43 of every quadrant and 0.47 of every line.
   Probe both sides of each cap along the end tangent. Require source inverse
   and OCCT solid classification (1e-7 mm, reject ON/unknown) to agree with
   the constructed labels. For a sealed void require membership in the outer
   envelope and exactly one corresponding reversed inner shell. Require the
   tag-to-shell mapping to be a bijection. These are numerical falsifiers,
   not a proof of global geometry or containment.

## Single invocation on a clean freeze checkout

```bash
export STATION_SHELL_READER="$HOME/solidcraft-artifacts/stations/shell-reader"
c++ -std=c++17 -O2 -isystem /usr/include/opencascade tests/references/station_shells.cpp \
  -o "$STATION_SHELL_READER" -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
export SHELL_FREEZE="$(git rev-parse HEAD)"
export SHELL_ARTIFACTS="${STATION_SHELL_READER%/*}/shell-$SHELL_FREEZE"
cargo test --locked --offline --release --test station_shells -- --ignored --exact shell_audit --nocapture
```

The driver requires a new output directory. Without `SHELL_FREEZE` it uses
only a 17-case development subset. The non-ignored test checks development
probe labels against source membership without OCCT.
