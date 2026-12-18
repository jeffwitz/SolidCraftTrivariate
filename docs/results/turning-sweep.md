# End fan on the independent two-cut net

Finite diagnostic, not a production route. [Protocol](turning-sweep-protocol.md)
`14f27f33`, after the [independent bridge](independent-sweep-rails.md)
`bd9fdb8d`. The old audit had not allowed a new knot, a modified fitted
wall or a vanishing speed. The fan needs all three. It changes the working
cell graph, not the CAD history, logical block count or tip valence. It
is **not** a nonsingular U-shaped atlas or a cure for all projected ends.

## Results

| History and construction | C0 | C1 | C2 | Working cells | Controls |
|---|---:|---:|---:|---:|---:|
| Rounded, independent | 66 | 377 | 539 | 554 | 5,566 |
| Rounded, fan | 54 | 389 | 539 | 566 | 5,650 |
| Plain, independent | 48 | 112 | 254 | 277 | 4,144 |
| Plain, fan | 42 | 118 | 254 | 283 | 4,198 |

Same original keys, minimum order over all fragments. Rounded 86–97 gain
one order, including six of the 28 oblique opening joins and six previously
proportional but locally dependent joins. Plain 56–61 gain one order. No
loss. No new C0: on the rounded case all working contacts, including those
inside logical pieces, go from 108/419/592 to 96/453/596 (C0/C1/C2). The
26 additions comprise 12 new longitudinal and 14 transverse contacts. The
plain totals become 68/155/256. Maximum support 16 cells on both. C1 is a
**scalar-column** result in the new parameter metric, not continuity of
physical gradients through a singular edge. The two remaining interior tips
and the terminal crossed taper were not changed.

| Test | Added axial width (µm) | Total plane profile bound (µm) | Material change (mm³) |
|---|---:|---:|---:|
| h=1/32, initial coarse certificate | 0.155035 | ≤0.857 | +0.000006060 |
| h=7/64, exploratory factored certificate | 1.078868 | ≤0.943 | +0.000259766 |

Both rows give the same join counts. The material difference from each
independent net is computed by integrating y dx exactly on each side times
its height. No intersection displacement bound. The first run used
`94d1834d`, rounded first, then the reserved plain prefix. At `52450e69`
the coarse bound on 1/16 was 1.310 µm, rejected. The subsequent factored
check `beab655c` has **no new holdout**. At 1/4 it rejected the 1.993 µm
bound before publishing a candidate. These failures mean insufficient proof,
not measured deviations. The wider accepted slice is still very thin.

## Construction

Detect the leading free slab whose adjacent depth cells lose their mutual
neighbour at a fork. Insert a complete slice just downstream, retaining
all cross-sectional adjacency of the split side. Map the unsplit depth
metric to a continuous signed coordinate d with zero on the fork, using
the stored neighbour ratios. Let F=(d/max|d|)². On the common station the
incoming and outgoing longitudinal handle offsets are −aF and bF in x,
zero in y and z. Here a is half the incoming abscissa handle length and b
is h times the old first outgoing handle length. The resulting face uses
ratio a/(a+b); at the rail both vectors vanish. This avoids assigning
opposite slopes to one nonzero vector. Interior height handles move too.

Use the common trace columns for the first new interior layer and copy the
independent split-side columns for the second. Restrict the old outgoing
cubic exactly to [h,1]. At the inserted knot use the h/(1−h) left-to-right
length ratio. Correct the following sweep metric for the shorter span.
Solve the shared control constraints exactly and refuse inconsistent rows.
Reread the complete net. Independently check original incidences by following
new paths, face orders, restrictions by the blossom formula, unchanged
outside rows and points, all affected homogeneous coefficients, local ranks,
unity, nonnegative extraction, positive weights, support connectivity,
metric cycles and every box-column jet. Old prism contacts are untouched.

## Geometry and regularity

The new wall on the near interval is the old cubic restricted to [0,h]
with its first interior handle set to the tip. It is not the identical
physical curve. For P(t)=A+Bt+Ct²+Dt³ compare against P(hg(u)) with
`g(u)=2u²−u³`, increasing from zero to one. The linear part cancels.
Initially bound |u^m−g^m| by one. In the follow-up, since 0≤g≤u,

    0 ≤ u^m−g^m ≤ m u^m (1−u)² ≤ m/16, m=2,3.

Sum the remainder bounds over x and y, then add the inherited
sqrt(2) APPROX/2 from the quantized sketch fit. Compare by squaring in
rationals. This comparison uses correspondence along the curve, not fixed
x. The far restriction keeps the original corner handles up to scaling.

The orientation oracle forms the polynomial determinant numerator by
integer power expansion, independent of the extraction solve. For coordinates
P/W in axis order (sweep, height, depth), W depends only on height. Test
`(P_depth × P_sweep) · (W P_height − W_height P)`; denominator W⁴ is
positive. Re-expand at the actual tensor degree. Nonnegative coefficients
and the active indices on all 27 open strata certify the whole cube, not
samples. The old fillet zeros retain their strata and orders. All new
zeros are on a single fork rail. The minimal nonzero coefficient indices
in the two inward directions are (1,0) and (0,2), also at the height ends:
the determinant scales as s+v² for distances s from the station and v
from the fork in the transverse parameter. No entire face collapses.

The two new monotone wall traces separate strictly after their common tip,
extrude over the same heights and meet the far restrictions. Leading and
far end faces remain fixed. On the outer sides only the sweep speed along
planes or the unchanged rational fillet fibres changes. Planar caps retain
ordered ordinates; all these traces meet on their common edges. The outer
shell therefore encloses the same region except for the stated wall change.
Matched internal faces cancel. The boundary degree is one in the modified
material and zero outside; positive interior orientation excludes overlaps
and holes. This relies on the admitted source shell, not arbitrary dumps.

A strict closed-cell positive Jacobian **fails**. Locally 1/(s+v²) is
integrable (integrate first in s; the remaining logarithm is integrable),
but this is not field or quadrature qualification. No solve, conditioning,
convergence, general transfer, host change or default is claimed. In
particular do not use the C0 count to choose a mechanical partition alone.

## Reproduction

Use the materialized input dumps from the preceding replay. Use new output
directories. The runner defaults to 1/32; since `beab655c` it uses the
factored bound even at that knot. Use `94d1834d` for the original bound.

    p=scripts/experiments/turning_sweep
    src="$HOME/solidcraft-artifacts/mixed-sweep/independent-rails/isolated"
    out="$HOME/solidcraft-artifacts/mixed-sweep/turning"
    python3 -Bu "$p/replay.py" "$src" "$out/verified"
    python3 -Bu "$p/replay.py" "$src" "$out/wide" 7/64
    python3 -Bu "$p/volume.py" "$src" "$out/verified"
    python3 -Bu "$p/volume.py" "$src" "$out/wide"
    python3 -B "$p/test_fan.py"

Use `fan.data` and `fanplain.data` only as diagnostic nets. The six tests
include 50 seeded transformed analytical determinants, orientation reversal,
wrong singular strata, changed handles, no opening, inconsistent equations
and refused publication. The 50 tests qualify the determinant oracle, not
a general construction. No tracked geometry or production kernel was edited.
