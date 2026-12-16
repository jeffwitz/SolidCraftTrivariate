# Claim supplement · subdivide each volume panel fourfold

Freeze on 6627c579 before measuring any fourfold rule, cutoff band or
screened marking. The [first protocol](thb-marking-quadrature-protocol.md)
is closed. This supplement tests a new comparator and set stability.
Do not reinterpret either earlier protocol. In particular known q6, q10,
R and S results informed the choice of diagnostics and are not blind.

## Cases and controls

1. Replay the three crossed and two L marking states from the first
   protocol with identical inputs and parameters. Check against the
   published q6 counts, energy and residual sums. Reuse the crossed
   coefficients where available. Regenerate the L fields.
2. Run a fresh hold-out last. Build the U with a tilted square and a
   circular through hole using the **u** option of the [generator](../../scripts/experiments/marking_quadrature/heldout.rs).
   Use the first q6 state, initial count 13, depth limit 4 and budget
   90,000 vector components. The job is the crossed job with traction
   (-0.5, 0.6, -0.75) MPa. Before freezing, the variant **u-round**
   with an additional 0.4 mm top fillet on hole1 was refused during
   CAD setup (`native_cap_cell_folds`). The unrounded U passed CAD
   certification. No mechanical outcome was inspected. Keep any failure.
   SHA256 of feature and sorted job with trailing newline, respectively

```
b3cbf155fc725afd6f9c690cb9aa43e9c03507856eb9609b58365a0a5fcf0e28
71f58de10285c3c8ea092808f5d66bd52db687fc670a6b6dde60aa6459a94148
```

Generate each state only by the original q6 decisions. Hold the vector,
layout, probes, extension, boundary residual and load fixed. Compare
order six on the original panels (P) with Gauss six after splitting
**every panel on each axis into four equal parts** (F, exactly 64 times
as many volume points). Neither q24 nor an increase of field DOFs.
F is a sensitivity comparator with the same potential binning bias.
Use the first study's independent S implementation with two unequal
subpanels per direction on the U. Check S and F with the tighter
cross-control mass gates from that study. Record CPU environment and
elapsed quadrature times for context only.

## Gates

Use Dörfler marking at theta 0.5. Retain the first study's bidirectional
mass gates (capture ≥ 47% and equal-count loss ≤ 2 percentage points)
and flags (strong-set difference > 0.5% of free DOFs, or split count
change > 10%). S versus F requires capture ≥ 48% and loss ≤ 1 point
on the new U or its comparison is inconclusive. Require at least 90%
of each set retained by the other, both for raw marks and for actual
parent splits after closure. Report intersection, both sizes, exits,
entries, symmetric difference and Jaccard distance. Evaluate per state,
without averaging away failures. Keep mass and membership verdicts
separate. No assertion about pointwise stress accuracy, FEM error or
speed. There is no new displacement solve for any quadrature comparison.

## Cutoff and low-cost diagnostic

For each rule use the normalized squared contributions and the weight
of the last selected leaf as the cutoff. Count intervals between P and F
intersecting the closed interval between the two cutoffs. This is a
retrospective numerical band, not an enclosure of unknown exact values.
Include ties. Verify it contains every switch. Record its size and its
share of the P mass.

If the raw sets differ, test a prospective screen without using F to
build it. Use q4 and P for the same interval test. Re-evaluate the **raw**
squared contributions of those leaves only with q10, then normalize and
remark the entire vector. Compare that selection and full q10 against F
using the same membership and mass gates. Record how many P/F switches
the screen would have detected. This offline experiment can extract q10
values from a full pass. No cost saving may be inferred from leaf count.
Only pursue a local implementation if P fails a gate and the screened
variant clears all mass and membership gates without a larger symmetric
difference than P in any tested state. Otherwise stop and retain the
existing defaults. No tuning on the U, no claim of exact separability.
