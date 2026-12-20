# J2c — freeze: top perimeter round on rectangular stock

Claim, base `f3c043a1`, offline. No interaction trial, mechanical claim or
production decision. Test the meridional quarter-disk template described in
[the ordered handoff](../capabilities/recipe-hex.md). Only one full perimeter
operation, four straight stock sides, equal round radius R, mitered adjacent
cylinders, positive height H>R, spans A,B>2R in the oriented sketch frame.
This is stock alone, not the finished two-sweep body.

First take C4 with (A,B,H,R) = (18,14,10,2) mm, then the original stock
and round alone from the frozen [J0 archive](recipe-rails-protocol.md)
(section.base.outer, height and whole outside fillet). Reserve i=1..8,
(A,B,H,R)=(14+2i,12+i,10+i,1+i%3) mm after both knowns. No tuning.
Independent checks must include each case, proper sketch-frame rotation,
translation and uniform scale, and byte-repeatability. Also 50 seeded
admissions, copies and atomic dimensional and resource refusals.

Use a positive rational quarter meridian split at half of the usual rational
parameter `(1−t²,2t)/(1+t²)`, with three quads in the meridional disk,
an internal junction at (2R/5,2R/5), half radial and vertical stations.
Sweep along the actual varying side length over the full miter. Use core
interval counts ceil((A−2R)/(2R)), similarly B, and ceil((H−R)/(2R))
below the round. Degree at least two in each parameter, budget 12000
hexes per case. Require a fully proved solid, all positive weights,
positive determinant and κ₂ ≤ 50 over **every** closed element, exact
paired homogeneous traces, correct coverage, two nonempty arc intervals
and both contact lines per side. No propagation or fitted field claim.

Independent readback: count incidence on emitted coefficients with signed
face symmetries; verify cylindrical locus on the full outer faces by exact
polynomial identity, perimeter limits and miter correspondences. Numerical
vetoes: sample corners and centre, compare determinants and condition
against certified bounds. Integrate volume (Gauss order 12 or higher for
the rational term) to relative 1e−9 versus the integral of the section
area: AB(H−R)+abR+(a+b)πR²/2+8R³/3, a=A−2R, b=B−2R. Retain all failures.
