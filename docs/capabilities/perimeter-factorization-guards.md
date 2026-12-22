# Perimeter factorization and explicit propagation

Capability · regression coverage only. Reuse the perimeter loss calculation
from `46adee2a`, not its retired constructor. Use today's native section
history for rectangular straight stocks with one complete end contour,
a constant round or an equal-setback chamfer, and no interacting cut.
The saved [protected crossing](protected-rim-layout.md) has a different
layout and proof; these examples do not change it.

* A first treatment and a reduction by half must use the existing parent,
  without an internal interface. After the first edit, require stable
  degrees, lattice sizes and knot multiplicities, not a fixed knot value.
  Reopen, remove and compare with the original revision byte for byte.
  A treatment as large as the depth must fail atomically.
* Check the exact closed-span map classification on quantized inputs:
  regular, or, only for a round, the existing sector class with exactly
  the four contact rails on the requested end. No singular face, new
  construction or qualification for analysis is allowed. A single parent
  does **not** imply a strictly positive closed-span Jacobian.
* For transverse dimensions `a,b` and distance `t` into the treated layer,
  the section has area `(a-2d)(b-2d)`. For a bevel `d=r-t`; for a round
  `d=r-sqrt(r²-t²)`, measured from the tangency plane. Integrate analytically
  and compare with independent order-20 volume quadrature on the actual
  cells (absolute test discrepancy below `1e-7 mm³`). Interior determinants
  are diagnostic only. No production tolerance is changed.
* On a second end with a tangent circular return, selecting its two arcs
  alone must not silently move both straight runs. The existing strict
  request refuses without modifying the operand. Request the tangent chain
  explicitly, verify that flag in the saved second operation and compare
  direct, replayed and STEP data. This separates selection policy from
  the original two-operation replay regression, which failed on `aa0e8316`.

`cargo test --release --locked --offline --test perimeter_factorization --test edge_treatment_complex --test edge_tangent_chain`
checks the two historical seeds, 50 generated stocks per treatment with
translated, rotated and rescaled copies, and the independent replay case.
