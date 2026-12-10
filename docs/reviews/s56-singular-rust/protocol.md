# Singular pocket Rust acceptance

Run the unchanged native sharp and filleted pocket fixtures with the polynomial
cellwise Q2 displacement and the S5.5 history job, changing only its quadrature
order. Use tensor q8/q12 and local Duffy q8/q12/q16. Compare uneliminated
stiffness in a common coefficient basis (by congruence), nodal displacements,
interior stresses, resultant and reactions. Check relative K ≤ 1e-10 at a
matched rule and order, relative displacement and interior stress ≤ 1e-7,
relative energy and force balance ≤ 1e-8. Require that q12 agrees with the
analytical area of the loaded cap within 1e-7 relative. Record Frobenius
differences from q16 separately for each rule; these are quadrature sensitivity
diagnostics. Admit only finite positive volume quadrature weights and the
original five native parents. Preserve all unsuccessful comparisons.
