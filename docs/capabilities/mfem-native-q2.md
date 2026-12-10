# Optional serial MFEM elasticity on native Q2 analysis cells

Kind: Capability. The SolidCraft mechanical job supplies an isotropic
homogeneous material, componentwise zero displacements, constant vector
tractions and the Gauss count. The common resolver identifies complete
parametric sides and supplies their patch ordinals. Lengths are mm, stresses
MPa, forces N and energies N mm.

The adapter accepts a checked native Q2 analysis view with one nonsingular
tensor Bézier span per parent or an equivalent exact oriented cell manifest.
It renumbers tensor controls and identifies the global topology from paired
boundary coefficients. Each complete rational trace requires one positive,
constant projective ratio. Ratios must compose to unity on each graph cycle.
The resulting common homogeneous gauge preserves the rational map and
analysis basis in exact arithmetic. Knot spans are normalized to [0,1] and
exact homogeneous controls are converted to binary64 on output.

MFEM independently assembles and solves the serial linear system using its
NURBS geometry finite element space. All interpatch traces have C0 displacement
continuity. Geometric certification and general singular-map admissibility
remain upstream obligations. Unsupported degrees, partial sides, inconsistent
interface weights, incomplete boundary coverage and unrestrained rigid motion
produce refusals. Jacobian samples and Gauss integrals are numerical checks.
No design volume or native history changes during export.

See [usage](../../tools/mfem/README.md), [fixed qualification checks](../reviews/mfem-native-q2/qualification.md)
and [results](../reviews/mfem-native-q2/README.md).
