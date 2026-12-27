# Claim · shared interior motion and exported Hex20

Freeze before measuring. Review the external Grille_hexa_IGA_pour_Astra.zip
(SHA256 1178a87bd1e99374c7403166eed8183bb1d75f2f6245e78f2cc8bb51fefb7a65).
Use the retained improve routine in points_interieurs, without tuning.
The author has seen all 19 public inputs. Only the transfer to exported
elements has a reserved subset. Keep development and reserved cases as
in protocol.md and lock transfer code before the reserved run.

Replay linear and quadratic motion on the closure grid. Compare 13 by 13
sampled planar angles and determinant signs. Select the higher minimum
sine among sampled-positive candidates, preferring quadratic on ties.
Keep failures. This selection cannot certify the rational maps.

Evaluate the selected displacement at each node of the original 6 mm
Hex20 grid in the corresponding closure rectangle. No new sizing or
connectivity. Require agreement of repeated node motions and unchanged
exterior wall nodes to 1e-10 of the original diagonal. Use the existing
topology checks and FieldCraft full element determinant and quality
readback as in the original protocol. Report all validity failures, marks,
edge ratio and minimum scaled Jacobian before and after. No acceptance
by angle alone. No claim for other grids, stresses or spline smoothness.
Separately check the supplied two cubic energy runs against their own
reported figures. These references are inherited, not independent.
