# C5-P: refining a fixed C0 macro space cannot match the control dimension

Claim handoff, not an obstruction to the geometric template, the pressure
solve, or to all-hex analysis. No change to owner decisions or production.

## Attempts and obstruction

The [wall and traction-jump hierarchy](../results/recipe-field.md) and its
[turn/graded extension](../results/recipe-turn-thb.md) solve on the same
6,574 rational hexes. The stronger target includes *at most* 65,970 free
components (the smaller of the two historical immersed counts). Already
at level zero the conforming lifted quadratic space has 168,765. Matching
faces, a zero base trace and an injective coarse-to-fine prolongation imply
`dim V_fine >= dim V_0`. This is a hard obstruction **for this starting
space**. Neither another marker, an anisotropic knot insertion nor a better
linear solver can reverse the inequality. Eliminating interior unknowns by
static condensation may reduce time; it does not change the dimension of
the approximation space. Do not compare a Schur size to a full field size.

## Options and decision needed

* Keep the verified curved maps. Test a smaller conforming coarse space
  **before** refinement: aggregate regular sweep columns or constrain
  redundant modes with a shared-trace, affine-complete extension. First
  count the independent functions after clamp and reserve a real local
  refinement budget. Then require patch, rank, traction, quadrature and
  held-out checks. A support spanning an interface is not proof of C1.
* Alternatively change the coarse decomposition itself, including mixed
  regular cells only if they actually save independent trace unknowns.
  Freeze a separate geometry validity and coverage audit before mechanics.
* Or retain this route as a fitted diagnostic and compare against a more
  refined immersed space at matched DOF and matched end-to-end time as two
  different questions. Do not replace the original comparator or relax it.

Stop adding levels to meet the original joint criterion. Owner input for
subsequent work: prioritize a reduced starting space or an equal-resource
comparison. Keep pressure P and travel U separate. This does not open J6.
