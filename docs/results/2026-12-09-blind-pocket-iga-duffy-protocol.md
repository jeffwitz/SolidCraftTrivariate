# Claim: Duffy reference integration for compact blind-pocket IGA errors

## Status

This is a separately preregistered secondary integration protocol for the
manufactured-solution error integrals in
`2026-12-09-blind-pocket-iga-protocol.md`. It does not replace or reinterpret
the original fixed Gauss-20/adaptive-subdivision method. All results from that
method, including indeterminate results at its depth-8 limit, remain in the
record. No Duffy result is reported in this file.

## Frozen scope and unchanged gates

- Use only the exact compact and regular Rust-generated body JSON files and
  their recorded SHA-256 digests in
  `2026-12-09-blind-pocket-iga-protocol-addendum.md`.
- Keep the same manufactured field, isotropic material, L2-projected exact
  boundary trace, quadratic C0 analysis space, q5/q8/q12 assembly rules and
  refinements 1/2/4/6.
- Keep the original acceptance requirement: the independently integrated
  energy-error norm must decrease under refinement for both bodies.
- Do not change any threshold in the original protocol. This method supplies
  an additional independent error integral only; the original q20/depth-8
  gate is reported separately and remains failed wherever it was
  indeterminate.

## Frozen Duffy transformation

The compact central map has four declared transverse singular corner edges,
parallel to the extrusion parameter. On each refined knot-span rectangle in
the two transverse parameters:

1. If the rectangle touches more than one declared corner, subdivide it into
   four equal rectangles until each resulting corner rectangle touches at
   most one declared corner. Rectangles without a singular corner use the
   tensor Gauss rule directly.
2. For a rectangle touching one corner `(u_c,v_c)`, split the rectangle into
   two triangles along the diagonal from that corner to the opposite corner.
   Let `h_u,h_v` be its widths, `s_u,s_v` the signs pointing inward, and
   `(r,t)` range over `[0,1]^2`.
3. Map the first triangle by
   `u=u_c+s_u h_u r`, `v=v_c+s_v h_v r t`; map the second by
   `u=u_c+s_u h_u r t`, `v=v_c+s_v h_v r`. The transverse parametric
   Jacobian is `h_u h_v r` in both cases. Integrate the extrusion parameter
   over its actual knot span with the ordinary tensor Gauss rule.
4. Evaluate the exact Rust NURBS maps and the solved analysis field at the
   mapped points. Do not regularize the geometric Jacobian, omit a cell or
   sample the singular endpoint.

Use tensor Gauss-20 and Gauss-24 on `(r,t,w)` as two independent estimates
of each displacement-error-squared and energy-error-squared integral. The
reference integral is considered numerically converged only when the relative
difference between the q20 and q24 estimates is at most `1e-8` for both
integrals. Otherwise report it as indeterminate. Use the q24 estimate for the
reported norm only when this convergence check passes.

The regular nine-parent representation uses its actual knot-span cells with
ordinary tensor Gauss-20 and Gauss-24; it has no declared corner singularity
and receives the same relative convergence check.

## Reproducibility

Record the adapter commit, exact body hashes, refinement, assembly quadrature,
reference quadratures, convergence differences, environment and wall time.
Run the new method first on level 1, q5 for each body as an implementation
check. Only if both estimates are finite and the Duffy q20/q24 convergence
check passes may the remaining q/refinement cases be run. A failed
implementation check is reported without changing the map, the field or the
frozen thresholds.
