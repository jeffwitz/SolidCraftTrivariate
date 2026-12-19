# Native wall THB on the complete first-jet crossing

Claim only. [Freeze](../../../docs/results/fitted-wall-thb-protocol.md) ·
[Results](../../../docs/results/fitted-wall-thb.md). No change to production,
the STEP, the solve job or the existing first-jet extraction. This is a
**direct sum** with a truncated hierarchy on selected material charts. It
is not truncation of the original global signed Hermite columns.

## Replay

Run the [full jet setup](../full_jet/README.md) through `jets.py`. Use that
work folder as `$T`, its `PYTHONPATH`, release binaries, MKL environment
and thread settings. `$A` is the original opening-bevel folder including
`cells.json` from physical-grid-cells. The new solve never reads archived
displacements. Use Python 3.12, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.12 with
mpmath, Matplotlib, and LP64 MKL. The run used the opening-bevel virtualenv
with the two system packages sympy and mpmath on a separate import path.

```bash
set -eu
export H=$R/scripts/experiments/fitted_wall_thb
export PYTHONPATH=$H:$PYTHONPATH
export MPLBACKEND=Agg
export B=$(mktemp -d)
cd "$B"
ln -s "$T"/{auto.json,feature.json,job.json,planes.json,space.npz,audit.json} .
python3 "$H/mark_wall.py" "$A" 4
python3 "$H/wall_space.py"
python3 "$H/test_wall.py"
python3 "$H/test_lift.py"
python3 "$H/assemble_wall.py"
python3 "$H/ladder.py" 6 8
python3 "$H/assess_wall.py"
python3 "$H/wall_reach.py" "$A"  # post-score only, needs the archived q8.json
python3 "$H/plot_section.py"
python3 "$H/plot_wall.py" .
```

`mark.json` is checked against the selected native indices, sides, and
projected masks frozen before loading. Run only on the specified CAD revision
and matching exact base. The two bulk orders are cached separately; `6` and
`8` refer to composite wall integration and use bulk orders `10` and `14`.
The two calls can also run separately on the same cache with different
orders. The directories `base`, `seed`, `one`, `two` hold reactions, relative
residuals and coefficients lifted into the same finest basis. The final
reader processes all eight fields. An exit code of zero is not a mechanical
pass. Without the solve, verify the principal-stress readback of the
archived lines and regenerate the plot with `python3 "$H/plot_wall.py"
"$R/docs/results/fitted-wall-thb"` using the above paths.

## Construction

1. Recompute the opening-bevel transverse curvature marks and nested masks
   from the original fitted domain (not the published THB coefficients).
   Project a native section panel centre into the physical mask at that
   depth; both it and all ancestors must be selected. Physical distances
   drive marking, not the THB basis evaluation or integration.
2. On the exact retiled nets admit regular polynomial layer pairs with
   unflipped matching `(u,v)` sections and a common axial meeting plane.
   In this benchmark the sweep is physical Y, affine in local `w` with
   possibly varying length. The other coordinates X,Z are the same map of
   u,v in both layers. The common free wall is one of v=0,1. No rail chart
   receives a local correction. Material and topology are unchanged.
3. Extract Q2 cardinal THB on `[0,1]^2` with the existing truncated dyadic
   extraction. Remove two boundary indices at each u end, and at the v
   end opposite the free wall, at every active level. The corresponding
   finest boundary coefficients must be zero too. Thus value and all
   first derivatives vanish there. Verify rank, and `B P = R A` for the
   old and new finest-grid extraction matrices A,B, cardinal subdivision R
   and hierarchical prolongation P. A surviving coarse coefficient is
   retained; the lost contribution is carried by the new fine coefficients.
4. Extend each section function in both layers with two Hermite factors.
   For r the normalized distance from the meeting plane and Y0 its axial
   position, they are `(1-r)^2(1+2r)` and `(Y-Y0)(1-r)^2`. At the join
   their value/physical-axial-derivative pairs are `(1,0)` and `(0,1)`.
   At the far ends both first jets vanish. The physical transverse gradients
   at the join coincide because X,Z and their derivatives agree, and Y0 is
   constant. In the interior differentiate r as a physical field, not by
   holding the varying thickness fixed. Adjacent pairs may share a layer;
   a pair is invisible to the other pair's meeting jet.
5. The local sum is independent of the original space: any common trace
   or axial derivative at a join must be analytic in `(u,v)` (the old
   physical polynomials pulled back to a polynomial section). If it also
   belongs to the piecewise Q2 hierarchy, it is a single Q2 polynomial
   everywhere. Its double zeros at both u ends imply zero. The two sets
   of independent section coefficients then vanish separately at every
   join. This argument relies on the admitted geometry and end conditions.
   It does not imply good conditioning or uniform approximation quality.
6. Integrate the enriched cells on the disjoint finest live leaf prisms.
   Evaluate section splines via their finest cardinal coefficients, including
   truncated ancestors. Coordinates on internal dyadic lines admit either
   trace. The other 830 cells keep the base quadrature; every new function
   has zero load/clamp trace. Assemble once per order and restrict K and f
   to each lower space by congruence. Do not mix different quadratures
   when testing monotonicity or the correction energy identity.
