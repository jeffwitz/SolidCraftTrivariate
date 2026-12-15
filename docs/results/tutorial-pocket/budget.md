# Near-equal free displacement budgets on the pocket

[Selection fixed before solving](../pocket-budget-protocol.md) · [Same-grid comparison](continuity.md)

The seven-way split was selected by predicted dimension, without using
the stresses. The feature hash matches the original protocol. In the
mechanical job only the temporary cell limit changed from 4096 to 8192.
This was a solve in the FieldCraft study panel. No parent was subdivided
persistently. The 13 original cells produced 4459 mechanical cells.
The 38,655 scalar nodal values expand from 7353 independent coefficients
before supports. The measured 21,048 free vector components are within
the 5% band around 21,912.

Energy is 0.00288202784 N·mm against 0.00288417071 for the retained
fine FEM mesh (56,706 free displacement DOFs on the full solid). The relative difference is −0.0743%, compared with
−0.1566% for C⁰ at four subdivisions. This compares two choices of space,
not a pure continuity effect. Neither the work per unknown nor the
quadrature cost is held constant. See the [walkthrough](../../rtd/tutorials/pocket-study.rst)
for the signed maps, and [numerical checks](budget.json) for the residual,
probe and traction jumps.

## Reproduce

After generating the [baseline files and FEM solution](README.md),
use a new budget output directory (the driver creates it).

```sh
PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 build/fem-env/bin/python scripts/experiments/tutorial_pocket_budget.py build/pocket-review docs/rtd/tutorials/pocket-budget-maps.png
```

The desktop representation uses two display intervals per refined cell.
For the maps, both IGA solutions are evaluated directly at the same physical
locations as the previous section. No interpolation of the desktop image
enters the comparison.
