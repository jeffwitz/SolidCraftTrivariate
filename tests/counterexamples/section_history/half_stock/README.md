# Whole-stock containment counterexample

Expected certificate result: `refused` (or `indeterminate` if the proof budget
cannot decide). The supplied section is the rectangle `[-1,1] × [-1,1]` over
`z ∈ [0,1]`. The SolidCraft history is an additive box `[-2,2] × [-1,1]` over
the same height. Its centre lies inside the supplied section, and every
supplied block point lies inside the stock, while half the stock material is
missing. This distinguishes local cell inclusion from whole-source coverage.

The controls are a degree-1-by-degree-1 rational patch with unit weights; the
files use only integer coordinates and exact layer heights.
