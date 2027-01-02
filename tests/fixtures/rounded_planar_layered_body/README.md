# Certified sections of the six public parts

For each part:

- `NAME.blocks.json`: rounded blocks of the plan section, in the format of `examples/certify_rounded_planar_section.rs`.
- `NAME.layers.json`: `z`, the heights that separate the layers (mm, from the bottom), and `material`, one row for each
  block in the same order, one boolean for each layer: true where the block holds material.
- `histories/NAME.json`: the SolidCraft history that the part comes from.

A solid cell is one block over one input height interval that holds material.
A parent run is one maximal consecutive sequence of occupied intervals in one
block. Coordinates are in mm. The layouts come from a floating-point
prototype. They are inputs, not references: another valid layout is as good.

| part | blocks in plan | occupied block-layer cells | parent runs | volume in SolidCore (mm3) | relative gap |
|---|---|---|---|---|
| rod_tangent | 20 | 52 | 20 | 1850842.4149 | -5.3e-08 |
| flange_eight_holes | 64 | 72 | 64 | 241117.2362 | +1.9e-08 |
| lever_tangent_top | 21 | 37 | 21 | 120510.7928 | -2.8e-09 |
| tube_on_plate | 71 | 103 | 71 | 267193.5458 | +3.2e-09 |
| rod_web_from_minus_10 | 86 | 230 | 86 | 1770042.7185 | +1.1e-08 |
| rod_three_eyes | 115 | 307 | 115 | 2209298.3869 | +8.1e-09 |
