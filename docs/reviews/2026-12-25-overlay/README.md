# Public overlay regressions

[Development replay](public.csv) of the seven hand-authored examples
in the external review archive, each at original scale and under the
existing quarter-turn, translation and double-scale transform.
Neither private draw is used. See the [external verdict](../../results/external-overlay-review.md)
for provenance. These rows test regressions only.

- Group 1 uses explicit normalization, including an already balanced
  control. Fixed-clock replay of the saved copy reproduced the serialized
  native body byte for byte.
- Group 2 uses bounded mode. Displacement bounds are in micrometres
  in the input frame. Only these rows compare against a moved tool.
- Groups 3 and 4 use ordinary exact columns.

All volumes are in original-frame mm³. SolidCraft CLI builds the
nominal reference from box and cylinder dimensions. FreeCAD reads the
STEP files and checks each single solid. Missing and extra are directed
Boolean difference volumes against the indicated target. For adjusted
rows that target is the independent FreeCAD construction with the
certified tool shift. A zero there does not mean exact nominal material.
Host volume delta is native quadrature minus the original SolidCraft
volume. Small round-off differences depend on the STEP reader.

Run in a Python environment containing FreeCAD and Part with
`solidcraft-cli` on PATH. Use a fresh output directory.

```sh
cargo build --profile iter --offline --locked --example layered_section
python3 -c 'import sys; sys.path[:0]=[sys.prefix+"/lib","scripts"]; from pathlib import Path; from check_external_overlay import run as invoke; invoke(Path("target/iter/examples/layered_section").resolve(),Path("/tmp/overlay-public"))'
```

## Mixed and round stock controls

[Additional replay](mixed.csv) contains the seven public histories
from `Revue_26737152c_pour_Astra.zip` and the same transformations.
The command above now runs both sets. Group 5 combines an open cut
and a counterbore. Group 6 has off-centre bores in a smooth disk.
All use exact mode against nominal SolidCraft STEP. These are development
cases. No private histories or estimates from the third draw enter the test.
