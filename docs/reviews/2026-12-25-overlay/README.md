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

## External review of the preceding revision

The reviewer supplied `Revue_26737152c_pour_Astra.zip`, SHA-256
`4e8d9589cf6868865dbd07f3dd9f69e55f4642eb0ee785ebc8cfb6b4049dba91`.
The exploratory third draw was fixed before measurement by the reviewer.
The private inputs and per-body evidence are not in the archive.
These results concern `26737152c` only. Do not combine them with
the frozen external verdict or treat them as post-fix measurements.

| Group of 100 | Exact | Exact or bounded | Reparameterized and aligned |
|---|---:|---:|---:|
| Separate or nested | 90 | 90 | 82 |
| Intersecting | 66 | 96 | 66 |
| Mixed | 46 | 61 | 47 |

The reviewer reported no wrong solids when bounded results were
compared to the displaced references. Nominal Boolean differences were
unreliable for near-coincident faces. The reviewer's prototype recovered
18 mixed histories on the same inputs. Its 79/100 is not an estimate
for the production changes.

On the 195 aligned bodies the reviewer reported zero non-proportional
denominators among 10,388 internal walls and 24 among 2,733 inter-column
walls. Non-nested contour knots affected 102 and 18 respectively.
The 125 bodies free of reported contour defects are candidates for a
second-direction trace audit. Require exact restriction on partial walls,
both knot directions, orientation, denominator agreement, compatibility
at shared edges and a global constraint check before a strong Q2 solve.
Matching coefficients directly requires identical trace spaces. Nested
spaces may need exact prolongation. No mechanical result follows from
these counts.

## Combined development controls

[Additional disk checks](seats.csv) enlarge the first bore of each
public disk over the top half of its depth. The reproduction command
above includes these four combinations and their transforms.
Two disks previously lacked an axis-aligned separator. The oblique
proposal resolved those gaps but refinement cost remains important.
On the original second and fourth disks with the additional recess,
one column respectively grew from 36 to 576 and from 39 to 312 spans
at level C. This is a geometry check only.

A separate seeded test on two close openings in a rectangular plate
initially failed to find a dyadic grid for indices 2 and 36. Taking
the first layout within the planar limit left highly anisotropic
patches. Comparing the certified planar distortion across the
additional directions before the height check passed all 50 cases
without changing the original generator, cost bounds or acceptance
limits.
