# Connected rectangular stock arm with a transverse pocket intersection

The native planner extruded the closed L with vertices (0,0), (15,0),
(15,5), (10,5), (10,10) and (0,10) by 10 mm. Its single-span arm occupies
[0,10] × [5,10]. The other parent has two spans and the interface covers
[1/3,1] × [0,1] on its side. A vertical R1 pocket centered at (5,7.5)
has depth 2 mm and an R1/16 opening fillet. The new rectangular sweep is
[4.4,5.6] × [7.5,10] × [7.5,8.5] mm.

The kernel reproduced the source history, cut the arm and certified each
replacement interface against the original neighboring face. Both the
neighboring parent and its design boundary records remained identical.
Rebuilding the complete feature definition reproduced the final native
body, which exported as one closed solid.

| Measurement | Volume (mm³) |
| --- | ---: |
| Filleted source, OCCT | 1243.711474039680 |
| Crossed solid, analytic | 1241.273224594077 |
| Crossed native STEP, OCCT Gauss–Kronrod | 1241.273224594076 |
| Independently subtracted SolidCraft source STEP, OCCT | 1241.273224592818 |

The analytic overlap already removed by the first pocket is
(0.6 × 0.8 + asin(0.6))/2 mm³. The second cutter has volume 3 mm³.
OCCT read one valid, closed solid. Both solid differences against the
independent Boolean were empty. Both differences in the protected band
z ≥ 8.75 mm against the original filleted stock were also empty.

Set `SOLIDCRAFT_CROSSING_L_WITNESS=/absolute/path/L-history` when running
the test to retain its native revision and STEP. Run the independent oracle
with a Python environment exposing FreeCAD and Part:

```sh
SOLIDCRAFT_CROSSING_L_WITNESS="$PWD/L-history" cargo test --profile iter --locked --offline --test transverse_profile_cut
python3 docs/reviews/connected-crossing-profile/check_solids.py L-history-source.step L-history.step
```

The initial 50-case mixed corpus stopped at input 1 (double scale, bounded
circle contacts) because the normalized integer homogeneous net exceeded
i64. The retained regression distinguishes this atomic refusal from any
other error. The expanded 100-case corpus checks exact and bounded cuts in
the same connected topology and compares the revision on every refusal.
The final integration suite passed all 14 tests. Of the 100 connected
inputs, 50 exact and 25 bounded contacts were admitted; the other 25
returned the checked i64 capacity refusal with the prior revision intact.
