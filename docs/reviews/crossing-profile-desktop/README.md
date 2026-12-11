# Crossing cuts on the saved filleted pocket

Capability reception baseline: SolidCraft 0.52.0, plugin 0.6.3, source tree
`29ec3c98`. Both source sketches were created in isolated graphical sessions
on copies of the saved 8 × 8 × 5.25 mm pocketed plate. They have four drawn
straight edges and the eight projected boundary curves of the x=0 host face.
The original file has SHA-256
`f8cc39734129b6395ea3e4ed0b9d7a6de5327c483303642f2b73dbb6ea569a24`.

Pick x=0 at (0,3,2) and attach the sketch. In sketch coordinates draw a
rectangle from (−4−a,3.5) to (−4+a,4.25), then finish the sketch.
Select it for a 4 mm subtractive extrusion into +x. The crossing touches
the flat floor at z=3.75. Its wall intersection reaches x=3.2 at y=4±0.6
for A and x=4−√3/2 at y=4±0.5 for B. Both terminate at x=4.

| Case | a (mm) | Analytic remaining volume (mm³) | SMLib Boolean (mm³) | Independent OCCT Boolean and STEP reread (mm³) |
| --- | ---: | ---: | ---: | ---: |
| A | 0.6 | 328.244020920872 | 328.244020920872 | 328.244020920528 |
| B | 0.5 | 328.760576105221 | 328.760576105221 | 328.760576104852 |

The volume removed is 4 × 2a × 0.75 minus the overlap with the existing
pocket. That overlap is the integral of √(1−s²) for s from −a to +a, times
0.5 mm (the vertical length above the floor). Both independent Booleans
produce one closed solid. FreeCAD/OCCT 7.8.1 reports both native OCCT
results valid. The protected region z≥4.5 covers the entire opening fillet.
Intersecting the before/after solids with this guard and subtracting the two
bands in both orders leaves zero solids in each direction.

The native 0.6.3 operation refused both crossing cuts and the before/after
host measurements matched. These are geometric references for testing a
candidate native construction.

## Reproduction

Save each sketch before attempting the cut. In the submitted copies, each
sketch is feature 8. The same point (−4,3.875) selects its interior. The
committed SolidCraft command file uses the host Boolean as the first oracle.

```sh
solidcraft-cli run solidcraft-reference.json --in A.sc --out A-host.step \
  --results --json-out A-host.json
solidcraft-cli run solidcraft-reference.json --in B.sc --out B-host.step \
  --results --json-out B-host.json
python compare.py source.step results
```

The Python invocation requires FreeCAD's Python environment. Supply the STEP
embedded in the pre-cut document's visible native body as `source.step`.
Compile `volume.cpp` against OCCT and run it on each independent result
to reproduce adaptive Gauss–Kronrod volumes at 1e-5, 1e-8 and 1e-10.

For the native reception, the candidate must produce the new volume in
SolidCraft, retain the previous pocket and its fillet, replay its sidecar and
export one valid closed solid. Repeat the protected-band check against the
candidate's displayed STEP. The two independent Boolean outputs serve as
oracles only.

## Exact rational crossing on the native geometric kernel

The first reconstructed A solid (geometry revision `c6d25fff`) exported
a valid, closed single solid. Adaptive OCCT integration reported
328.2440209208719 mm³ at both 1e-8 and 1e-10. OCCT found zero solid
components in either directional difference with the independent Boolean
oracle, and in either directional difference with the original protected
band at z ≥ 4.5 mm. This band contains the complete original opening fillet.
