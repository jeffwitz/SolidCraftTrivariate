# Local crossed-cut construction and derived conforming analysis

The saved SolidCraft revision `48141c4d` has 59 persistent parents. The replay example reads it, compares its serialized contents and replays its definition using its original validation context. Replacing the same transverse cut creates a new revision with locally maximal axial intervals. The old file remains content-addressed and unchanged. Both bodies use the same certified cutter approximation at the irrational intersection.

## Same desktop pocket, same Rust calculation

Both runs use the stored design faces `start` and `end`, E = 74,500 MPa, ν = 0.27, traction (0, 0, −1) MPa, polynomial Q2/C0 at h0 and automatic Gauss/Duffy at q8.

| Observable | Prior layered constructor | Local intervals and route C |
|---|---:|---:|
| Persistent parents | 59 | 27 |
| Conforming field cells | 59 | 59 |
| Volume integration boxes/prisms | 77 | 77 |
| Volume quadrature points | 39,424 | 39,424 |
| Scalar / free vector DOFs | 724 / 1,947 | 724 / 1,947 |
| Integrated volume (mm³) | 328.759151584616 | 328.759151584629 |
| Applied axial force (N) | −60.453436418409 | −60.453436418409 |
| Axial support reaction (N) | 60.453436418417 | 60.453436418417 |
| Strain energy (N·mm) | 0.002037217716461283 | 0.002037217716461314 |
| Relative residual | 9.25e-13 | 8.73e-13 |

One invocation per input under concurrent build load took 3.15 and 5.71 s respectively with 18,752 and 18,232 KiB peak RSS reported by GNU time. These observations include startup, preparation and solve. They do not measure a crossover in efficiency.

## Reproduction

From the repository root, extract the saved input into a fresh directory. The script creates its output directory and refuses to replace an existing one.

```sh
unzip docs/reviews/local-atlas/crossed-inputs.zip -d route-c-inputs
contour=$(python3 -c 'import json; print(json.load(open("route-c-inputs/crossed.json"))["edits"][-1]["request"]["profile"]["id"])')
docs/reviews/local-atlas/replay.sh route-c-inputs/crossed.json "$contour" route-c-inputs/crossed-job.json route-c-results
```

[History edit and subsequent local cut](../conforming-route-c/history.md) · [Small intervals and cut count](../conforming-route-c/t-junction.md)

## SolidCraft and STEP

The WASM plugin built the crossing from a sketch in a separate SolidCraft desktop session. The saved/reopened isolated part has 27 parents. OCCT 7.8.1 gave 328.7591515839893 mm³ for the embedded STEP and 328.7591515839891 mm³ for the host export. Both directional differences against the previous 59-parent geometry had zero solid components. These observations compare the two representations of the bounded crossing, not the unapproximated ideal cylinder/plane intersection.

On an L stock drawn in SolidCraft, the cut was placed on the regular arm. The reopened part has 28 parents and volume 1241.2732245940765 mm³. Its untouched neighbour was preserved. The post-crossing opening-fillet replacement also succeeded on the isolated part. The bottom outside chamfer returned `native_cap_no_plain_span`; it is still outside this construction's edge-treatment capability.
