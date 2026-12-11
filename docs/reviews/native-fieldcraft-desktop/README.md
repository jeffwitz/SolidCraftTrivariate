# Native CAD study opened in FieldCraft

**Capability reception.** SolidCraft 0.52.0, plugin 0.6.1 and stock FieldCraft 0.10.1 ran in separate desktop windows under KWin and an isolated X server. The plugin installation ZIP used for this run has SHA-256 `aac38a5249c10382b55e30ae4feec98910c87f8a968a10fb322d2235ff94ac02`. The FieldCraft executable came from the official Debian package (SHA-256 `8ef8d8994fd9c876ee4322080e5ec52e2dfdbd81838fe988664d9b69d67b6e7a`).

## Reproduce the user journey

1. Launch the packaged desktop with the **Simulation native** launcher. Start with a blank SolidCraft document. Extrude an 8 × 8 mm rectangle to 5.25 mm, attach a circle of radius 1 mm at the centre of its top, cut to a depth of 2 mm and fillet the opening with radius 0.0625 mm.
2. In **Simulation**, select the complete bottom for the clamp and the top for traction (0.25, 0, −1) MPa. Set E to 70,000 MPa and ν to 0.33. Calculate with Rust at q16. This creates a five-parent study with 438 free DOFs and strain energy 0.0026965737961669087 N·mm. For automation of geometry, picking and solve in the live application, the shared [desktop reception](../s57-simulation/desktop_reception.py) supplies `Desktop.build(True)`, `boundaries()` and `calculate("rust",5,label)`.
3. Click **Résultats** in the Simulation ribbon, leave **FieldCraft** selected, then click **Exécuter**. The second application opens with the external result already selected, showing cell von Mises stress, its range in MPa, the point displacement in mm and a deformation factor of one. Select another field in the right-hand Results card.
4. Close FieldCraft using its window close button. SolidCraft keeps the active part. Click **Résultats** again to reopen the same archive.

Steps 1–2 used the control connection to the real SolidCraft desktop. Steps 3–4 and the field drop-down were exercised with mouse clicks. The FieldCraft control socket queried the active display and changed the displacement factor. A wrapper counted actual Rust solver invocations: one after **Calculer**, one total after two openings. The solver JSON and VTU hashes stayed identical, as did the archive hash on reopening. FieldCraft exited with status 0 and the SolidCraft window remained mapped.

![FieldCraft opened from the Simulation ribbon, with its independent window and imported results panel](fieldcraft.png)

## Desktop checks

| Control | Observed on this external IGA grid |
|---|---|
| Scalar and tensor components | Switching from cell von Mises to cell σxx in the actual field menu changed the displayed field. The reader retained the full tensors and the individual components. |
| Deformation | Vector displacement, magnitude and deformation at factor 2000 were selected in the live window; the panel and geometry updated. |
| Colour legend | Follows the selected field. Von Mises on the displayed pocket ranges from approximately 0.06019 to 2.120 MPa. The external display has no manual range setting. |
| Probe | Point picking for external result grids is disabled in this release. The native FEM probe refuses the imported study because there is no solved FieldCraft step. |
| Section | The control command accepts a plane, but the live GUI keeps the full external grid. Two hexahedra on opposite sides of x = 1 both remained visible. A returned plane alone does not qualify clipping. |
| Window lifecycle | A normal close returned to SolidCraft; reopening restored the same result with its original field choice. |

The [portable reception archive](reception.zip) includes the saved CAD document, immutable native revisions, the effective job, calculated VTU and standalone FieldCraft project, run receipts, screenshots and a SHA-256 manifest. The VTU can be opened in ParaView for manual colour limits, cell probing and geometric clipping. The external study does not contain a solved FEM step in FieldCraft.

## Interface discontinuity and scoped upstream requests

Two hexahedra share all four nodes of their common face. A diagnostic cell scalar assigns 1 MPa to one cell and 9 MPa to the other. The actual desktop shows two uniform colours up to the shared edge. On the 1400 × 900 capture, pixels (500,500) and (610,500) have RGB (92,147,255); pixels (675,500) and (800,500) have RGB (255,138,96). This agrees with the renderer using the owning cell index for each corner of each rendered triangle. [FieldCraft external renderer](https://github.com/tangency-labs/fieldcraft/blob/6058f82af98fbfb8524fbd74a55926a6787956b5/crates/engine/src/external_view.rs#L472-L525)

![Two cell values on a shared interface](two-cell-jump.png)

Three small FieldCraft extensions would improve external studies:

- Add a read-only external grid probe. Given a picked triangle, report its owning visual cell and stored values, or the selected point and its stored values for a point field. Include point/cell association and location. The live viewport currently suppresses click dispatch on external grids. [Viewport](https://github.com/tangency-labs/fieldcraft/blob/6058f82af98fbfb8524fbd74a55926a6787956b5/crates/ui-egui/src/viewport.rs#L83-L103)
- Expose optional colour minimum and maximum on the external Results card and in `results.external.view`, with reset to automatic. The present card renders the range as text. [External results card](https://github.com/tangency-labs/fieldcraft/blob/6058f82af98fbfb8524fbd74a55926a6787956b5/crates/ui-egui/src/external_results.rs#L68-L80)
- Pass the external section plane and direction to the live renderer and test the two-cell witness in a desktop window. The live call supplies `None` while the external rendering routine can filter whole cells by reference centroid. Exact interpolated cutting through a cell would be a distinct extension. [Live scene](https://github.com/tangency-labs/fieldcraft/blob/6058f82af98fbfb8524fbd74a55926a6787956b5/crates/ui-egui/src/lib.rs#L1655-L1666)

