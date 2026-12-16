# Native study archive for FieldCraft

**Capability.** Open a completed physical or fitted Q2 study from the three
desktop drivers in FieldCraft 0.10.1. The input is the immutable study receipt
and its original VTU visualization grid. Imported External Results are embedded
by FieldCraft's own CLI and reopened through a new reader session. This uses
the command runner from the existing FieldCraft IGA bridge. The historical
nodal-result codec remains available for its original jobs. Native studies
require the External Results importer.

The archive contains undeformed positions and displacements (mm at input),
all nine physical components of the strain and Cauchy stress tensors (MPa for
stress), and von Mises stress (MPa). Positions are stored in FieldCraft's SI
coordinates. Its saved displacement unit is mm. New studies carry chart-local **PointData** for strain, stress and von Mises.
With an equilibrium diagnostic the initial stress contour interpolates
pointwise von Mises inside each display hex. Physical splines use Cartesian
gradients. Fitted Q2 gradients use the one-sided physical map derivative. Separate
point IDs at interfaces preserve jumps. Each visualization vertex on a
certified singular rail is clipped inward in a transverse direction by
half a display interval. Its position, displacement and stress are all
evaluated at that clipped location. The rendered boundary therefore omits
a narrow strip beside each such rail. Cell samples remain available and
legacy VTU files retain their cell-associated contour. The six independent components of each symmetric
tensor are also exposed as scalar contours because the 0.10.1 contour menu
selects scalar and vector arrays. A cell component is copied from the original
tuple. Point interpolation stays inside each chart.
Coincident chart-boundary points retain their independent indices.

For the [physical profile](physical-grid.md#equilibrium-on-the-saved-field),
the source VTU stores `equilibrium_global` once as FieldData. The archive
checks it against the receipt and repeats it in CellData for the external
reader, which only imports point and cell fields. The companion desktop
uses that scalar for the Results panel. The separate `equilibrium_leaf`
contour samples the contribution of the Cartesian leaf containing each
display cell's parametric center mapped into space. Do not sum it over
display cells or use its maximum to infer the largest mechanical contribution.
A leaf may be sampled repeatedly or missed. The archive round trip checks
both arrays. Incomplete diagnostics or disagreement with the receipt fail
before replacement.

New exports without a diagnostic open on displacement magnitude. Stress
remains available by manual selection. Reopening an older archive retains
its stored view. The optional patched desktop indicates unavailable
equilibrium and flags unverified peaks in both cases. Stock readers can
display arrays but may lack these warnings.

The standard ZIP comment carries the input VTU SHA-256, native revision,
geometry and job digests, study identifier, engine and field, energy, total
reaction and free DOF count. It can be read with `unzip -z study.fieldcraft`.
The 0.10.1 Save As command removed this comment in a real read/save test.
The embedded external field frame survived. This release has no native project
note or user-metadata slot. Keep the original companion archive and immutable
study receipt for provenance.

Incomplete inputs, unsupported initial contours, negative or nonfinite
magnification and invalid reader round trips leave the existing archive intact.
The interface and units are independent of rigid motions and rescaling. The
optional round-trip test writes 50 seeded two-cell grids with disjoint cell
stress ranges across a coincident interface, axis permutations, scale changes
and translations. It decodes the saved external frame independently and checks
all field values and connectivity exactly and metre coordinates within one
binary64 ULP of conversion from mm.

```sh
FIELDCRAFT_EXTERNAL_CLI=/path/to/fieldcraft-cli python3 -m unittest discover -s tests -p test_native_fieldcraft_archive.py
```

This reception used release v0.10.1 (6058f82af98fbfb8524fbd74a55926a6787956b5).
It also compared every tuple in five native studies from the S5.7 desktop reception
(two Rust filleted pockets and the common Rust/G+Smo/MFEM drilled part).

In the 2 mm pocket, chart-local cells 2159 and 2627 (zero-based VTU order)
share a physical face with distinct point IDs. Their interior von Mises values
are 1.1016361091710978 and 2.119509790499509 MPa. Both values survived the
archive round trip exactly. These are interior samples beside the interface.

## Optional interactive desktop

Run `CARGO_BUILD_JOBS=4 scripts/build_fieldcraft_post.sh` with the upstream
Rust toolchain and Linux desktop build dependencies. This applies the
source delta in tools/fieldcraft to [FieldCraft 0.10.1](https://github.com/tangency-labs/fieldcraft/tree/6058f82af98fbfb8524fbd74a55926a6787956b5)
(MIT or Apache-2.0, upstream licenses and NOTICE copied beside bin).
It installs a separate desktop and CLI under
`~/.local/share/solidcraft-trivariate/fieldcraft-post/bin`.
Restart SolidCraft through the compact desktop launcher. Explicit app or
CLI settings take precedence. Without the complete optional pair the
existing PATH and stock kit discovery rules apply.

Open Results on a completed study. Under **Display**, choose **Shading**
(colored surfaces without mesh lines, the opening view), **Wireframe**
(edges only) or **Both** (surfaces and edges). This view setting leaves
the analysis and stored fields intact.

The desktop measures elapsed wall time in seconds around the native
analysis driver, including input preparation, assembly and solution.
Queueing, post-processing, VTU conversion and window startup are excluded.
Find `simulation_seconds` in the study’s `timing.json`, completed
`receipt.json` and FieldCraft archive provenance. Reopening a result does
not restart the timer. Earlier archives have no measured time.

Select a field and component in
External Results. Original, True scale and Auto × change only the display.
Auto targets peak motion of 5% of the grid diagonal, subject to the desktop
scale limit. Section X/Y/Z cuts the displayed grid. Move the plane, flip
its normal or choose Off. Click a face or cut with probing active.
The cell index is local to the display grid. Limits adjust contour colors.
These tools require a supported volume display mesh, and deformation
requires displacement vectors with compatible units.

The desktop slices linear display elements in their displayed positions.
Values interpolate on display triangles for point arrays. Cell arrays
retain the owning cell value. No averaging across duplicated C0 seams,
new stress evaluation at singularities, solver change or CAD modification.
The plot and probes describe the sampled VTU, with its spatial resolution.
