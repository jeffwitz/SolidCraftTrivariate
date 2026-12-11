# Native study archive for FieldCraft

**Capability.** Open a completed native polynomial Q2/C0 study from the three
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
The initial contour interpolates pointwise von Mises inside each display
hex. Q2 gradients use the one-sided physical map derivative. Separate
point IDs at interfaces preserve jumps. Each visualization vertex on a
certified singular rail is clipped inward in a transverse direction by
half a display interval. Its position, displacement and stress are all
evaluated at that clipped location. The rendered boundary therefore omits
a narrow strip beside each such rail. Cell samples remain available and
legacy VTU files open with their cell-associated contour. The six independent components of each symmetric
tensor are also exposed as scalar contours because the 0.10.1 contour menu
selects scalar and vector arrays. A cell component is copied from the original
tuple. Point interpolation stays inside each chart.
Coincident chart-boundary points retain their independent indices.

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
