# Detached native studies in FieldCraft

**Capability.** The optional Linux desktop patch adds an IGA editor to
FieldCraft 0.10.1 when launched with the study companion. The unmodified
FieldCraft release cannot run it. The editor works on a snapshot. All variants
are separate from the SolidCraft document and its plugin profile.

## Start

The study panel defaults to French. Set `SCT_STUDY_LANGUAGE=en` before starting the companion for English controls. The optional SolidCraft ribbon uses `bash scripts/headless_plugin/build.sh WORKSPACE --english-ribbon` to compile the English UI declarations into the component and package the matching manifest. See the [walkthrough](../rtd/tutorials/pocket-study.rst) for the full setup. This option does not translate every diagnostic or rename existing parameters.

Build with `bash scripts/build_fieldcraft_post.sh`. The desktop dependencies
are the same as for the [interactive viewer](fieldcraft-native-study-archive.md).
Use Python 3.10+ with NumPy, SciPy, VTK and Zenity for the file chooser.

```sh
python3 scripts/fieldcraft_study.py
python3 scripts/fieldcraft_study.py /path/to/part.sc
python3 scripts/fieldcraft_study.py tests/regressions/pocket_source_domain/compact.json
```

Choose the last native import of a single part. For a saved SolidCraft
document the companion locates the immutable revision in the adjacent
`profil/companion`, `profile/companion`, `companion`, `SCT_COMPANION` or document directory.
If needed, select the referenced sidecar. The UUID, SHA-256 and exported
STEP data must agree. Direct native feature files are accepted too.
The importer extracts an individual revision, not an assembly, active host
selection or downstream host edits. STEP serves only as a visual preview.

## Edit and solve

1. Edit exposed dimensions in mm. Simple extrusion histories support the
   height, circular blind pocket radius and depth and cap fillet radius.
   Unsupported histories can have an empty dimension list. Sketch constraints
   and attachment offsets are not editable. Values use the native nm grid.
2. Choose **Aperçu 3D**, then **Voir la variante** for a separate STEP view.
   The original viewport stays fixed. Changes in FieldCraft's FEM tree do
   not affect the detached IGA study.
3. Set Young's modulus in MPa, Poisson ratio, one fully clamped native
   feature group and one distinct group under constant XYZ traction in MPa.
   Groups include all regions of the named feature. No individual picking.
4. Choose **Calculer**. The worker replays from the source, checks the
   group names and calls the common Rust driver. At h0 the default
   automatic option tries a physical spline grid. Higher levels and
   custom subdivisions use fitted Q2 with automatic Gauss/Duffy. The native
   certification and load restrictions apply unchanged. Invalid dimensions,
   unsupported edits, failed certificates and missing groups are errors.
5. Choose **Afficher les résultats**. The archive opens in a separate
   FieldCraft window. A parameter change removes the link to the previous
   result. Previously opened windows remain independent snapshots.

Each run under `~/solidcraft-artifacts/FieldCraft-IGA/` keeps the input,
variant, v1 mechanical job, solver log, receipt, VTU and FieldCraft output
when produced. Saved .fieldcraft archives contain results only. The native
feature.json in a run can start another study. No source revision is overwritten.

Run `python3 scripts/check_fieldcraft_study.py` after building. Pass a compatible
filleted pocket .sc as an additional argument to exercise its 50 variants too.
The test checks dimensional replay, refusals, immutable inputs and inverse
energy scaling under a material change. This does not qualify new map classes.

## Linked documents

For a saved SolidCraft document with [published dimensions](solidcraft-driving-dimensions.md),
the editor exposes the independent favorite length inputs driving these dimensions.
SolidCraft evaluates dependent expressions for each detached variant.

## Refinement and traction diagnostics

The h0, h1 and h2 shortcuts set 1, 2 and 4 subdivisions per axis.
The desktop accepts any integer from 1 through 8 in the subdivisions
control. Changing the count invalidates the displayed solution.
The companion budgets 4096 cells up to 4 subdivisions and 8192 above.
Display sampling drops to two intervals per cell above 4 subdivisions.
The comparison maps instead use the common physical grid. The five
volumes in the tutorial remain unchanged. No result smoothing is applied.

For conforming Q2 cells the companion samples both sides using the native
interface orientations and subdomains. It reports the surface-weighted RMS
norm of the traction difference using the same physical normal on both
sides, at 4 × 4 interior Gauss points per face. The panel reports the
between-parent subset. The solve folder retains per-face records and the
all-face summary in traction-jumps.json. No interparent faces means no
interparent statistic. Unmatched faces or inconsistent traces of position
make the diagnostic unavailable. Neither a small sample nor displacement
continuity certifies pointwise stress accuracy or square integrability at
a singular boundary. Run python3 scripts/check_traction_jump.py for affine
pairs and refusals. See the [pocket diagnostic](../results/tutorial-pocket).

## Automatic C¹ where compatible

Clear the checkbox for the published fitted C⁰ reference. With it checked,
eligible h0 jobs use [physical C¹ splines](physical-grid.md). Their summary
includes a dimensionless equilibrium indicator separate from the interface
traction jump. Select `equilibrium_leaf` to locate residuals in the exported
frame. The panel warns that stress peaks remain unverified.

An unsupported physical profile gives a preflight reason. The fitted automatic
path uses [selective gradient matching](automatic-q2-continuity.md). Without
an equilibrium diagnostic, new results open on displacement. Changing the
checkbox or refinement level invalidates the displayed solution.
The summary counts promoted cell faces, the subset between different parents
and the remaining C⁰ faces. Zero between parents is a valid outcome.
The per-face addresses in solution/result.json use two consecutive triples
of zero-based cell index, local normal axis and lower (0) or upper (1) side.
The companion includes the selected mode and counts in the result provenance.

For a crossed opening use the separate [fitted-only profile](linked-thb.md).
`--tree` alone is **not** the fitted solver. `--open-current` checks the
saved document and latest active study before opening a detached editor;
subsequent changes in either application do not modify the other window.

## Detached operation rows (opt-in)

```sh
python3 scripts/fieldcraft_study.py --tree /path/to/part.sc
```

This mode is for an unlinked native feature exposing the plugin's operation
rows, not a U1 compiled sweep. Use ordinary linked mode for driving dimensions.
The worker resolves the saved native revision, not the current viewport.
Each visible control addresses one ordered row and component on **that
revision only**. A full-height opening in the original extrusion has no
independent depth. Pocket depth precedes radius; the two chamfer setbacks
are in wall order. Values are positive lengths on the nm input grid.

Every request starts with the original snapshot. It uses the same native
replacement routine as the plugin, in tree order. Check that the entire row
sequence (including identities, targets and expected dimensions) survives
each replacement and the face groups are unchanged. Refuse atomically if
an intermediate replay fails, even when a different order might have
worked. No writes to the source file, no live link or sketch editing.
Reopen the saved document in a new study after editing it in SolidCraft.

**This flag chooses which lengths to expose, not a mechanical basis.**
In particular the crossed spline part with a bevel is outside the compiled
sweep profile. Its automatic h0 displacement solve uses an immersed grid,
not the archived fitted THB field. Neither the C¹ checkbox nor increasing the
quadrature order loads that fitted field. Do not use this editor to infer
where the peak of the refined fitted solution lies.

For the FieldCraft 0.10.1 GUI only, lower display sampling uniformly if the
external lattice would exceed 60,000 little hexes or 60,000 exposed chart
quads. Keep both sides of interfaces. Refuse when even one cell per chart
exceeds the policy. This is a conservative display policy, not a guarantee
of fit for all contour/section settings. Neither the solve nor standalone
ParaView export changes. A different sampling density can change displayed
extrema; peaks are not certified.

Build `fieldcraft_variant` and run `cargo test --release --test native_design_tree`
(52 seeded edits plus rotated, translated and scaled copies) and
`python3 -m unittest discover -s tests -p test_study_tree.py -v`. Re-run
`scripts/check_fieldcraft_study.py` for the default editor.
