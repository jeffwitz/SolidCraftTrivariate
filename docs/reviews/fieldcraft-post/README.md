# External volume results in FieldCraft

[Build and controls](../../capabilities/fieldcraft-native-study-archive.md#optional-interactive-desktop).
The same U-shaped SolidCraft study (Rust h0 q8, tilted hole fillet)
was opened from an existing archive, without recomputing it.
Archive SHA256: `7cff54ac7871c69f9c15aeecb15d2caf1d3e00ead09337cc5dcda3833b7d954c`.

In stock 0.10.1 a central X section returned origin zero and produced
a byte-identical viewport PNG to the unsliced view. In the adapted
desktop it returned (42,30,3) mm. Exercised X/Y/Z and an oblique plane
through (40,20,3) mm with normal (1,1,0) via view.section. In the live
Results panel clicked Auto, selected sections, changed their position
and side, probed a displayed face, dragged the contour maximum and reset
it. Switched from point von Mises to displacement magnitude. Auto gave
about 47029× on this small-displacement study. The scale affects displayed
coordinates only. The screenshot records the amplified view.

![Section and probe in the installed desktop](section.jpg)

Run the three FieldCraft test filters in the build script. The engine
suite includes 50 interior cut positions with a linear field and a
separate constant cell-field check. In SolidCraftTrivariate run
`python3 tests/test_solidcraft_compact_desktop.py`,
`FIELDCRAFT_EXTERNAL_CLI=$HOME/.local/share/solidcraft-trivariate/fieldcraft-post/bin/fieldcraft-cli python3 -m unittest discover -s tests -p test_native_fieldcraft_archive.py`
(with VTK), `CHECK_PLUGIN=1 make check` and `make check-published-geometry`.
This reception starts at the saved study. It does not exercise a new
SolidCraft modeling or solve session.
