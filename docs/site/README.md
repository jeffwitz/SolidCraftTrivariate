# Project overview and geometry audit gallery

The [home page](index.html) presents the native CAD architecture, an illustrated construction tree and a dated capability matrix, followed by four collections: [Shapes](shapes.html), [Compare](compare.html), [Fillets and chamfers](edges.html), and [Boolean operations](booleans.html). Existing gallery URLs with a `model` query still open the chosen shape.

## Construction guide and explanatory figures

The gallery entry links to the Sphinx manual's [construction philosophy](../rtd/reference/kernel-philosophy.rst).
This guide explains persistent NURBS parents, local edits, exact interfaces and
proof obligations before the reader compares individual models. Its conceptual
SVGs are independent of the measured gallery outputs and state their scope.

Run `make docs-figures` to regenerate the nine construction-guide drawings from
`docs/rtd/_figure_sources/kernel-figures.json`, then `make check-docs-figures`
to verify their byte-for-byte freshness. After a first complete `make docs`,
use `make docs-html` for prose and diagram edits. These commands do not replay
the gallery. See the [figure workflow](../rtd/reference/illustration-workflow.rst)
for renderer sources, captions, provenance and visual review.

## Gallery asset regeneration

Run from the repository root after building the current release CLI:

```sh
cargo build --release --locked --offline
python3 scripts/gallery_catalog.py
```

The script reads the tracked 68-entry `experiments.json`, rebuilds each model
from its linked recipe, audits it with the Rust CLI, exports a STEP file, and
refreshes the audit and cache-versioned links. Polygon gallery recipes use thicker extrusions for viewing. Each original height and pocket interval was multiplied by the smallest integer of at least two that brings the stock height to at least one sixth of its longest XY span. The frozen benchmark retains its original dimensions. Displayed thickness, volume and quality diagnostics are measured on the downloadable gallery geometry. For polygonal extrusions the audit contains the in-plane condition number, minimum corner sine and ratio of in-plane stretch to normal layer thickness. The WebGL panel displays each diagnostic separately alongside the 3D condition number. The downloadable audit gives their block IDs and parametric witnesses. It preserves prior independent readbacks as
historical records when they belong to an older STEP export. Repeated runs
reuse existing STEP bytes when the only difference is the export timestamp.

The browser check can then be run with:

```sh
node tests/references/gallery_browser.mjs build/gallery-qa
```

The [NURBS comparison](compare.html) shows both audited layouts for each of
the 46 polygon benchmarks. To regenerate the compact display geometry, run
`python3 scripts/check_sketch_nurbs.py --cli target/release/solidcraft-trivariate`
followed by `python3 scripts/gallery_nurbs_comparison.py`. Integer homogeneous
control points, span incidence and patch membership are retained in the viewer data.


### Reading a partition

The **NURBS volumes** view assigns one colour to each volume. Use **Bézier cells** to see its constituent polynomial or rational spans. A single-span volume has the same extent in both views. With a cut enabled, the colours on the section follow the same assignment as the outer surface.

For each of the 46 polygon benchmarks, the catalogue compares the two qualified candidates by volume count, then cell count. An exact tie keeps the existing cell layout. Both candidates remain inspectable in the synchronized comparison. For example, seeded 14 has 18 volumes over 30 cells on its original layout and 14 volumes over 34 cells with reselected separators. These counts describe the candidates evaluated by the kernel. They do not establish a global minimum.


For a curved model, or a selected polygon layout consisting entirely of single-span volumes, the gallery also tests joining adjacent compatible cells in pairs. Where available, download the **NURBS representation** alongside the native model. The representation supplies the homogeneous control lattice, knot vectors, and source-cell parameter maps. The replay checks every elevated control coefficient and evaluates rational witnesses on both sides of a seam. Internal knots may retain C0 continuity. Connections to neighbouring volumes are recorded on the original cell faces, which can be subfaces of a combined volume. This geometry check does not qualify a new conforming IGA analysis space.

The new overview figures are standalone authored SVGs with their own [scope and provenance](illustrations/README.md). Preview the static site from the repository root with `python3 -m http.server 8765 --directory docs/site`; build the manual separately with the documented Sphinx workflow.

## Local HTML and the complete scientific manual

A checkout or GitHub source ZIP contains `docs/site/manual/index.html`, a
standalone entry page with chapter links to the published Sphinx/RTD manual
and to the RST sources in the documentation review branch. It is not a
compiled copy of every manual page. The full published manual is
[available online](https://jeffwitz.github.io/SolidCraftTrivariate/manual/).

To package both the gallery and the **complete local** Sphinx manual:

```sh
python3 -m venv .venv
.venv/bin/pip install -r docs/rtd/requirements.txt
make docs SPHINXBUILD=.venv/bin/sphinx-build
python3 scripts/package_public_docs.py
python3 -m http.server 8765 --directory build/public-html
```
The packager writes `build/solidcraft-trivariate-html.zip`, with
`index.html` at the archive root and the full `manual/` alongside the
gallery. It refuses to present a missing or incomplete Sphinx build as the
complete manual. For a smaller source-only preview, run the same script
with `--source-only` (it retains the local manual entry page).

Chapters not yet present in the published Sphinx build link directly to the
matching RST source instead of an unavailable HTML path.
