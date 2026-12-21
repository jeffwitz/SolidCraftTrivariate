# Public project site and offline manual

`docs/site/index.html` is the project home. The static gallery, authored SVG
figures and capability registry are maintained beside it. The complete
scientific manual is compiled from `docs/rtd/` and the Rust API is generated
from this checkout; generated HTML is not committed to the source repository.

The home page uses the manual’s C5 plates from `docs/rtd/reference/images/`.
In the checkout, link chapters directly as `../rtd/<section>/<chapter>.rst`.
Packaging points the chapters to their Sphinx pages, `../../src/lib.rs` to
Rustdoc and the illustrations to their copies in `manual/_images/`. Keep
construction, regularity, deformation and fitted refinement in that order.

The separate feature-history reference uses the source illustration
`docs/site/illustrations/construction-tree.svg`. This SVG is analytic and
pedagogical, not a viewport capture. It uses a visible illustrative 0.75 mm
opening radius; the qualified isolated headless witness uses 0.0625 mm.
Those values must remain distinguished in captions and reports.

## Rebuild the public summaries

Edit `docs/site/capabilities.json`, then regenerate the README, homepage and
Sphinx table:

```sh
python3 scripts/sync_public_overview.py --write
make check-docs-status
```

The matrix separates integration status, library availability, SolidCraft
availability, evidence and limits. It is a status summary, not a capability
qualification.

## Build and package the complete site

Use the pinned documentation requirements and a clean committed source tree.
The package embeds the exact full Git revision and refuses to build from a
dirty tracked checkout.

```sh
python3 -m venv .venv
.venv/bin/pip install -r docs/rtd/requirements.txt
cargo fetch --locked
make docs-preview SPHINXBUILD=.venv/bin/sphinx-build
```

This compiles the Rust API, builds Sphinx with warnings treated as errors,
checks source figures and local links, then creates
`build/SolidCraftTrivariate-Site-<revision>.zip`. The archive contains one
top-level `SolidCraftTrivariate-Site/` directory, the project `index.html`,
the complete local manual, bundled MathJax, gallery assets, a launcher, and
build and verification receipts.

The archive's `index.html` remains the project home. The manual landing page
is `manual/index.html`; the package script replaces the tracked
source-only `docs/site/manual/index.html` only in the build output.

## Run and inspect the archive

Extract the ZIP into a new directory and run from any working directory:

```sh
python3 /path/to/SolidCraftTrivariate-Site/LANCER-LE-SITE.py
```

The launcher binds only to `127.0.0.1`, asks the OS for a free port, disables
cache reuse and opens the project home. Press Ctrl+C to stop the server. Use
`--no-browser` to print the URL without opening a browser.

The package target runs T1 archive integrity, T2 static references and
fragments, T3 manifest assets, and T4 HTTP content checks against a fresh ZIP
extraction. The report explicitly separates T5 browser rendering. On a
desktop with Chromium, run the browser reception described in the review
report at 1280 × 800 and at 120% browser zoom; HTTP checks alone do not claim
visual acceptance.

The gallery preserves historical `?model=...` routes and includes the
original geometry, recipe, audit and STEP assets. Rebuild gallery geometry
only through the documented geometry workflow; this documentation build does
not rewrite those assets.

## Publication

Pull requests build the full site and attach a ZIP artifact without writing
to `gh-pages`. The workflow publishes the complete package only from an
authorized push to `main`. The generated `manual/` subtree is replaced, including its
search index, sources and images. Other site files are overlaid without
deleting unrelated historical files. The workflow compares the deployed
revision, entry points, CAD-to-IGA chapter, search index and study plates
with the verified artifact.
