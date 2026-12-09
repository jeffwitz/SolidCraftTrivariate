# Public documentation refresh

Documentation-only branch based on main 4b18dac7d505254195e0f63120e79c419f67c7e6. S4.4 review source 78ea9c25089febc319b97990389af2b90202ff0d is cited explicitly as unmerged. No native geometry, gallery recipe, generated model, test or package is changed.

- Landing page: project-first presentation; preserved gallery routes and deep-link redirect.
- README: concise overview and dated matrix; previous detailed workflows retained in docs/reference-workflows.md.
- Scientific manual: native feature history, construction tree, capability scope, clarified older plugin paths.
- Figures: analytic SVGs, true proportional sections and an enlarged opening-rim detail. The acceptance script gives a = 1/16 mm while the prose report says 0.25 mm; the script is the figure source.

Review on a local checkout with the static HTTP server, then run `make check-docs-figures` and `make docs-html` if manual build inputs are installed. This branch does not claim that a browser visual review or Sphinx build has been executed remotely.

The capability tables are generated from `docs/site/capabilities.json`; each row links to its evidence. Run `python3 scripts/sync_public_overview.py` to check the three published copies, or pass `--write` to regenerate them. The generator also checks that the abbreviated main and S4.4 revisions appear in each page.

## Local preview correction

The construction tree now includes genuine circular rim details at an enlarged,
equal scale: sharp corner, removed material and quarter-circle blend, and the
same blend after depth replacement. The source-only site now includes a
manual entry page with direct published Sphinx/RTD and source links. The
packager can replace it with a complete built manual and zip the full site.
No claim is made that the complete manual has been built in the connector.

The published gh-pages manual was checked at `4ff4c33`; seven construction-guide HTML paths were not present there. They now link to the current RST sources. The public home page and the full-manual entry link to the existing published manual root. An HTML-only preview archive can preserve that existing manual snapshot separately from the unbuilt review sources.

## Legibility and current integration

The construction tree now uses a visible 0.75 mm illustrative radius in both full sections and details; the actual headless witness remains 0.0625 mm. Main at `89c1078` includes S4.4, isolated GUI and a connected headless witness. The documentation branch includes that main revision, preserving the production tree. The scoped branch build prepares locked Rust dependencies before the offline compilation; the public publish job remains restricted to main.
