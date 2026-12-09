# Public documentation integration

## Scope and source revisions

This documentation capability is developed on
`luna/integrate-public-documentation`, based on `origin/main` at
`b18755876c864c119d548ec51d56e8cc348b0461`.

The source presentation was reconciled from `docs/native-cad-overview` at
`ee361dcf28bbba06ad122a8e9bf75161990b70e0` and the supplied
`SolidCraftTrivariate-Site-HTML-v3.zip`. The archive checksum was verified as
`cd529a83444ad6689b0835e0be1edde97afb2cb322426883fec532ea17a72661`.
Its corrections are now represented by maintained HTML/SVG/CSS sources,
Sphinx configuration, Rustdoc preparation and packaging scripts; compiled
HTML is not committed as a substitute for those sources.

The root `index.html` remains the project overview. The complete generated
manual is under `manual/`, with project navigation on Sphinx and Rustdoc
pages. Capability summaries in the README, homepage and Sphinx chapter are
rendered from `docs/site/capabilities.json`. MathJax 3.2.1 is bundled locally
with its Apache-2.0 license and checksum. The package contains a one-command
loopback launcher, preserves the historical `?model=` gallery route and
keeps the homepage and manual construction-tree SVG byte-identical.

S4.3 is described as an opt-in library utility: `edit_cap_compact_auto` tries
normalized bands 1/16, 1/8, 1/4 and 3/8 in order, returns the first certified
candidate, makes no monotonicity assumption and refuses if none certify. It
does not change plugin/history defaults. S4.4 scope and connected-body limits
are drawn from the active status and capability contracts.

## Reproducible build

From a clean checkout with the pinned `docs/rtd/requirements.txt` installed:

```sh
cargo fetch --locked
python3 scripts/sync_public_overview.py
make check-docs-figures
make docs SPHINXBUILD=/path/to/sphinx-build
python3 scripts/check_manual.py
python3 scripts/package_public_docs.py
python3 scripts/check_public_docs.py \
  --site build/public-html/SolidCraftTrivariate-Site --write-receipt
```

The `make docs-preview` target runs the same sequence and checks that the
tracked worktree is clean before stamping the archive with the full source
SHA. Its checked build on candidate commit
`7a0e1ad42d0a1dc0f9d20b607b5251a51091655c` completed in 90.54 seconds with
warm build caches. Cargo emitted 17 existing Rust warnings; Rustdoc and
Sphinx completed successfully, with Sphinx warnings treated as errors.

## Qualification

The package check audits the freshly extracted ZIP. The build above reported:

| Check | Result |
|---|---|
| T1 — ZIP integrity and single-root extraction | Pass; 3,092 files |
| T2 — local HTML/CSS references and static anchors | Pass; 1,640 HTML pages, 239,267 local references, 519 static fragments; 198,980 Rustdoc dynamic fragments excluded |
| T3 — paths declared by gallery manifests | Pass; 319 assets, 14,849,744 bytes |
| T4 — HTTP routes and content | Pass; 17 GETs, 234,423 bytes; includes home, manual, Rust API, six gallery pages, SVG, legacy model route, model and STEP downloads |
| T4 — launcher | Pass; started from `/tmp`, bound to a free `127.0.0.1` port, served the revision-stamped home with no-cache headers |
| T5 — graphical browser reception | Not completed; CUA returned `Browsers: Error: The browser access host is unavailable` |

The package's `BUILD-REVISION.txt` and `VERIFICATION.txt` record the exact
revision and checks for each generated archive. This measured run preceded
the addition of this report and its status link; the final package is rebuilt
from the report commit, and its embedded receipt is authoritative. Browser
rendering, visual layout at 1280 × 800 and 120% zoom, MathJax rendering, and
interactive WebGL gallery behavior remain unverified until T5 can run in a
real browser.

## Publication state

The documentation workflow builds a complete ZIP on pull requests. Its
publication job runs only after a push to `main`; this candidate has not been
merged or published to `gh-pages`. The GUI reception is the only requested
acceptance gate not demonstrated here. No geometry, STEP assets, or native
models were changed by this documentation work.
