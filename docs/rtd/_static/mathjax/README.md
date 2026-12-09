# MathJax offline asset

The manual packages the MathJax 3.2.1 `tex-mml-svg` component so mathematical
chapters render without loading a CDN. The bundle is copied from the supplied
`SolidCraftTrivariate-Site-HTML-v3.zip` reference archive and is also recorded
there with its Apache-2.0 `LICENSE` file.

- Asset: `tex-mml-svg.js`
- Version: MathJax 3.2.1
- License: Apache License 2.0; see `LICENSE`
- SHA-256: `32b45577db755becd5a92c088ea5b9011de56ee5011485fee0e90110dab3dfb9`
- Runtime role: TeX/MathML typesetting to SVG only; it performs no geometric
  construction, certification or numeric analysis for the kernel.
- Source package path: `mathjax@3.2.1/es5/tex-mml-svg.js` (the archived bundle
  is retained byte-for-byte, and the hash above is checked during packaging).

The Sphinx configuration points to this local file. Do not replace it with a
floating CDN URL. To update MathJax, review the upstream release and license,
record the new version and checksum here, then rebuild and inspect the offline
manual before changing the pinned runtime.
