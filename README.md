# SolidCraft Trivariate — HTML-only preview

Open index.html, or (recommended for the interactive gallery) serve this folder:

    python3 -m http.server 8765

Then visit http://localhost:8765.

- Landing page and vector figures: documentation review 2219724472e060ec655fdc68e9ba79f7dcb636a7.
- Complete local scientific manual and Rust API: published gh-pages snapshot 4ff4c33668f0b9dfed0b80bc711ac548eb9841df, reused without recompilation.
- Updated chapter guide: manual-overview.html. It links new, not-yet-built chapters to the review branch's RST sources.

This branch is a generated preview artifact, not a development branch. Do not merge it into main. No kernel changes or new Sphinx build are claimed. For the source changes, use https://github.com/jeffwitz/SolidCraftTrivariate/tree/docs/native-cad-overview.
