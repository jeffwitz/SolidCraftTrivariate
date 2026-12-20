# From CAD sketches to conforming curved hexahedra for simulation

**[Read the research manuscript (PDF)](article.pdf)** · [LaTeX](article.tex) · [Bibliography](references.bib) · [Figure scripts](script/)

Research draft, not peer reviewed. The primary result is a fitted **all-hex**
construction from the generating operations of two intersecting spline cuts.
The pressure and displacement cases test the resulting maps. They do not
establish an equal-cost advantage over immersion. The geometric and pressure
studies use [f85b48d3](https://github.com/jeffwitz/SolidCraftTrivariate/tree/f85b48d313715ca4f4f2a53b8b7d4523cdb7d3a4).
The [additional experiment](../docs/results/recipe-dirichlet-protocol.md)
uses full and partial normal travel, free tangential slip and zero applied pressure.
[Archived U fields and scores at 0c5c81d0](https://github.com/jeffwitz/SolidCraftTrivariate/tree/0c5c81d0efa9a8320443d258c1507561427dbcae/docs/results/recipe-dirichlet).

## Construction

[![Stock and walls, sketch planes, single sweeps, turn fans](Figure/construction.png)](Figure/construction.png)

| Open PDF | Read it as | Driver |
|---|---|---|
| [1 · All-hex solid](Figure/01-solid.pdf) | Entire stock and isolated cut faces, two views of the same volume | [volumes.py](script/volumes.py) |
| [2 · Sketches](Figure/02-sketch.pdf) | Original cubic controls, turn slabs and material section before treatments | [construction.py](script/construction.py) |
| [3 · Single sweep](Figure/03-sections.pdf) | Two isolated tests, not the assembly sequence of the crossed mesh | [construction.py](script/construction.py) |
| [4 · Turn fans](Figure/04-turns.pdf) | Actual section tiles, including the plug present only behind the blind floor | [construction.py](script/construction.py) |

## Treatments, approximation space and pressure test

[![Round and bevel, truncation and dimension, wall stresses and competing maxima](Figure/analysis.png)](Figure/analysis.png)

| Open PDF | Read it as | Driver |
|---|---|---|
| [5 · Edge treatments](Figure/05-edges.pdf) | Actual meridian; schematic miter and normal section | [construction.py](script/construction.py) |
| [6 · THB](Figure/06-thb.pdf) | Illustrative basis truncation; fitted local counts versus uniform counts, not measured speedup | [refinement.py](script/refinement.py) |
| [7 · Pressure field](Figure/07-walls.pdf) | Archived displacement field, one-sided stresses, color clipped at 8 MPa | [volumes.py](script/volumes.py) |
| [8 · Accuracy](Figure/08-comparison.pdf) | Eight sampled profile differences, two local peaks on a single line | [refinement.py](script/refinement.py) |

## Essential boundary conditions

[![Pointwise normal displacement on all or part of the plateau](Figure/09-travel.png)](Figure/09-travel.pdf)
[![Same-travel stress profiles and the competing controls](Figure/10-travel-profiles.png)](Figure/10-travel-profiles.pdf)

[Figures 9 and 10: driver](script/travel_views.py) · [Trial/test spaces and lifting](essential.tex) ·
[Travel study and limitations](../docs/results/recipe-dirichlet.md).
The full plateau slides freely in its plane. The subset is a separate L0
boundary-selection check with no FEM ranking. White denotes absent surface,
not a displacement value. No pressure is retained in the travel solves.

## From the mixed controls to the automatic straight sweep

The [new sections](sweeps.tex) compare a [mixed round](../docs/results/mixed-bezier.md),
[axial degree and continuity](../docs/results/cubic-axial.md) and
[transverse modes](../docs/results/transverse-mantle.md) on the same
intersecting part. The automatic path is **narrower**, not a blanket
extension of the crossed construction to untested operations.

[![Solid, through and blind sections and axial runs](Figure/11-sweeps.png)](Figure/11-sweeps.pdf)
[![Kirsch sites and both one-sided stresses at the bore](Figure/12-kirsch.png)](Figure/12-kirsch.pdf)

[Figure driver](script/sweeps.py) · [Automatic admission](../docs/capabilities/recipe-sweep.md) ·
[Analytical qualification and replay](../docs/results/sweep-oracles.md) ·
[Manual chapter](../docs/rtd/reference/certified-sweeps.rst).
The first figure reconstructs sections from source sketches rather than a
rendering mesh. The second uses archived tensor samples and both traces.

## Reproduction

Run in `article/` in the **full repository**. The first command needs just
LuaLaTeX, latexmk and Biber (TeX Live, Libertinus, biblatex). The distributed
figures allow a PDF build without Python, network access, a CAD host or a solver.

```sh
make paper
make check                 # offline: citations and transcribed tables (Poppler pdfinfo)
make dois                  # online: Crossref metadata and DOI redirects
```

The `PYTHON` variable selects a Python 3 interpreter, relative to `article/`
or absolute. Separate commands allow redrawing without another pressure solve:

```sh
make diagrams              # Figs. 2–6 and 8
make surfaces              # Figs. 1 and 7; VTK requires working OpenGL
make travel                # Figs. 9 and 10, including PNG previews
(cd .. && cargo build --locked --offline --release --example physical-grid-cells)
make sweeps                # Figs. 11 and 12; includes the PNGs used by the manual
make previews              # two PNG contact sheets from Figs. 1–8
# or: make figures         # all five steps, in dependency order
make paper                 # include any changes in the manuscript
```

Drawing environment: Python 3.12, NumPy 2.4.4, SciPy 1.17.1, Matplotlib 3.10.9,
gmpy2 2.3.2 and DejaVu Sans. The travel script uses Poppler (`pdftoppm`)
and the archived fitted fields, not another factorization. For the surfaces add VTK 9.1, Pillow and an
OpenGL display. For the sheets install Pillow and Poppler (`pdftoppm`). The
drivers in `script/` import existing geometry, extraction, evaluation and
rendering utilities from `../scripts/experiments/` and `../src/exact/`.
No external absolute data paths or screenshots are needed. Do not disable
Python assertions. GPU and font differences can affect rendered pixels.

The [geometric proof and data replay](../docs/results/recipe-cross-web.md),
[pressure solver replay](../scripts/experiments/recipe_field/README.md) and
[held-out score report](../docs/results/recipe-turn-thb.md) are separate from
figure regeneration. DOI checks compare title, first author and year against
Crossref and test DOI resolution; a redirect does not imply free full text.
