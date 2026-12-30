# Public parts from an editable drawing to two elasticity solves

This is an offline benchmark. The nine cases and their loads are fixed in the
[protocol](../../docs/results/public-fem-replay-protocol.md). The source is
[Claude's original contribution](https://github.com/jeffwitz/SolidCraftTrivariate/tree/7d2d441a8bee2323705f7d92e254cf89d331d4ee/benchmarks/fem-reference-parts).
[His notes](ORIGIN.md), [results](results.csv) and three figures under
`figures/` are retained as submitted. Their commands and interpretation
belong to that revision. Use the commands below for the replay.

![Public parts from the original contribution](figures/parts.png)

Use the original notes for the part sources and simplifications. The lug
study uses half the drawing. The bracket is three-dimensional and spreads
the resultant over the pin hole. The shaft has a fully fixed base. The
five MAMBO designs are simplified. Loads for those designs and for the
HexMe bridge are benchmark choices. Only the exact case definitions in
`cases/` should be used to compare results.

The [measurement report](../../docs/results/public-fem-replay/README.md)
discusses the stress discontinuity separately from the work comparison.
Download [drawings and studies](../../docs/results/public-fem-replay/drawings.zip)
or the [compact observations](../../docs/results/public-fem-replay/observations.zip).

## Quick check

From the repository root with Python 3.11 or newer, run

```sh
make check-fem-reference-parts
```

This regenerates the JSON from the supplied builders in a new directory,
checks the grid and probe counts, and tests failures including duplicate
settings, changed labels and artifacts, nonfinite stresses and insufficient
disk space. It also opens the two revisions in each delivered pair as
archives, checks the trivariate hashes and reads each saved model with
its embedded CAD. It rejects a changed component, surface, sign, force
or units even if the group counts still agree. The T2 integration target
and the Python suite both run this check. It rebuilds the summary from
the archived observations and compares every published ledger entry.
It cannot validate stress accuracy.

## Complete replay

Use Linux with a normal Rust development environment for the
[FieldCraft fork](https://github.com/jeffwitz/fieldcraft), including its
toolchain and system prerequisites. Use a full checkout of each repo.
The builder exports two pinned Git trees into private staging folders,
copies only the benchmark programs, compiles in release mode and discards
its own build tree. It first saves the production driver. It then builds
a second driver adding only logging for [the host inverse](../../docs/results/public-fem-replay/host-parent.md)
in that temporary tree. Neither checkout is changed. The host command engine
runs headless. No window and no installed plugin are required.

The tested local tools were SolidCraft CLI 0.63.0 on PATH and system OCCT
7.6.3 development headers/libraries for STEP, Booleans and mass properties
with a C++17 compiler. Use a conda-forge environment separate from system
OCCT. For example, with an existing micromamba installation and a fresh
working directory outside the checkouts, run

```sh
micromamba create -y -p "$HOME/fem-env" -c conda-forge \
  python=3.12 "code-aster=18.2.1=py312_nompi*" "gmsh=4.15.2" \
  "python-gmsh=4.15.2" numpy scipy matplotlib
make replay-fem-reference-parts \
  FIELDCRAFT_REPO="$HOME/Code/fieldcraft" \
  FEM_PYTHON="$HOME/fem-env/bin/python" \
  FEM_WORK="$HOME/fem-replay-1"
```

The Python executable's prefix must contain `share/aster/profile.sh`.
Use the absolute executable path. The solver sources that profile in a
child process. The default disk reserve is 100 GiB, with 10 GiB of extra
space required before the build. Reserve fresh scratch on a volume with
room for dependencies, compilation and the current solver, and monitor
available memory. This is a preflight check, not an operating system
quota. Rust uses three build jobs. Numerical studies run one at a time.
Tetrahedral meshes above 700,000 displacement unknowns get a recorded
skip. The FieldCraft budget is unchanged. No total wall time is assumed.

## A rotated drawing under load

The [independent orientation comparison](../../docs/results/turned-section-work/README.md)
has its own protocol and pinned pair of revisions. It uses the same
engine driver, STEP verifier, Code_Aster script and unknown cap. Run
`make check-fem-reference-parts` at the repository root to verify the
recorded inputs and the matched grids for both studies.

## Replay the saved projects with a FieldCraft installation

Use the paired [FieldCraft fork](https://github.com/jeffwitz/fieldcraft)
and Python 3.11 or newer. Point to the actual command line executable
that accompanies the desktop build. From this repository root, choose a
new output directory and run

```sh
make replay-saved-studies \
  FIELDCRAFT_CLI=/path/to/fieldcraft-cli \
  FEM_WORK="$HOME/saved-iga-check-1"
```

This route requires no compilation, CAD session or FEM installation.
It uses the default 100 GiB free disk reserve of the full benchmark.
The reserve is a preflight test and can be set with `FEM_RESERVE_GIB`.
The command checks the archives first. It then opens the original and
revised studies and runs Solve in order. Ten steps on each revision
make twenty rows in `saved.csv`. The two load cases of the half lug
share a saved file. An empty match entry marks an edited step whose
checks concern transport, a changed volume and force balance.
The command exits with an error on a failed check. Retain the output
directory to inspect receipts and failures.

For a subset, pass one or more names from `cases/` without the suffix.

```sh
python3 benchmarks/fem-reference-parts/saved_studies.py --cli /path/to/fieldcraft-cli \
  docs/results/public-fem-replay/drawings.zip "$HOME/saved-iga-check-2" abaqus_lug
```

To dispatch a single embedded study and print the Solve reply, use

```sh
python3 benchmarks/fem-reference-parts/cli_study.py \
  --cli /path/to/fieldcraft-cli --study /path/to/study.fc
```

Only `file.open` and `solve.run` are sent. The missing-sibling warning is
expected in this isolated directory. The [command checks](../../docs/capabilities/fieldcraft-study-replay.md)
verify the embedded drawing, the opened project and stale references.
The single-study call checks transport and a positive IGA solve. The
archive runner adds the case-specific checks below. Neither checks stress
accuracy. The full Code_Aster recipe remains separately pinned.

On Linux the same adapter works with a gallery that accepts a
`--study` launcher. For the separate editable section gallery, first
set `GALLERY` to the directory containing `verifier.py`.
Use a FieldCraft binary built with `fieldcraft-engine/review-height-steps`
for the four additional contact trials. The 15 standard studies require
no such option.

```sh
export FIELDCRAFT_CLI=/path/to/fieldcraft-cli
python3 "$GALLERY/verifier.py" --solve "$PWD/benchmarks/fem-reference-parts/cli_study.py"
```

## Replay with a test build of a candidate revision

For a candidate revision, build the test tools and run the ten saved steps
on the original and revised drawings in fresh directories. This is separate from the historical
two-solver comparison. No Code_Aster, Gmsh or GUI is required here. The
compiler, OCCT and two full checkouts are still needed to build the tools.

```sh
cd benchmarks/fem-reference-parts
FC="$HOME/Code/fieldcraft"
W="$HOME/fem-candidate-1"
python3 build_tools.py "$FC" "$W/tools" \
  --kernel-revision "$(git rev-parse HEAD)" --host-revision "$(git -C "$FC" rev-parse HEAD)"
python3 saved_studies.py "$W/tools/fieldcraft_case" \
  ../../docs/results/public-fem-replay/drawings.zip "$W/saved"
```

After the geometry update, the archive carries a second .fc for each
study with an identical model and another embedded CAD revision.
The check sends only `file.open` and `solve.run` to FieldCraft in a folder
with a single .fc. It checks the stored method and grid, the unknown count
and the work and maximum displacement against the submitted uniform row
(relative limit 1e-5 for rounded output). The edited studies have no FEM
comparison. Instead check the change of volume, positive work and travel,
the saved method, and balance between applied and reaction resultants. A changed field or solver requires
review. To check fewer drawings append one or more case stems to the second
command. The full replay exercises this dispatcher in addition to
`solve.static.iga` on all grid settings.

## Outputs and restart

* `drawings.zip` contains ten editable SolidCraft timelines, including
  the full and half lug, one tested edit per drawing, companion files,
  and nine pairs of portable FieldCraft studies with their own embedded
  drawings. See
  `dimensions.csv`. The unprobed and probed FEM jobs use a common STEP.
* `drawings/` contains construction and material checks before and after
  editing. The .sc file is the CAD source. The trivariate analysis model
  is exported next to it. Never reuse a previous placement after an edit.
* `solves/NAME/design` has the named STEP, .fc and the transfer audit.
  `iga` stores a second byte-checked STEP export made after reopening the
  embedded design without an external .sc file. Mesh directories in
  `tet` and `plain` use the same STEP. The second ladder is for the lug
  energy comparison without embedded observation nodes.
* `tables/` holds all records, not just completed solutions. Maximum
  measured energies are descriptive. A larger value alone does not rank
  accuracy across different load integration, approximate boundaries,
  quadrature and non-nested fields. The lug steps remain separate for
  energy. At identical physical points add displacement vectors and
  stress tensors before computing magnitudes.
* `axis`, `native-diagnostic`, `ring`, `knots` and `stress` hold
  the independent meridian, original parent solves, controlled alternative
  bands, knot experiments and metrics. The last experiment is exploratory.
  `finish_spans.py` marks the first spans using the finish footprint and
  the actual field knots, without access to measured stresses. Its output
  is checked against an independent meridian selection. No grading rule
  from this experiment has been enabled in production.
* `paired` contains both derivative checks under identical parent
  addressing. Stress comparisons by physical coordinate alone can use
  opposite sides of an interface. The coordinate-only outcome remains
  in `stress/address-check.json`.
* `stored` records the [literal-coordinate check](../../docs/results/public-fem-replay/probe-precision.md).
  Both coordinate-only checks failed in the archived replay. The full
  recipe preserves their verdicts and continues to `host`. Standalone
  `stored_points.py` stops after recording failures. The additional
  [host-selected check](../../docs/results/public-fem-replay/host-parent.md)
  uses each logged parent and parameters directly. A changed original
  response, unknown count, STEP, or mismatched one-sided read stops the
  full replay. Completing the replay never means the local stress goals
  passed. See `host/checks.json` and the separate profile tables.
* `diagnostics` is separate. Seven unloaded histories test the
  constructor, including two material-equivalent histories with different
  hidden endpoints. A refusal is retained. An unexplained failure of an
  oracle is an error.
* `saved` contains the results on the transported studies and
  `observations.zip` collects the compact receipts, samples and tables.
  `sha256.json` inventories its contents. Both zip files have sibling
  SHA-256 manifests. The lightweight test reconstructs the complete
  observation ledger from those archives and compares the published tables. Large meshes and the build cache
  are intentionally absent.

A failed stage is kept in a hidden directory with `failure.json` and its
log. A published stage is never overwritten. Run the individual commands
below to resume the same numerical study or inspect only selected cases.
Use `--stage design`, `--stage iga` or `--stage aster` to select one phase.
The last two require the design stage. A `--resume` checks inputs and
outputs of each completed stage. If the files have changed use a new
directory. Summaries require every expected row. The original CSV is
never rewritten.

```sh
cd benchmarks/fem-reference-parts
P="$HOME/fem-env/bin/python"
W="$HOME/fem-replay-1"
"$P" run_all.py "$W/tools/fieldcraft_case" "$W/solves" \
  --material "$W/tools/material" --drawings "$W/drawings" --resume
"$P" summarise.py "$W/solves" "$W/new-tables"
"$P" observations.py "$W/solves" "$W/new-tables"
```

## Edit one drawing

Open the .sc and adjust the parameter in `dimensions.csv`. Save a copy.
The **Volumes IGA** command handles strict placements. The checked rod
and fork also need bounded contact placement. Their CAD is unchanged.
For an offline check, an edited drawing can be reloaded and exported to
an empty directory using the tools above.

```sh
"$P" refresh.py "$HOME/edited.sc" "$HOME/new-analysis-copy" --tools "$W/tools"
```

Use `--allow-bounded` only if a displaced contact is acceptable. The
offline oracle currently reconstructs bounded line/circle contact on
vertical positive polygon extrusions, boxes and cylinders. It checks
root enclosures, displacements, swept volume and both material cuts
against the displaced operand. An inconclusive direct subtraction against
the original drawing remains visible. This cannot license an unsupported
operation or an unverified edit. Open .fc with the IGA-enabled fork and
update the geometry keeping the study, then inspect the named selections
before recalculating. The studies are starting settings, not converged
solutions.
