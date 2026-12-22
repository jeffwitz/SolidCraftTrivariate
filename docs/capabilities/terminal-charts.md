# Regular pyramid terminal charts (experiment)

The generator takes a regular polygon count, circumradius and height
in mm and a subset of longitudinal edges indexed counterclockwise from
+x. A selection specifies a constant circular radius or a symmetric
setback. Invalid dimensions, empty selections and contact at or beyond
the base are refused. Run the exact native checks before using any output.

Project the two tangency points of the normal section parallel to the
slant edge onto horizontal planes. In that projection a circular treatment
becomes a rational quadratic with the original vertex as middle control.
If t is half the polygon sector angle, each remaining wall segment has
length 2 rho sin(t) minus the two projected setbacks. Stop at the first
zero as section radius rho decreases. Keep the end planar, including
untreated sectors. A wall can end in a single point on that plane.

Build an inner polygon and quadrilateral fan. Each outer rail or remaining
wall is one ruled volume between the inner polygon and the section profiles.
Split a wall if needed to give an even number of strips. The inner trace
uses exact midpoint elevation after integer quantization. Initial controls
are floating point candidates. Rust checks the stored homogeneous nets
with exact rational interface comparisons, orientation and Bernstein
Jacobian certification except on explicitly collapsed terminal rails.
The Rust example calls `BezierCellView::map_class` on each single-span
parent, not a second compilation of a private verifier. Accept `Regular`
or a certified simple or quadratic pole exactly along `u=w=1`. A zero with
a noncollapsed trace, a pole elsewhere, a fold or an unproved sign refuses
before STEP output. This experimental rail exception does not apply to
station solids. No new tolerance or approximation rule.

Run `cargo test --release --locked --offline --example terminal_charts` for
50 seeded similarity transforms, with a folded and a wrong-rail control,
and a noncollapsed contact edge. The historical 50 generated variants and
eight controls yielded single valid solids
on independent OCCT reimport. The eight volume differences were below
1e-6 cubic mm. These checks do not certify a global approximation bound
to the ideal conics, general injectivity or mechanical admissibility.
No arbitrary vertex editing or SolidCraft history operator is implied.

From a checkout with the FreeCAD Python modules available, in fresh output
directories (use the FreeCAD interpreter for the two OCCT scripts):

    python3 scripts/experiments/terminal_junctions.py "$HOME/solidcraft-artifacts/terminal-reference"
    python3 scripts/experiments/terminal_charts.py "$HOME/solidcraft-artifacts/terminal-native" --seeded
    cargo run --profile iter --example terminal_charts -- "$HOME"/solidcraft-artifacts/terminal-native/*.json
    python3 scripts/experiments/check_terminal_charts.py "$HOME/solidcraft-artifacts/terminal-native" "$HOME/solidcraft-artifacts/terminal-reference"
