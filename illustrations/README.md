# Public overview illustrations

These SVGs are editable, standalone educational diagrams, not measured kernel renders. They are separate from the generated kernel-figure manifest used by the scientific guide.

- `construction-tree.svg`: dependency and replay diagram for the isolated S4.4 acceptance example.
- `pocket-opening.svg`: parallel projection and axial meridian of the 8 × 8 × 5.25 mm stock, r = 1 mm, depth 2 mm. The fillet detail is a quarter-circle of radius 1/16 mm, enlarged equally in both coordinates.
- `compact-pocket.svg`: schematic incidence beneath the floor; four surrounding parents and either one or five central parents. It does not show measured knot lines.

The [acceptance source](https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/scripts/headless_plugin/blind_pocket.py) defines RIM_FILLET = RADIUS / 16 (0.0625 mm). The [closeout prose](https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md) says 0.25 mm; the figures deliberately follow the executable source. Neither the figure nor this documentation change is a new kernel certificate or GUI acceptance.

When the feature scope or demonstration changes, update the diagrams and captions together. Main and candidate status must remain distinct.

The construction tree now includes paired magnified details of the sharp
and rounded opening rim, and repeats the rounded detail after depth replay.
The true full-section fillet radius remains 1/16 mm; orange denotes the
material removed by the opening fillet, not the pocket floor.

The construction tree uses a pedagogical opening fillet of radius 0.75 mm in the full sections as well as the details. This larger radius is not a tested kernel input. The original headless witness and separate pocket-opening figure use 0.0625 mm.
