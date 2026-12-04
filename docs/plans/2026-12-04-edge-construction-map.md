# Edge-treatment construction map

Kind: Capability (planning document, G0 of the general edge-treatment
mission). Line references are to `origin/main` at `1b1c5f9`; PR #30 is read
from `origin/luna/native-cap-perimeter`.

This map lists every construction currently reachable from
`edge_ops::treat_edges`, its exact admission conditions as written in the
code, the edge classes it covers, and whether the general path
(`embedded_edge_prepare` + `nurbs_fold_edit` + `embedded_edge_edit`) is
expected to replace it. Edge classes follow `edge_ops::request::edge_class`
(`src/edge_ops/request.rs:232`): `V` extrusion-parallel crease between two
lateral faces, `C` cap/lateral crease orthogonal to the extrusion, `F`
pocket-floor/wall crease, `X` anything else.

## Dispatch order in `treat_edges`

`src/edge_ops/request.rs:722`:

1. An `embedded_nurbs_operand_v1` envelope goes to
   `embedded_edge_edit::treat_request` (`request.rs:723-725`) and nowhere else.
2. Otherwise a legacy operand carrying `solidcraft_operand` tries
   `curved_parent_edit::try_construct`, then `exterior_parent_edit::try_initial`
   (`request.rs:754-771`).
3. `OuterCapEdges` selections go to `perforated_perimeter::from_history`
   (`request.rs:778-780`).
4. Everything else goes to `construct_treat_edges_geometry`
   (`request.rs:616`): a `Face` selection with four `C` chains goes to
   `rectangular_perimeter` (`request.rs:627-631`), a closed `C` chain to
   `curved_cap::apply_closed_cap` (`request.rs:653-658`), and one open `C`
   or `V` chain to `local_edge_span::apply_affine_cap_edge_spans`
   (`request.rs:678`).

A prepared native operand therefore never reaches a specialized
constructor, and a legacy operand never reaches the general path. G4 must
change step 1 only for classes the general path qualifies.

## 1. General path: `embedded_edge_prepare` + `nurbs_fold_edit` + `embedded_edge_edit`

Admission, preparation (`embedded_edge_prepare::prepare_embedded_edges`,
`src/embedded_edge_prepare/mod.rs:67`):

- Only census chains of class `V` become targets
  (`src/embedded_edge_prepare/prism.rs:133`). `C`, `F` and curved chains are
  never prepared and never become `embedded_edges`.
- Every owner cell of a target is one Bezier cell per parent
  (`prism.rs:42`), a translation prism (`prism.rs:54`), positively oriented
  (`prism.rs:64`) and exactly bilinear planar after rational tensor
  comparison (`prism.rs:80`).
- The cells around a target corner form one open, unbranched fan with one
  common translation segment (`src/embedded_edge_prepare/planner.rs:44`,
  `:53`, `:68`). A two-cell fan that contains no other target is inherited
  as the fold (`planner.rs:355`); otherwise the template is T2 when all four
  corners of a single cell are targets, T1 for one cell, collar for a longer
  fan (`planner.rs:116`; collar limited to `MAX_FAN_QUADS = 64`,
  `src/embedded_edge_templates/collar.rs:4`).
- Axial columns copy the same section template across whole-cap axial
  interfaces and refuse partial or ambiguous continuation
  (`src/embedded_edge_prepare/axial.rs:55-102`).
- Every target ends with exactly two incident cells (`planner.rs:429`).
  The whole operand is refused if any `V` target fails: preparation is
  all-or-nothing over the body.

Admission, edit (`embedded_edge_edit::construct`,
`src/embedded_edge_edit/mod.rs:215`):

- The selection is one `Edge` pair/piece (`mod.rs:180`) present among the
  prepared `embedded_edges`; any other design pair is refused with
  `LineageUnavailable` (`mod.rs:229`). This is how top/bottom edges of a
  prepared operand are refused today.
- Each fold segment parent has degrees `[1,1,1]`, knots
  `[0,0,1,2,2]×[0,0,1,1]×…`, constant weight
  (`src/nurbs_fold_edit/geometry.rs:63`), every axial layer is a translation
  of the section (`geometry.rs:78`), the translations are parallel to one
  normal that is perpendicular to the section plane (`geometry.rs:126`), and
  both section quads are strictly convex with a simple six-point boundary
  (`geometry.rs:152`, `:163`).
- Contacts must lie strictly inside the fold rails and the contact triangle
  must be separated from the four unchanged section segments
  (`geometry.rs:176-209`).
- A selected fold whose operation also owns a `pocket_floor` region goes
  through the floor-termination coupling (`mod.rs:283`,
  `src/embedded_edge_edit/floor_termination.rs:41`).
- Neighbourhoods of two different treatments may not overlap (`mod.rs:301`).

Classes covered: straight `V` edges, convex and reentrant, any rational
dihedral angle, on any planner output whose `V` fans prepare.

Replacement: this is the target path.

## 2. `embedded_edge_edit` pocket-floor termination

Admission: the edge is a prepared `V` fold whose operation owns a
`pocket_floor` region (`floor_termination.rs:41-48`); the fold has a unique
two-support connection to that floor (`floor_termination.rs:141`); the floor
is normal to the extrusion (`floor_termination.rs:157`) and is one whole
parent side, not a partial region (`floor_termination.rs:174-183`).

Classes covered: the lower end of a reentrant `V` edge of a rectangular
blind pocket without a through hole in the floor parents.

Replacement: it is already part of the general path (it couples supports of
a general fold). Generalizing it to other floors is a termination task, not
part of G2; it stays as is.

## 3. `edge_ops/curved_parent_edit.rs`

Admission (`try_construct`, `src/edge_ops/curved_parent_edit.rs:30`):
legacy operand without declared collapsed faces (`:35-43`); `Edge` selection
(`:54-61`) whose pair contains a `through_wall` face (`:62-70`); exactly one
chain of class `C` (`:78-83`); resolved as one **closed** ring (`:84-90`);
every ring segment is one block span between a `cap_start`/`cap_end` side
and a wall side (`:98-109`); the cap-normal degree is 2, or 1 with a curved
tangent and no opposite cap row (`:114-119`). In `construct`: the setback
must not exceed the collar depth (`:209-214`) and all collar layers must
share one end plane (`:218-220`).

Classes covered: closed curved `C` rims (upper or lower) of a through
opening in rounded or layered stock.

Replacement: not before a general curved-edge preparation. G2 covers
straight `C` edges only; curved chains remain with this construction.

## 4. `edge_ops/exterior_parent_edit.rs`

Admission (`try_initial`, `src/edge_ops/exterior_parent_edit.rs:397`):
piece 0 of a `cap_start`/`cap_end` + `lateral` pair (`:367-391`); the
operand has a `through_wall` region (`:401-416`); sectors are parents with a
whole cap region and exactly one whole lateral region on another axis
(`:137-161`); the selected wall is the outer row of a radially ruled sector
whose opposite side is a whole `through_wall` region (`:430-452`). The layout
has two wall rows, no extra run knots and cap degree at most 2 (`:98-104`);
the rail is straight, orthogonal to the layer and monotone (`:163-215`); the
setback is below the layer depth (`:495-500`); each run end is a
**perpendicular planar end wall** (`:315-323`) and exactly two such terminals
exist (`:559-561`). Adjacent bevels: chamfers only (`:481-483`).

Classes covered: straight `C` edges of the outer stock around one through
opening, with perpendicular end faces.

Replacement: G2 targets this class (straight top/bottom edge, both ends on
untreated lateral faces) on prepared operands. It can be marked superseded
once the G1 sweep is green for straight `C` edges on stock corpora (G4).

## 5. `parent_cap_perimeter.rs` (PR #30–#32, not merged)

Admission (`src/edge_ops/parent_cap_perimeter.rs` on
`luna/native-cap-perimeter`): the cap parent is one affine untrimmed cell,
shape `[2,2,2]`, degrees `[1,1,1]`, domain the unit cube, constant weight
(`:56-64`); orthogonal rational unit axes (`:73-79`); an exact rectangular
prism (`:82-95`); a whole exterior cap and all four exterior walls
(`:271-292`). The resulting top face is entirely singular at the mitres.

Classes covered: the complete four-edge cap perimeter of a single-parent
rectangular box.

Replacement: G3 (vertex junctions) must reproduce its volumes through the
general path without a singular face. It is used here only as a volume
reference.

## 6. Frozen block-subdivision constructions

| Construction | Admission in code | Classes | Replacement |
|---|---|---|---|
| `rectangular_perimeter.rs` | `Face` selection with four `C` chains (`request.rs:627`); equal setbacks for chamfers (`rectangular_perimeter.rs:30-37`); one cap patch (`:49-53`); no lateral interface on the cap support (`:59-70`); Cartesian affine support (`:71-73`); no other volume inside the support (`:80-99`); size below depth and half widths (`:102-114`) | Complete rectangular cap rim of a single support block | G3, then retire (owner decision) |
| `perforated_perimeter.rs` | `OuterCapEdges` selection (`perforated_perimeter.rs:31-40`) after a final `face_profile_extrusion_v1` through-cut (`:10-20`); exactly the four outer `C` chains of the original cap (`:54-66`) | Outer rim after a through-cut, by replay of `rectangular_perimeter` | G3, then retire |
| `local_edge_span/` (`apply.rs:44`) | Geometric mode, nonempty spans, piece 0, class `C` or `V` with matching span axis (`local_edge_span/apply.rs:54-81`) | One open straight `C` or `V` chain on a legacy block operand | `V`: already superseded by the general path on prepared operands; `C`: G2 |
| `edge_treatment_complex.rs` | Audited legacy history replay (`edge_treatment_complex.rs:2206`); restricted parametric path `build_selected_nurbs` (`:1718`) | Legacy persisted-Bezier operands | Read-only compatibility; no replacement planned |

## Summary by lot

| Lot | Construction made redundant once green |
|---|---|
| G2 | `exterior_parent_edit` (straight `C`, untreated ends), `local_edge_span` for `C` |
| G3 | `rectangular_perimeter`, `perforated_perimeter`, PR #30–#32 |
| Later (curved preparation) | `curved_parent_edit` |
| Never (compatibility) | `edge_treatment_complex` readers |
