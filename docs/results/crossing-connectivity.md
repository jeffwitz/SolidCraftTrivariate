# What changes in a shared crossing edit?

Capability reception. [Pre-measurement checks](../capabilities/crossing-connectivity.md)
`91b5b7d5`, [five exposed documents](../capabilities/canonical-crossing.md#shared-desktop-reception-2026-12-21)
`f810f0e4`, reader and comparator `079c38e8`.
[Full digests and explicit witnesses](crossing-connectivity/replay.json).
No new material, performance, stress or coverage claim.

The [identical-net control](../capabilities/canonical-crossing.md#edit-propagation-control)
answers a different question. Moving a control point may make a map
ineligible for byte reuse without changing any face neighbour. Conversely,
the same element count or the same distribution of valences cannot certify
connectivity. Do not select a replacement pattern on either count alone.

## Observations

All five revisions passed complete native replay and exact independent
face pairing. All have 64 logical parents and 240 distinct pairs of
neighbours. In **each** edit a bijection preserves the parent contact
sides, their orientations and the sets of design owners. This test ignores
how many face rectangles make up a contact. The counts below do not.

| Design | Hexes | Paired sides | Between parents | Skin sides | Fine oriented bijection with baseline |
| --- | ---: | ---: | ---: | ---: | --- |
| Nominal | 6,574 | 18,354 | 3,170 | 2,736 | Reference |
| Cut depth 39 mm | 6,574 | 18,354 | 3,170 | 2,736 | Yes |
| Height 51 mm | 6,574 | 18,354 | 3,170 | 2,736 | Yes |
| Radius 2.1 mm | 6,336 | 17,698 | 3,137 | 2,620 | **No**; one repetition less |
| Bevel 0.30 mm | 6,574 | 18,354 | 3,170 | 2,736 | Yes |

For the three equal-size edits the oriented element correspondence is
unique with fixed chart axes. Zero mismatches of parent membership,
ordered sheets, constructor roles, degrees, weight classes or physical
labels. No displacement field, THB marks or physical metrics were compared.

![Parent adjacency and repeated sheets](crossing-connectivity/radius.png)

### Radius: different subdivision, not a replacement of the construction

There are 25 longitudinal sheets in the baseline, 24 after the edit, plus
the two stock ends. The sketch of the middle run shows **eight** versus
**seven** of these sheets. Indices start at zero. Of twelve sheets of the
right size, eight (8–15) give the correct oriented gluing after contraction.
The rest (17–20) do not. Degree and constructor labels alone do not
resolve the ambiguity. Removing 10 or 11 misassigns 12 external regions;
removing 12–15 misassigns 26. The operation and source curve must travel
with each side.

Only 8 and 9 pass **all** checks. These are not two different edits:
they are adjacent copies of the same transverse pattern, with a one-to-one
same-parent pairing. Keeping either copy represents the same discrete
merge `A A B B C C C C → A B B C C C C` (letters denote distinct source
sets). Neither copy has priority by physical distance. The repeated sheet
has 232 grid cells and six rim cells, in eleven parents. The other 53
parents retain their span counts. The change is not confined to the
fillet: this sheet also crosses the opening walls, bottom and chamfer.

After identifying the repeated layer there are 17,460 surviving original
face pairs and 238 spliced pairs. Their sum is exactly 17,698. All 6,336
remaining cells correspond, with zero degree, weight class, constructor,
ordered sheet, parent partition or ownership mismatches. The count change
by degree is 228 fewer `(8,2,2)`, six fewer `(2,2,2)` and four fewer
`(2,3,2)`. There is no prism, tetrahedron or change of cell family.

Only **after** matching, inspect the spacing rule in `layout.sections`.
The affected interval between a turn and a sketch station is about
4.244991 mm at R2, above the `2R = 4` spacing limit, hence bisected. At
R2.1 it is about 4.182497 mm, below `2R = 4.2`, and one sheet is admissible.
This accounts for the two-to-one subdivision. This is **not** a proof
that an exact geometric knot can be removed or that the edited geometry
could pass all certificates on the old subdivision.

### Reading the evidence

A run `[i,j,n]` means `i+k ↔ j+k` for `0 ≤ k < n`, using the native replay's
cell order or parent list order just to **report** the tested witness.
`fine: []` means no bijection. `changes: {}` means no attribute mismatches
under that witness. `sheets` lists every successful oriented contraction,
including attribute failures. A null twin is not a transverse copy.
Neither an unchanged parent name nor a spatial match was required.

The first draft counted removed ports on the *already contracted* graph,
returning zero. Count them on the original neighbours and require two per
removed cell. An end neighbour exposed a missing-side comparison in the
twin check. Keep both controls in `test_cross_connectivity`. Seven tests
include 50 independently seeded generated complexes and their moved,
rescaled and renumbered copies, the eight square orientations, bad native
records, distinct attributes, same-signature rewiring and a non-product
sheet. These are not 50 new families of crossed holes. A further replay
of the five discrete graphs after independent permutations of their cells,
parents and traversal orders gave identical verdicts (including all
candidate mismatches) with different witness runs. For this last control,
seed Python `random.Random` with `274137 + i` for the five rows above in
order from zero. Sample the full cell list, then the sorted parent list,
then shuffle cell insertion order. Transport every link and compare the
JSON except fields ending in `_runs`.

**Implication.** Track parent connectivity, the oriented cell complex,
constructor and source correspondence, and exact coefficient reuse as
separate predicates. The last is relevant to geometric reuse, not to
classifying a topological edit. The global planner still recomputes the
piece. These observations do not license reusing a certificate, a field
or a stiffness matrix, and do not establish minimality or geometric locality.
