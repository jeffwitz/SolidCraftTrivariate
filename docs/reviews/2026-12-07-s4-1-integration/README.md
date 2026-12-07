# S4.1 integration: local through hole in an untreated parent (library)

Date: 2026-12-07. Branch `claude/s4-through-cut`, validated revision
`60c1add` (clean tree, receipts not cached, private target dir). Owner
authorization: brief "Clôture S3 et poursuite S4" (integration after T2 and
review of the assertions). **Scope: library function
`section_patches::through_cut` only; not routed in the plugin, not in
`NativeHistory`, not persisted** (S4.2). Capability spec:
`docs/capabilities/through-cut-untreated-parent.md`.

## Checks (logs in this folder, `summary.txt`)

| Command | Result | Time |
|---|---|---|
| `make check` | pass | 481 s |
| `CHECK_PLUGIN=1 make check-integration` | pass (plugin 47 tests) | 68 s |
| `s4_through_cut` + `s4_isolation_witness` | pass (6 + 1, 1 ignored = full campaign) | 40 s |
| full generated campaign (`generated_through_cuts_after_treatments_full`) | 72 cuts accepted, 0 refused; 71/72 chamfers of the new hole pass; 1 capacity refusal | 68 s |
| spline corpus reference (`native_cap_edits_of_generated_spline_holes`) | unchanged: 61 pass, 11 refused (3 proven folds, 6 inconclusive, 2 integer range) | 80 s |
| export audit (`every_corpus_body_exports_a_closed_native_step`) and cut-body STEP export (invariance test) | pass | 4 s |

## Assertions reviewed (owner's list)

- Outer contour reproduced exactly: `through_cut_results_reproduce_the_parent_outline_and_cover_every_face`
  evaluates the replaced parent and the new parent exactly at `2p + 2`
  rational points per span of each side, on both caps.
- Conforming interfaces: `NurbsBody::validate_structure` (exact comparison
  on common refinement/elevation) on every result; corner lines identical
  homogeneous controls by construction.
- Design regions and provenance: every face of every new parent covered by
  a region or an interface; the replaced parent appears nowhere; four wall
  regions with the cut's operation id, entity id and role; `replaced` and
  `created` returned.
- Untouched parents byte-identical (every test).
- Hole = subtracted volume, no overlap: removed volume `pi r^2 h` within
  1e-6 (independent quadrature of replaced and created parents), every new
  cell with a strictly positive planar Jacobian certificate; positive
  Jacobians plus an exact boundary and equal area exclude overlap.
- Atomic refusals: crossing circle, treated parent, centre in a hole (input
  unchanged).

## Refusals, kept separate

- Geometric/class refusals of the cut in the campaign: none.
- Integer capacity (not geometric), kept reproducible in the corpus: chamfer
  of the new hole `g5-patch7_layer0-1` (scale 1/2, radius 0.649 mm, setback
  1/32 mm): `native_cap_exceeds_native_integers`.
- Spline corpus references (S3, unchanged): 9 geometric (3 proven folds,
  6 inconclusive certificates), 2 integer capacity.

## PR size exception

Production code about 830 net lines (`through_cut/mod.rs` 368,
`through_cut/ring.rs` 395, `jacobian.rs` +56, small exports), above the
800-line guideline; the owner accepted a motivated exception (modules
already split by responsibility).
