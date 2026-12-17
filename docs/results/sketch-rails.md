# Do shared sketch derivatives survive in the volume?

The [protocol](sketch-rails-protocol.md) was committed at 4b090c2e.
The baseline is 0d989aee. We regenerate both sets of rails from
the same quantized sketches and use exactly the same global layout
selector, extraction, radius and budget. The [coupled fit](../capabilities/sketch-rails.md)
runs before the material partition. It preserves the sketch events and
the specified tolerance. It can change the interior of a fitted cubic.
The corresponding volumes need not coincide. No mechanical field or
stress was evaluated.

## Why couple the two walls?

The first implementation (b1b99a29) treated each rail independently.
On the rounded history it reached 111 / 328 / 543 instead of
170 / 304 / 508 C⁰ / C¹ / C². The count of exterior tangent-plane
witnesses fell from 110 to 33. Though the primary counts improved,
the transition matrix exposed **29 lost height joins**. The first
trial on the plain history lost the same 29. Neither pilot was run
on the reserved series.

| Development history | C⁰ → C¹ | C⁰ → C² | C¹ → C⁰ | C¹ → C² | Controls | Fitted volume change (mm³) |
|---|---:|---:|---:|---:|---:|---:|
| Rounded | 53 | 35 | 29 | 0 | 5,771 | −0.189310501341 |
| Plain | 35 | 22 | 29 | 29 | 4,216 | −0.189310501341 |

The taper speed depends on *both* wall ordinates. Continuing one
above a true corner on the other can activate the old
[linear speed repair](../capabilities/mixed-global-net.md) throughout
the smoother run. There the repaired speed no longer follows the
taper. Revision 0111c41f treats a source corner on either height wall
as a shared limit for new fits. This is a conservative choice. It can
leave a kink in the approximation of the opposite wall. The two-cut
history is a development example. The held inputs cannot establish
transfer to arbitrary shapes.

## Checks on the final construction

Use the lowest order on all fragments of an original join between
different input pieces. Count new internal cuts separately. An order
must hold on every scalar extraction column. The comparison checks the
source identities, piece types, conic weights, abscissae and original
incidences including every partial window. The independent tests
reconstruct local ordinates, check positive weights and row sums,
count connected supports and difference individual columns. The
[exterior diagnostic](mixed-global.md) tests corner tangent planes
on **all working sweep fragments**. It only counts witnessed
discrepancies. A missing witness is insufficient to prove smoothness.

### Two cuts before and after the upper round

The primary gates pass. Each cell below gives C⁰ / C¹ / C². The
direction rows are for the coupled construction.

| Measurement | With upper round | Without round |
|---|---:|---:|
| Original joins | 982 | 414 |
| Previous global net | 170 / 304 / 508 | 116 / 63 / 235 |
| Coupled global net | **90 / 353 / 539** | **65 / 95 / 254** |
| Along sweep | 86 / 78 / 346 | 61 / 37 / 172 |
| Along height | 4 / 193 / 29 | 4 / 58 / 0 |
| Along depth | 0 / 82 / 164 | 0 / 0 / 82 |
| Source pieces and partial joins | 449 and 24 | 225 and 16 |
| Working elements, before → after | 554 → 554 | 277 → 277 |
| Controls, before → after | 6,231 → 5,683 | 4,971 → 4,315 |
| Support, median / maximum in elements | 4 / 16 | 3 / 16 |
| Coupled volume (mm³) | 166928.544145458 | 167146.086982609 |
| Fitted volume change (mm³) | −0.180667593790 | −0.180667593790 |

With the round, 49 original C⁰ joins become C¹ and 31 become C².
Without it, 32 become C¹ and 19 become C². All other original orders
stay unchanged in each history. In particular the 29 lost height joins
of the pilot are retained. The change in fitted volume is the same in
both histories because the upper round keeps its exact separate volume
correction. Neither volume change is an error estimate. The curve
certificate controls positions relative to the source under its
parameter correspondence. It does not bound tangents or stresses.

The rounded layout still inserts 29 internal C² and two internal C⁰
joins at the midpoint split. On **all** working faces the new census
is 132 / 395 / 592. The plain layout adds no midpoint splits and
gives 91 / 123 / 254 including closure. As in the previous study, a
count on working faces cannot be compared to one on original joins.

| Diagnostic on the remaining sweep C⁰ fragments | Rounded, old → new | Plain, old → new |
|---|---:|---:|
| Different exposed tangent planes witnessed | 110 → 39 | 68 → 26 |
| Other nonparallel first derivatives | 48 → 36 | 36 → 27 |
| Proportional, still blocked | 10 → 10 | 6 → 6 |
| Other homogeneous mismatch | 0 → 0 | 0 → 0 |
| Prism incidence | 4 → 4 | 2 → 2 |

A corner of the original quantized profile, a conservative stop on its
opposite wall and a failed approximation proposal can all leave C⁰.
This audit does not assign a unique cause to each witness. It neither
proves impossibility for a more general construction nor establishes
continuity of a mechanical approximation.

### Paired circular controls

For both named orientations, 58 / 24 / 81 became 42 / 19 / 102.
On every generated input check the two order totals separately against
that input's own baseline. The independent volume check uses two
orthogonal equal-radius cylinders with their full common volume
16r³/3 and the analytical perimeter loss when rounded.

| Series | Previous C⁰ / C¹ / C² | Coupled C⁰ / C¹ / C² |
|---|---:|---:|
| Development, 50 | 4415 / 3509 / 6314 | 2432 / 4051 / 7755 |
| Reserved, 10 | 901 / 647 / 1210 | 492 / 763 / 1503 |

All 60 pairs pass the frozen per-input gates. These are transformed
examples with repeated shapes. In particular, LCG parity correlates
the radius with the choice of round and orientation. Only six normalized
radius / round combinations occur in development, four of those in the
reserved series. The reserved series tests different input parameters,
not a new family. Its gates do not exclude an individual loss of order
hidden by a gain elsewhere. The exact diamond controls retain identical
nets, volume and corners.

### Supplementary transformed-history regression

The command below also rotates the noncircular two-cut part by a quarter
turn, translates it, and repeats at double scale. The second sketch is
local to the moving frame. Only section inputs and typed edits go to
the new constructor. No body is supplied. These are engineering checks
added after the paired study, outside the frozen comparison.

| Placement | Plain C⁰ / C¹ / C² | Rounded C⁰ / C¹ / C² |
|---|---:|---:|
| Rigid motion | 65 / 95 / 254 | 90 / 353 / 539 |
| Rigid motion, double scale | 105 / 93 / 279 | 135 / 386 / 608 |

At double scale the absolute approximation budget stays fixed. The
plain and rounded piece counts rise to 261 and 519. These totals have
different denominators from the original part. All four outputs have
partial faces and maximum support 16.

## Protect the existing construction

This option rebuilds the two-cut solid offline. The ordinary route
still calls the previous fit. Keeping the source branch alive through
sorting replaces a borrowed entity string by a borrowed branch. The
lineage string is taken directly from that same branch. The operation
reader still refuses to skip a chamfer or another unsupported edit in
this experimental construction. No solver, tolerance or document
change. The following commands are the separate regression gates.

    make check
    make check-published-geometry
    cargo test --release --locked --offline --lib synchronized::graph::
    cargo test --release --locked --offline --no-fail-fast \
      --test transverse_profile_cut --test transverse_profile_history \
      --test axial_boolean --test crossed_tool_boolean --test box_cylinder_boolean \
      --test nurbs_cross --test three_fillet_vertex --test orthogonal_unequal_fillet \
      --test cap_plan_t2 --test mitre_corner --test embedded_edge_operations \
      --test transverse_transitions --test cap_edge_constructor -- --test-threads=2

## Reproduce both constructions

Set `work` to an existing output directory. The operation reader
uses only the construction history in the archived file. The native
audit is separate. Its STEP output is never a construction input.

    cargo build --release --locked --offline
    unzip -p docs/results/crossed-localization/inputs.zip feature.json > "$work/cross.json"
    unzip -p docs/reviews/native-chamfer-gismo/chamfer-reception.zip feature.json > "$work/chamfer.json"
    cp docs/reviews/compact-pocket-fillet-rails/native-feature.json "$work/pocket.json"
    for input in cross chamfer pocket
    do
        target/release/solidcraft-trivariate audit-native-feature "$work/$input.json" "$work/$input.step"
    done
    cargo run --release --locked --offline --example post_uspline -- "$work/cross.json" --global
    cargo run --release --locked --offline --example post_uspline -- "$work/cross.json" --coupled
    cargo test --release --locked --offline --test mixed_sweep global::rails:: -- --include-ignored --nocapture

The supplementary check verifies the input SHA-256, native replay,
body digest, explicit rejection of an unsupported operation in the
experimental converter and placement cases. Supply a release directory
containing both binaries and an existing working directory.

    python3 tests/references/sketch_rails_history.py target/release "$work"

### Validation record

The Rust sources and paired tests were frozen at 0111c41f. The three
branch tests and `make check` passed. The manual at 848f7fcd with the
regenerated equations committed in e564b94a passed the HTML checks
(48 Sphinx and 1,817 Rustdoc pages). The two named tests, development
and reserved runs used the same Rust sources at e564b94a. They ran
separately, with the reserved test last. The command above groups
the same tests for reproduction.

At e564b94a, `make check-published-geometry` passed all 39 geometry
checks and replayed 255 of 255 recipes. The supplementary script
reproduced the archived body digest for the chamfered through hole,
the pocket with an opening fillet and the rounded crossed cuts.
All four transformed operation histories passed. An unsupported
chamfer in the experimental conversion returned
`mixed_unsupported_treatment` as required. These results protect
the tested native workflows. They do not extend the set of edits
admitted by the converter.

The native test command passed 85 tests across 13 suites. Five
manual tests were ignored (assembly, edit growth, prefix timing,
the extended vertical size sweep and the multi-opening sweep).
All 50 generated perforated plates completed four operations each.
The targeted tests include three fillets meeting at a vertex,
intersecting bores, conical chamfers after a crossing, replacement
and rejection of stale selections. The [supplementary script](../../tests/references/sketch_rails_history.py)
was added verbatim at fc84e0d8 after running against e564b94a.
