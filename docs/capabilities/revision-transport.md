# Transport between compatible cap revisions

**Capability.** Rust library, in memory. Start with a valid native feature,
an existing cap contour and side, a replacement of the same kind (fillet
or chamfer), and a positive per-revision cell budget. The native editor
resolves the operation, retains its selected entities and replays its suffix
on a clone. A caller can inspect the resulting feature or consume the pair
to recover it. The original is immutable. No new file format or host action.

## Correspondence

The source and target use the same local unit coordinates within paired
cells of the exact temporary conforming grids. A parent knot may move.
Each cell exposes its parent ID and both original parameter intervals.
Each component of the address changes by affine interpolation between
the corresponding interval endpoints. This gives a continuous piecewise
affine change of parent parameters, generally with different one-sided
derivatives at breaks. Evaluate the original and revised rational maps and
subtract their physical positions (mm) and local derivatives (mm per unit
coordinate). Extraction and breakpoint ordering are exact on quantized
inputs. The two evaluations and subtraction use binary64. No additional
geometric tolerance is introduced. Small differences can lose precision.

The changed operation and all subsequent operations must preserve the native
partition on both paths. Both atlases must pass the existing structure and
oriented trace checks. Pair cells in increasing tensor order within the same
parent. Check a single strictly increasing bijection of cuts per axis,
including all knots with multiplicity, unchanged degrees and matching
interface and design-region endpoints, orientation and design lineage.
Conforming closure means every cut on a linked rectangle has a counterpart.
The two ordered lists therefore pair by rank, reversed where required.
On each subrectangle affine transport agrees at the corners and hence
everywhere. Each corresponding point has one target position on the join.

Require equal certified map classes including singular locations in each
cell. This preserves the declared pole identifications without evaluating
an inverse at the pole. Global material coverage and absence of other
self-intersections remain obligations of the original native constructors.
No certificate is issued for intermediate blends. The design difference
is neither a mechanical field nor a derivative with respect to the radius.

## Refusals and checks

Refuse missing edits, changes of kind, invalid native replacements, topology
edits or rebuilds in the affected suffix, embedded creases, incompatible
partitions or singular sets, failed exact restriction or budget exhaustion.
Reordered representations may be refused conservatively. Solve the target
as a native body subject to its own loading and analysis checks.

Run `cargo test --profile iter --locked --test revision_transport`.
The seeded suite varies dimensions, position, quarter turns, scale, side
and treatment on 52 prismatic cases. Compare derivatives to central
differences. On the compact native pocket compare all four lip patches
to the analytic circular change, solve the target, reopen and reverse.
