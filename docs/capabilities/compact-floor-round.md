# Fillets and chamfers on an extruded floor in the original parents

Capability · Offline construction on the audited wide body. The caller supplies
a floor design face, a fresh operation identity and a positive rational radius.
The function returns a new body. Its input remains immutable.

## Paired strips

Start with a valid, consistently oriented sharp two-level extrusion with one
common base. The local height direction is the third parameter, parallel to
a signed coordinate axis. An incident floor strip is linear in its radial
parameter. Either lateral axis can be radial. Straight spans may be
degree elevated inside a quadratic chain. A straight axial generator may
already have interior knots if the height is affine at those stations.
The floor and wall partners must each form a closed oriented loop. A
design floor selects one connected recess. A bore can continue through
its centre. Partial matches and reversed contour directions are allowed.

Transport the offset and rise to coincident corners of adjacent parents.
For a hanging corner in a straight cross section use the affine position
on the supporting segment. Keep the floor station fixed on other recesses.
Recheck every oriented interface after continuation. Any mismatch rejects
the complete edit. The parameterization of a neighbouring tall parent may
change even when the exposed surface stays fixed.

Orient the pocket to the left along the contour. Require a smooth convex
chain of segments with rational unit normals and separated quadratic
Bézier arcs with exact circular supports. The radius must fit the depth,
curvature and available floor strips. Refuse ambiguous levels, unsupported
directions, interrupted chains, sharp turns, multiple treated sides of one parent, prior
embedded edits, exhausted strips and missing or reused identities. Refuse
a failed structural, orientation or strict determinant check. The certificate
currently needs extracted controls that fit signed 64 bits even though
the native parents use 128-bit storage.

## Junctions on two-level floors

If a smooth paired strip is unavailable, recover walls from actual lateral
interfaces and exposed traces incident to the named cap. Use every span's
oriented normal. A straight side constrains the normal projection, an arc
constrains both coordinates. Two straight constraints determine a common
miter. This is the intersection of the two profiles, with a possible sharp
crease between them. There is no implicit ball patch. The entire meridian
then belongs to the tall side. The low cap stays flat. An internal sloping
section falls by at most half the available base thickness. No new parent
or interface is introduced.

Solve shared rational trace constraints, in deterministic control order,
at five stations per common interval for quadratic or linear contours.
After clearing the two denominators the degree is at most four. The final
exact oriented interface audit is mandatory. Reject incompatible offsets,
missing wall spans, exhausted arc radii, collapsed lines, folds and
unproved determinant bounds. This path permits the isolated simple zeros
specified in [parent analysis](parent-spline-analysis.md). A local determinant
test alone does not certify global material equality. Check the rebuilt host.
The named rectangle and mixed recess tests include rigid transforms, scaling
and reversed storage. Seed 20261228 defines 50 rectangular junctions for
the generated test, separate from the named replay.

## SolidCraft history

FloorRound splits the contiguous terminal sequence of active automatic
fillets and equal-distance chamfers from a private timeline. Use literal
positive sizes in millimetres. Fillets require automatic turn and keep-edges
overflow. Rebuild the sharp prefix with the ordinary column operator.

For each named edge require unambiguous ownership of one upward design
face by the two incident operations. Verify the cap and wall roles, then
the exact 3D edge witness against the appropriate segment or circular arc.
The directions of Cartesian wall names must agree with the tool normals.
A missing witness is admissible only when the matching wall carries the
whole tangent loop. Walk shared endpoints with the same oriented normal.
A sharp turn terminates propagation. Select adjacent edges together for
a common miter. Separate operations may not reuse a wall. Only the incident plane rule below permits meeting a previously changed vertex. Reject a selected region that straddles a
sharp turn. A new edge created by an earlier fillet is outside the contract.

Resolve every operation on the immutable original complex and check every
accumulated prefix. Build all affected traces together, including disjoint
floors at a common height. Keep an individual operation identity, profile
and size per treated wall. A bevel has linear inset plus rise equal to its
distance, represented rationally with the same height weights as the round.
The maximum requested size fixes a shared station only. It never replaces
the local size. Refusal returns no partial body. Validate the rebuilt host
against the result before analysis. No silent fallback to a sharp model.

When two round ends bound an untreated span, add an internal knot at
its midpoint before resolving heights. A free middle rise avoids imposing
a zero vertical derivative on the entire free edge. Recheck both sides
of the knot with the same determinant and trace requirements.

The two-argument compact_floor example takes a saved timeline export
followed by an output stem. The six-argument form still consumes an
audited sharp body and a full floor selection. Use the named tests
public_ordered_finishes and public_separate_annular_edits for transformed
histories, distinct distances, partial chains, repeats and ambiguous picks.

## Incident plane in a later operation

Recover the independent setback construction from selective stock edges
on the common height of a recess. The first operation must be a symmetric
bevel. Require two terminating straight spans making a convex right angle
inside the recess. Require a witness on the surviving edge, strictly beyond
the first setback. A later bevel or round may reach at most that setback.
When operations meet, any rounds must share the smallest selected size.
The names of both operations survive. No tolerances are consumed.

For a bevel of size b, the inward displacement at height h is
max(b − h, 0). Collect the positive break heights in order. At each,
solve the same coupled trace equations with the remaining displacements.
Interpolate linearly between successive upper stations. On the first
band at a round contact, use the round's exact quadratic height controls
for both faces. The adjacent plane then satisfies inset + height = b
identically. The first band uses its own height even inside unselected
blocks. Each named face stops at its own knot. The CAD partition remains
unchanged. The mixed contact can have a certified isolated vertex.

Run the named public_ordered_bevel_corners test for material-side plane
and circle equations, a rotated and scaled copy, and atomic refusals.
Seed 20261228 defines 50 additional cases in generated_ordered_bevel_corners.
The directed OCCT checks used two bevels of sizes (1,1) and (2,1) mm
and a bevel followed by a round with the same two size pairs.
A prior round can introduce a vertical treatment plus a spherical, conical
or spline corner on replay. The unoriented union of the old edge names
would lose the distinction. Refuse that case before constructing a miter.

## Geometry and regularity

For inward offset and height above the floor use the meridian

```text
(d, h) = r ((1 - t)^2, 2 t^2) / (1 + t^2)     0 <= t <= 1
(d - r)^2 + (h - r)^2 = r^2
```

At the floor the tangent is horizontal and at the wall it is vertical.
The old internal partition meets the new boundary at t = 1/3, hence at
(d, h) = (2r/5, r/5). This moves the internal seam away from both lines of
tangency. Insert the radial break on the low side and the height breaks on
the high side. Use the same homogeneous endpoint on both strips. Transport
the profile along the linear or circular supporting curve. Each resulting
round region carries the operation and its source face. The remaining
floor and wall keep their design identities and have smaller domains.

* Geometry uses rational arithmetic on the supplied quantized body. No
  approximation budget is consumed. Check the original interface records
  on the common refinement, including orientation. Global coverage depends
  on the admitted source and support topology. The external material
  comparison is a separate check on the public example.
* The smooth paired-strip map requires a positive Bernstein determinant certificate on every
  closed extracted span. This construction needs no singular contact rail.
* Analysis remains experimental. The desktop path must still refuse an
  unsupported native treatment. A boundary between fixed and free faces
  may produce an unbounded stress even on regular rounded geometry.

## Replay

From the repository root, use a fresh output directory.

```sh
cargo test --locked --offline --profile iter --test compact_floor
work=$(mktemp -d)
cargo run --locked --offline --profile iter --example wide_columns -- \
  tests/regressions/closed_arc_columns/cases/blind_obround_slot.export.json \
  "$work/sharp" --placed
cargo run --locked --offline --profile iter --example compact_floor -- \
  "$work/sharp.body.json" 'composite/feature-2,feature-3,feature-4/end' \
  feature-5 1 1 "$work/compact"
```

Seed 20261227 covers 50 generated slot instances with changes of outline, radius,
scale, translation and axis orientation. Check against the independent
distance to the slot spine on each treated region. The named test also
checks refusals, immutability, reload and STEP export. On the public slot
the edit retains all 24 parent identities and all 54 interface records.
Ten parents are identical. The resulting 48 Bézier spans are restrictions
of those 24 design volumes.

The [optional analysis replay](../../scripts/experiments/compact_floor/README.md)
uses this geometry without changing the saved parent net. It is scoped
to one public study. The operator itself has no fixture dispatch.
