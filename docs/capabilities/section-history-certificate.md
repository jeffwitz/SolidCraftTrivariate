# Capability · Certify a layered section against a SolidCraft history

Kind: Capability. Code: `src/section_history/`. Command:
`examples/certify_section_history.rs`. Tests: `tests/section_history_certificate.rs`.

## Admitted class

- Blocks of degree one or two in each direction, which pass
  `certify_rounded_planar_section`, with one material flag for each layer.
- A history that [`PlaneHistory`](plane-history.md) reads.

## Result

`certify_section_history` certifies the section itself before anything else:
no caller has to do it first. `build_from_history` also builds the body, and is
the only path that may say that a body matches a history.

The answer is a certificate with the largest deviation, a refusal with a layer
and a place, or `Undecided` at the budget. A profile whose proof was not
completed is reported as not certified, not as a profile that crosses. There
is no body in the last three cases.

## Argument

All decisions are signs of integers.

1. **Heights.** Every height of the history is a layer limit. In one layer the
   history is then an ordered list of additions and removals of plane loops.
2. **Blocks.** Take a piece of a block and a loop. If every curve of the loop
   leaves the piece on one side, within its tolerance, one point that is clear
   of the loop decides which side. Else the membership is unknown. The list is read in three-valued logic,
   because an unknown loop often does not matter. A known material is compared
   with the flag. An unknown one cuts the piece in four.
3. **Outline.** A side used by one block only is free. Just across it, the
   history must be empty in every layer. A curve that runs along the side is
   stepped over; the others are treated as in step 2. This step finds a block
   that is missing, and a stock wider than the section.
4. **Rest of the history.** A part of the history outside the section, and
   away from its outline by step 3, has a boundary made of source curves. So
   each piece of each source curve must bound no material, or lie in the
   section, or lie on its outline within the tolerance. This step finds a
   separate part, whatever the share of its loop that bounds material.

The tolerance has one condition. It may let a piece pass a curve only between
the two ends of that curve. Before the start and past the end, the test is
exact. Without this condition a strip thinner than the tolerance could cross
the contour at the joint of two tangent curves: each curve alone would end
within the tolerance of the strip, and the whole strip would be taken for one
side. `a_thin_strip_across_a_tangent_joint_is_not_taken_whole` keeps this case.

Steps 2 to 4 leave a piece undecided only when all of it is that near a source
curve: it is smaller than the tolerance of the curves it meets, or it lies
whole within the tolerance of one. A certificate therefore says: the two
materials differ only within `maximum_deviation_mm` of a source curve.

Steps 2 and 3 do not imply step 4, and one witness for each source loop does
not replace it: a later cut can remove the material at the witness only.

## Choices that matter for the run time

- Breadth first. Depth first follows a curve down to the tolerance before it
  reads the large piece that shows a difference.
- The test of a curve against a piece has one tolerance on one side only. A
  block side that follows a curve is then decided at once, without a cut.
- In step 4 the free side is cut together with the source piece. Its control
  triangle would otherwise hide a piece that is near it and does not touch it.
- No fraction is reduced in the sign tests.

## Limits

- The limits of the reader: nested or touching profiles, other axes, tapers,
  revolutions, fillets and chamfers.
- The certificate compares material. It does not name host faces.

## Qualification

The full seeded qualification set contains 72 admitted histories by default:
24 seeds each for straight grids, circular tubes and mixed half-rings. Run it
with `SOLIDCRAFT_FULL_CAPABILITY_QUALIFICATION=1 cargo test --offline --locked
--profile iter --test section_history_certificate -- --nocapture`. Every named
public fixture is checked under translation, all four in-plane quarter-turns
(including the planar axis permutation), and uniform scales of `10^-6`, `1`
and `10^6`. The generated cases span those poses and scales with fixed seeds.
Near-miss refusals include removed operations, enlarged history dimensions and
widened sections; dedicated cases cover missing material, inverted layers,
separated material, invalid section topology and a source curve-size ratio of
`10^6`.

Routine T0–T2 runs use six seeded admitted histories and two mathematically
diverse fixtures under the full transform set. They are fast discriminating
checks, not a qualification claim. Full T3 qualification remains a separate
milestone and must include the complete 72-history set and every fixture
variant; a fixture-only run does not qualify this capability.
