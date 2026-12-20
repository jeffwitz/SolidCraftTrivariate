# J2a — independent whole spline opening template freeze

Offline Claim, C2 = lateral sketch of C5 from `opening-bevel-fit/inputs.zip`
(SHA256 as J1), before any intersections. Extract the equal bevel width D from
the last operation. Work in its own orthogonal sketch coordinates; no other
surface inputs. Test the complete **local operation template** to a fixed outer
interface at three setback lengths and an inner end at depth 3D. Neighbouring
bulk, blind end and crossing are not claims of this gate. In particular no
crossing trial before J2b and J2c pass. Test first 50 seeded nonconic oval
sketches (seed 67219, piecewise polynomial cubic quarter arcs approximating an
ellipse as design input, axes between 3 and 8 mm and D between .15 and .30 mm),
then the named profile, then eight reserved ovals with axes (5+i,4+i%3) mm,
D=.25 mm, i=1..8. Proper axis permutation, translation and uniform rescaling
copies; reject broken loops, zero tangents, cusps, impossible budgets and an
unsupported operation atomically. No stock or recipe-specific constants in the
constructor. Deterministic nets.

Clockwise regular piecewise equal-weight cubic sketch. Nominal bevel joins the
source at depth D to the outward normal offset at the entry; bridge one-sided
offset endpoints at small tangent jumps. The shared approximate endpoint must
be within the error budget of **both** limits. Straight generator interpolation.
Require exact source wall and a pointwise proof over each full source interval
of deviation ≤ APPROX (1 µm) including both join limits. Independent of scale,
use the stronger normalized bound min(1 µm, D/512); no offset-distance
requirement on the outer interface. Prove a one-sheeted strip, no poles or
zero lengths, exact opposite homogeneous traces, strict positive det and
κ₂≤50 everywhere on both rows. Limit 1024 hexes, 12 binary levels of actual
refinement, at most 10 levels of proof subdivision; no rescue by sampling.

Independent readback: exact interpolation identity on both full-depth wall
boundaries and corners of every ruled patch; reconstruct incidence, both
closed loops and generator correspondence; veto by numerical condition,
orientation and distance probes, and volume removed vs parallel-strip
P D²/2 + π D³/3 from independent Gauss integration of original speed
(relative tolerance 0.002, diagnostic with near-tangent joins not a proof).
Archive both successes and failures; no mechanical qualification or change of
contract defaults. This is the bevel only, not a reconstruction of C5.
