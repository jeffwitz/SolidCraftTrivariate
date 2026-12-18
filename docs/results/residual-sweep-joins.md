# Which of the 90 remaining C⁰ joins can be lifted?

On the rounded two-cut history, **four** joins admit a common C¹
extraction with the original geometry unchanged. A different experiment
recovers **twelve more** by changing how the sketch approximation is
certified and fitted. These two changes work together on this case.
The [audit protocol](residual-sweep-joins-protocol.md) was frozen at
5eb0ea42. The construction trials are exploratory, including the check
on the unrounded prefix of the same history.

## Keep the denominator fixed

The [coupled net](sketch-rails.md) has 449 source pieces and 554 working
elements. We match original face indices, source pairs, working incidence
and axes, exclude closure inside one piece and use the minimum order
across fragments. A split prism can contribute two working fragments to
one original face. All rounded comparisons below use 982 original joins.
These are guaranteed orders of the scalar extraction in the chosen
parameters. They do not measure stress errors or count CAD vertices.

| Rounded construction | C⁰ | C¹ | C² | Homogeneous controls |
|---|---:|---:|---:|---:|
| Coupled net at 67a52667 | 90 | 353 | 539 | 5,683 |
| Only change the extraction | 86 | 357 | 539 | 5,658 |
| Only retry approximate rails | 78 | 365 | 539 | 5,641 |
| Both changes | **74** | **369** | **539** | **5,616** |

Every improved original join went from C⁰ to at least C¹. All previous
orders survived. The maximum number of elements in one support remained
16. The same operations without the upper round gave 65 / 95 / 254
and then 53 / 107 / 254 on 414 original joins. The fit alone recovered
eight and the extraction four. These checks cover one history and its
prefix. No claim of transfer to arbitrary operations or of a full
U-spline construction follows.

## Count the causes on the original faces

The [90-row ledger](residual-sweep-joins.csv) gives each original face,
its two parent indices, the x position or range in the archived frame
and the orders reached by each experiment. The indices are specific to
this extraction. The tests use incidence and coefficients to form groups.

| First obstruction on this geometry | Before | After both |
|---|---:|---:|
| Different exposed tangent planes at an original profile joint | 18 | 18 |
| Different exposed planes on the opposite wall at the same station | 15 | 9 |
| Different exposed planes inside a source arc, away from such stations | 6 | 0 |
| Nonparallel sweep derivatives without the exterior witness | 35 | 35 |
| Proportional first derivatives but incompatible extraction | 10 | 6 |
| Incident to a triangular prism | 6 | 6 |

The 39 exposed witnesses, 36 other nonparallel fragments, ten proportional
fragments and four sweep prism fragments in the previous audit included
only the sweep direction. Here 36 becomes 35 after grouping. Four sweep
prism fragments give two original faces. The remaining four prism faces
are in the height direction. Depth contributes no original C⁰ joins.

At each corner of a box pair the test takes the scalar triple product
of the two transverse derivatives and the common tangent along the
exposed face. Nonzero proves a tangent-plane mismatch there. A zero
alone cannot certify a smooth surface. All 16 homogeneous derivative
pairs are checked for a single positive scale before accepting a
proportional face. The script locates the exposed witness in the archived
cutting frame and compares both coordinates to the source endpoints.

The two loops each contain three cubic arcs. The end handle determinants
at the six shared positions are all nonzero in exact arithmetic. The
absolute turning angles range from 0.00139° to 0.01389°. Each station
accounts for three original faces at that source point. The data do
not tell us whether the designer intended a sharp edge or tangent handles
before quantization. Preserve those 18 joins unless the sketch supplies
a reliable smoothness contract. No angular cutoff was used.

## Four faces without a change of geometry

The geometric derivative test succeeds on ten faces. For each of their
16 trace rows let L, F, R be the left interior, shared and right interior
extraction rows. Write t for the left interval length divided by the sum
of lengths. The row constraint is

    F = (1 − t) L + t R.

It must hold for every basis column. Satisfying it only after multiplying
by the homogeneous design points is insufficient. None of the ten faces
already satisfies all the column identities.

Group candidates transitively through shared trace coefficients. Eliminate
the equations for the entire group by exact sparse row reduction, preferring
face pivots. Compose the resulting substitution on the right of the
extraction matrix everywhere, including neighbours. Earlier derivative
identities survive that multiplication. The code checks the substituted
homogeneous controls against the originals exactly, positive weights,
nonnegative extraction, unit row sums, connected supports, consistent
interval ratios around cycles and the new derivative identities.
Every changed element must have full local rank and exactly as many
active columns as Bernstein functions.

* Four faces share an obstruction in the transverse extraction rows.
  A joint elimination has rank 25. Eight elements change their basis.
  Their 64 active functions remain independent. All geometry coefficients
  are recovered exactly. The same four faces pass after the rail retry.
* Two other groups of three faces each fail. The trace has support on
  additional elements outside the two interior layers. Each elimination
  has rank 32 but leaves two neighbouring boxes with 68 active columns
  and a third with 66 for 64 rows. Local independence is lost. Keep C⁰.
  This rejects this substitution, without proving that every basis fails.

## Twelve faces within the original approximation contract

The fixed correspondence used in the first fit can overstate a curve
error by pairing points that are displaced *along* the curve. Run the
original construction first. Revisit surviving slope discrepancies on
eligible arcs with its existing C¹ proposals, preserving previously
smooth runs and protecting corners on the two taper walls. Skip the
second-derivative upgrade in this pass.

When the original enclosure fails, use a floating-point distance search
to propose new source parameters at thirds. Keep the two original end
parameters. Check monotonicity of the rational cubic correspondence and
the homogeneous Bernstein enclosure over the entire interval with the
original APPROX/2 per coordinate. If needed, bisect the proposal up to
three times and match the new shared endpoint exactly. Only the proof
intervals change during that check. Reject any unproved proposal. No
closest-point assumption participates in the proof.

Six faces are on the opposite wall of the through sweep at existing
events and six are internal to smooth source arcs. The latter are at
two stations, each crossing three pieces. The fitted volume changes
by −0.042295 mm³ on the rounded case (total about 166,929 mm³).
The round's coefficient of π is unchanged. This option changes the
fitted profile. The bound is relative to the input sketch. It gives no
bound on motion of a near-tangent intersection, curvature or stress.

## Why some seemingly better choices failed

On the rounded history, testing additional slopes at sixteenths between
the one-sided slopes left 87 C⁰. Allowing the new proof during the first
pass left 84, but six height joins fell from C² to C⁰. Dropping the
source tangent guard in an isolated negative control left 128 C⁰.
It gained 20 sweep joins and lost 58 height joins. Combining the relaxed
guard with the expanded proof and slope search still left 102 C⁰.
None of these trials is selected. Compare original orders face by face
after the global layout choice.

## The next geometric question

On all 35 other nonparallel faces the entire face has constant x.
One positive rescaling matches all 16 x differences and the weight
differences. The remaining mismatch in the homogeneous derivative
layers is confined to y or z. On 28 original faces this occurs at the
four projected ends of the openings (6, 8, 6 and 8 faces in increasing
x). The other seven occur at three lateral sketch junctions.

This suggests trying a tangential correction to the parameter transition
at the four ends before introducing extra splits. A correction would
need a compatible trace and a positive map, including at the tip, with
no displacement of the exterior and no loss on neighbouring joins.
Matching the normal component alone does not establish such a transition.
The six prism cases need a separate simplex-to-box or simplex-to-simplex
construction.

## Reproduce

The replay at a8633f8e passed for the rounded and plain histories.
The two rounded probe dumps reproduced the initial results byte for
byte. The script runs separately from the native test suite.

From the repository root, give the script a fresh directory. It applies
a diagnostic patch only to an isolated export of 67a52667. It needs Git,
patch, unzip, Rust with the locked crates cached, and Python 3.10+.

    bash scripts/experiments/residual_sweep/replay.sh "$HOME/solidcraft-artifacts/rail-review-01"

The [probe](../../scripts/experiments/residual_sweep/probe.rs) writes
rational controls and extraction rows. The [independent audit](../../scripts/experiments/residual_sweep/audit.py)
produces one CSV row per original face, including the order after the
accepted substitutions. The modes all and retry use the rounded history.
Plain and retryplain use its prefix. For the rejected alternatives, the
temporary diagnose executable accepts the archived cross.json with
GRID=1, PROJECT=1, INTENT=1 or all three in its environment, respectively.
The INTENT override deliberately breaks corner protection and belongs
only to that negative control. No production code, persisted geometry,
plug-in or mechanical field changes here.
