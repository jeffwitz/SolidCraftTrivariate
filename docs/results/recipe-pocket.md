# J2b — blind planar bottom from a sketch opening

**Pass on the frozen class, not the whole S3 catalogue.** [Protocol](recipe-pocket-protocol.md)
`11ccbf1f` · [construction](../../src/analysis_pocket.rs) `14af5d3a` ·
[oracle](../../scripts/experiments/recipe_hex/pocket.py) `317c67af` ·
[proof and scope](../capabilities/analysis-pocket.md) · [all readbacks](recipe-pocket/checks.json).
No native edit, tuned threshold or mechanics claim. The spline test
**changes the first opening to a blind pocket**; this is not the second
cut of C5 or the complete target part.

![Above and below the floor; markers show the projections of extraordinary vertical edges](recipe-pocket/bottoms.png)

## What changed relative to the through sweep

A disk cannot have an odd number of quad sides on its perimeter. The
nine-sector mesh returned by J1 for the spline therefore cannot be capped
as is. The pocket asks for even cardinality before constructing the ring.
It does not split a single shared edge after the fact. The two examples
use 8 and 12 sectors, four axial intervals, a collar and 4 or 6 core quads
in each of the two lower intervals. All 14 cases selected the first
pairing and inset 1/2. Neither alternate pairing nor either alternate inset
was required in this cohort; do not infer that they would rescue a refusal.

| Input | Hexes | Paired / exterior faces | Floor area (mm²) | Material volume (mm³) | Certified κ₂ upper¹ | Sampled max κ₂ | Sampled min scaled det |
|---|---:|---:|---:|---:|---:|---:|---:|
| [C3 circular](recipe-pocket/circle.jsonl) | 88 | 212 / 104 | 50.265482 | 4406.938070 | 13.177 | 7.236 | 0.6757 |
| [Blind spline variant](recipe-pocket/spline.jsonl) | 132 | 318 / 156 | 299.053000 | 185723.674994 | 39.301 | 16.967 | 0.3428 |
| 12 held-out ellipses | 76–100 | 172–252 / 96–112 | see readbacks | see readbacks | 20.406 | 7.983 | 0.4867 |

¹ Rounded up from the largest exact squared-bound square root. The final
row gives ranges or worst observations. Every closed map passed κ₂ ≤ 50,
positive determinant and weights, with one proof leaf per element. The
5³ samples are diagnostic, not used to certify. The control nets are
(2,4,2) on the annulus and collar and (4,4,2) over a **bilinear physical
core** with nonconstant gauge where needed. These are not polynomial Q2
exports. The outer wall is not approximated by those bilinear patches.

The circular case has eight interior edge segments of valence three.
The spline has twelve of valence three on inset corners and two of valence
six on the centre line below the floor. No collapse is involved. See
`extraordinary` in the [readbacks](recipe-pocket/checks.json) for exact
endpoints of each segment. Credit only C⁰ across the new vertical joins.
The inherited annular ring keeps [J1's trace guarantees](recipe-annulus.md).
No proof of physical C¹ or basis admissibility follows from valence.

## Checks against the original domains

The oracle canonicalizes tensor faces under all eight square symmetries,
requires exact equality including gauge and opposite induced orientation,
checks all exposed sides and the complete perimeter of the actual floor,
and obtains wall and exterior interval identities from the J1 checker.
The circle floor is `16π` and the volume `4608 − 64π`. For the blind spline,
Green's formula on the quantized cubics gives area `783949497 / 2621440`
and volume `97372694115 / 524288`. Order-12 tensor integration across both
cohorts differs from the independent references by at most 3.40e−16 for
area and 1.27e−15 for volume (relative, numerical veto 1e−9). The proof
of coverage instead uses positive local degrees and the simple outer
loop of the assembled disk. A small global volume discrepancy would not
suffice to establish that the bottom was present.

All original, transformed and repeated runs passed; through, off-layer
and extra-operation cases were refused without output. Fifty generated
circular pockets and transformed copies passed, with separate Rust budget
and malformed-floor checks. J1 was rerun on the refactored builder: its
tracked through readbacks were byte-identical. An unaligned depth, a bottom
fillet, a second cut and protected internal regions are not admitted here.
The top opening treatment and stock round are still separate J2 gates.

A separate post-freeze [veto test](../../scripts/experiments/recipe_hex/pocket_vetoes.py)
perturbs one homogeneous face coefficient by 10⁻¹⁵, restores it, and removes
a collar cell on each archived mesh. The face oracle rejects all four
modified copies. This is a sensitivity test, not a new acceptance gate.

## Replay

```sh
cargo build --locked --offline --release --example recipe_annulus --example recipe_rails
cargo test --locked --offline --release --test analysis_annulus --test analysis_rails
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 scripts/experiments/recipe_hex/pocket.py
/usr/bin/python3 scripts/experiments/recipe_hex/annulus.py
/usr/bin/python3 scripts/experiments/recipe_hex/motions.py
/usr/bin/python3 scripts/experiments/recipe_hex/pocket_view.py
/usr/bin/python3 scripts/experiments/recipe_hex/pocket_vetoes.py
git diff --exit-code -- docs/results/recipe-annulus/{through,circle}.jsonl docs/results/recipe-pocket/{spline,circle}.jsonl
```

Use Python with NumPy and, only for the figure, Matplotlib. The diagnostic
`cell` groups are J1 inner and outer (0,1), collar (2), and core (3); the
second and third indices denote their respective sector and axial layer.
They are not a persistent body or interchange schema.

Validation on the J2b tree at `317c67af`: both targeted Rust suites (seven
tests total), `make check`, `make check-published-geometry` (255/255 old
recipes replayed), and J1 and J2b readbacks passed. Run the separate
post-freeze veto test as shown above; the gallery checks do not qualify
these offline outputs.
