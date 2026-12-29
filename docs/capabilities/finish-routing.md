# Native terminal edge selection across hosts

Capability. Preserve source features and existing certified operators while
selecting the geometry for a complete terminal history. This does not replace
editing an authenticated native operand by replaying a B-rep.

## Pre-change audit

Reviewed history from 17 November through 33484249a for the kernel edge
modules, floor edits, SolidCraft adapter and IGA solver (267 commits touching
these paths, including integration and unrelated adapter changes). Checked
call sites and exercised the export used by the SolidCraft plugin and the
separate experimental layer operator on the 37 public histories. The
comparisons use timeline exports and independent SolidCraft STEP output.

| Prior capability | Evidence in history | What must be preserved |
|---|---|---|
| Placed sketch edits, through apertures, blind cap edits, repeated or unequal treatments | a7b40e91b, 6293adcd7, 0b0550d95, 90faafed8 | Existing operand and signed identities. Keep the specific request APIs and native ribbon operations. |
| Crossed spline tools and terminal treatment on their common body | d5871c563, f79dda67d, 14706c48f | Keep the fitted field, exact crossing and synchronized tool constructors. A pair of plane names cannot describe this request. |
| Compact strips, continued floors, corner and boss transitions | 65ea18df8, 7cc0c1beb, c31e9366d, fc21a402f | Avoid discarding exact compact parents and the edge selections on their analysis copy. |
| Trihedral bevel with a separate cap | 9b9f552b2, a24dd5502 | An explicitly requested cap is an additional material cut. Keep it separate from three meeting bands. |
| Rolling contact, curved supports, complete ends, adjacent parents and subsequent edits | afd6b1908 through 0d0925071 | Keep certified support trims, deviation checks, variable laws, and explicit continuation on the verified original. |
| Straight stock edges and vertical rounds before the floor | 0188c1e9a | Preserve named history, both incident faces and the witness. |
| Shared layers on an analysis copy | 10ced839f through 33484249a | Use incidence, common profiles and certified oriented traces. Added cells must never become persistent CAD features. |

At 33484249a the original strict placed export returned 13 candidates. For
12, OCCT found one valid solid and zero volume in each directed cut. All
12 also passed the layer route. On the thirteenth, three equal chamfers,
the old route cut **additional material**. For a common setback d, the
extra cap removes the tetrahedron of volume d³/12 between the diagonal
plane and the intersection of the three band planes. At d = 2 mm, OCCT
measured 39725.3333333333 versus 39726 mm³ and 2/3 mm³ in the host-only
cut. A successful old build is not sufficient evidence for preservation.
The experimental layer route refused this selection and two mixed-turn
endings. It accepted 34 histories in total.

A separate cost check matters for compatibility. The sharp history with
vertical corners followed by a floor round produced 28 compact parents
and 45 layer parents. For a cylindrical boss the counts were 24 and 140.
Do not infer the best calculation from parent count alone. Preserve the
established low-cost representation where its selection and shape agree.
