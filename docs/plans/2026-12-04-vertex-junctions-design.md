# Vertex junctions on the general path (G3 design note)

Kind: Capability (design note, G3). Base: `origin/main` at `1b1c5f9`.
Status: **awaiting owner decisions; no code.** Revised after the
[external audit](../reviews/2026-12-04-generality-audit/README.md), which
corrected the junction table of the first version (see "Corrections").
Resumption entry point: [resumption guide](2026-12-04-hard-problems-handoff.md).

## Cases

At a contour vertex V of a cap, three creases meet: the vertical edge K and
the cap edges T1 (on lateral face 1) and T2 (on lateral face 2).

- **Convex vertex**: K convex. All three treatments remove material.
- **Reentrant vertex** (inner corner of an outline, corner of a polygonal
  hole): K reentrant, T1 and T2 convex. A treatment of K adds material;
  treatments of T1, T2 remove it. Locally the material is
  `z ≤ 0, (x ≤ 0 or y ≤ 0)`.

Junctions to qualify: **TT** (T1 and T2 treated, K untreated) and **TK**
(T1 and K treated, T2 untreated). The three-edge blend stays out of scope.

## Junction geometry

Status legend: **verified** = checked by explicit algebra in this note or
the audit; **to define** = the target geometry is not specified, owner
decision needed; **open** = mathematical question not settled.

| Vertex | Pair | Intersection of the ideal treated surfaces | Status |
|---|---|---|---|
| convex | chamfer / chamfer | a line | verified |
| convex | fillet / chamfer | plane section of a circular cylinder: a conic | verified |
| convex | TT fillets, equal radius | axes meet; `(y-c)²=(x-c)²`: two planar conics in the bisector planes | verified |
| convex | TK fillets, equal radius | axes meet at `(c,c,c)`; `(x-c)²=(z-c)²`: two planar conics | verified |
| convex | fillets, unequal radii | both cylinders are tangent to the cap plane at a common point, so the intersection is singular there; the generic genus-1 argument does not apply | open: rationality, and rationality over the stored coefficient field |
| reentrant | TK fillets, equal radius | `(x-r)²+(y-r)²=r²` and `(y+r)²+(z+r)²=r²` force `y=0`: a single point `(r,0,-r)` | **to define**: no mitre curve exists; the transition between an added and a removed fillet must be specified |
| reentrant | TK with a chamfer | planes or plane/cylinder meet, but on which side of the material the junction lies depends on add/remove signs | to define |
| reentrant | TT fillets, equal radius | the extended cylinders meet in conics in the bisector planes, but only beyond the vertex, inside the material corner `x<0, y<0` | to define: whether the strips are extended past V to that mitre |

The verified rows hold for any dihedral angle with rational directions,
because two circular cylinders of equal radius with intersecting axes meet
in two planar conics. Rational directions do not imply rational unit
normals; each exact construction must also check that its contact points
and conic weights lie in the coefficient field (AGENTS.md section 4).

**Scope choice, not impossibility:** unequal-radius fillet pairs may be
refused in a first lot with a typed code (`OffsetNotCertifiable` or
`JunctionUnsupported`). That refusal must not be documented as a proven
impossibility.

## Candidate structures

Both keep q = 2 on K, T1 and T2 and keep the parent count fixed during
treatments.

### A. Regular 2×2 corner fold (recommended reference)

Existence of the prepared map is now proved (audit, section 3). With `a`,
`b` the two contour rays at V, `c` the inward axial vector, `s = +1` at a
convex and `s = -1` at a reentrant vertex, `M = s(a+b)`, `d = M + c`:

```
F(u,v,w) = u₊ a + (−u)₊ b + v₊ M + (−v)₊ c + w d,   (u,v,w) ∈ [−1,1]² × [0,h]
```

is a degree-(1,1,1) B-spline with interior knots at `u = 0` and `v = 0`,
unit weights and four spans. `det DF = s·det(a,b,c)` on every span, and an
explicit inverse exists (convex: `u = X−Y`, `v = min(X,Y) − Z`,
`w = min(X,Y,Z)` in the basis `(a,b,c)`). K, T1, T2 are interior knot lines
of the face `w = 0`; the fourth half-line is a flat seam in the cap.
`docs/reviews/2026-12-04-generality-audit/verify_corner_map.py` checks the
identities exactly on rational frames.

Still to prove before code:

1. fitting this map to the prepared neighbourhood (the vertical fold column
   below, the T1 and T2 chains, the residual cells);
2. explicit control updates after a treatment of K alone and of T1 alone,
   then two chamfers, then convex equal-radius TT;
3. the certificate after each edit (strict span Jacobian expected, not yet
   shown).

### B. Collapsed corner (mitre, owner preference)

The folds end on a mitre with coincident controls at V (singular point or
segment). Validity uses the D4 route: positive interior orientation by
exact Bernstein sign, declared singular strata, exact interfaces, coverage.
No face is entirely singular. B stays a candidate for a junction geometry
where A does not fit.

| Criterion | A | B |
|---|---|---|
| Prepared map | explicit, proved regular | not written |
| Singular set | empty | point or segment at V, declared |
| Certificate | strict span Jacobian (after edits: to prove) | orientation sign + strata + coverage |
| Parents | none added at V | up to one per vertex |

## Shared parent: coupled reconstruction

A parent shared by several folds is a unit of reconstruction, not just a
removed refusal at `src/embedded_edge_edit/mod.rs:301`. For a change to any
edge of a dependency component (edges ↔ parents):

1. collect the active operations of the component;
2. rebuild the shared parents from the same prepared reference;
3. keep the unreplaced operations and their parameters;
4. compute material and operation overlaps together;
5. check external traces, coverage and replay;
6. publish atomically.

Parent count and identities stay fixed.

## Acceptance criterion (from the mission)

The complete top contour of a rectangular box treated through the general
path gives the same volume as PR #30–#32, with no entirely singular face;
the same operation passes on a polygonal contour of the G1 corpus. A volume
match alone does not define the junction geometry; the target surface of
each row of the table must be specified first.

## Decisions requested from the owner

1. A as the reference structure (recommended), B kept for specific junctions.
2. Target geometry for the "to define" rows: reentrant TK (added meets
   removed fillet) and reentrant TT (strips extended past V or not).
3. Unequal radii: refused in the first lot as a scope choice, or studied.
4. Approve coupled reconstruction of shared parents (changes the admitted
   vertical-edge transaction, which today edits only its own fold).

## Corrections relative to the first version (`bad7788`)

- The TK row claimed conic junctions for every vertex; it is false at
  reentrant vertices (single point).
- Unequal radii were declared "generically genus 1, not rational"; the
  intersection is singular, so this conclusion was unfounded.
- Structure A was a hypothesis; its prepared map is now explicit and proved.
