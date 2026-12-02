# L6a pocket-floor termination: W/F/R witnesses and public fillet checkpoint

Kind: Capability development record; Q12 is approved for the limited W/F/R
layout. The branch now has one narrow public fillet transaction; broader
termination coverage and plugin integration are not qualified.
Worktree base: `c95d74d14050c5906b950b5f3009fde872c738b8` (`origin/main`,
2026-12-02).
Owner decision: Q12 approved on 2026-12-02 for a straight orthogonal concave
edge terminating at a planar pocket floor, using the W/F/R layout below.
Approval is limited to this W/F/R construction class. The public transaction
uses it for one rectangular blind-pocket witness; other pocket classes remain
separate gates.

## Scope

The synthetic Jalon A constructs a local W+F+R neighborhood for a straight
orthogonal concave edge. The later public branch path couples the lower support
so a fillet can end at the actual planar pocket floor. Persistent NURBS parent
identities and count remain fixed; extracted Bezier cells are temporary. The
material below the floor and external interfaces are preserved. SolidCraft
plugin integration remains out of scope for this checkpoint.

Historical baseline on `c95d74d`: editing the upper folded parent alone changed
its lower floor trace and correctly refused with `InteractionWithFeature`. The
current branch couples the corresponding support and floor traces for the
narrow class described below.

## Development and validation policy

The active tiers on this base are `make check-dev` (T0), `make check-fast`
(T1), `make check-integration` (T2, with `make check` as its compatibility
alias), and `make check-full` (T3). This work uses targeted tests for the
current witness and affected geometry only. Full generated qualification and
the 50-instance campaign are deferred to a dedicated milestone. This does not
relax any per-operation geometric proof: exact interface equality, complete
material coverage, no fold/overlap, and unchanged state on refusal remain
required.

The earlier integration report at
[`validation.md`](validation.md) is historical evidence for its own tree and
commands; its results are not silently attributed to this base.

## Jalon A log

| Item | Status | Evidence |
|---|---|---|
| Isolated branch from the current `origin/main` | Done | `luna/native-pocket-termination`, base SHA above |
| Reproduce the uncoupled floor refusal once | Done | One named rectangular-pocket test; one or more exact floor-trace mismatches and atomic `InteractionWithFeature` refusal |
| W+F+R source partition | Done (synthetic local witness) | Four persistent parents, four section spans on W/F, 2x2 spans on R, exact maps |
| Chamfer candidate and lower coupling | Done (synthetic local witness) | Exact interfaces, cross-parent disjointness proof, fixed external traces, stored-volume oracle |
| Circular fillet profile split | Done (profile only) | Shared exact profile split into two rational conic spans; polynomial circle identity passes |
| Circular fillet W+F+R candidate and lower coupling | Done (synthetic local witness) | Same four parent IDs; exact interfaces and coverage proof; stored conics prove quarter-circle boundary; analytic volume oracle `(1-pi/4) r^2 h` |
| W/F/R layout decision Q12 | Approved, limited class | Owner approval on 2026-12-02; straight orthogonal concave edge ending at planar floor |
| Exact section partition proof | Done (synthetic witness) | Exact shared rails and oriented incidences; opposite Bernstein cones; fixed simple rectangular boundary; connected vertex fans; pairwise separation |
| Public fillet checkpoint | Done on isolated branch | One rectangular blind-pocket transaction; exact trace transfer, lower coverage proof, unchanged parent IDs/count, analytic volume oracle and operand replay |

## Historical baseline refusal

On base `c95d74d`, the regression built the named rectangular blind pocket,
prepared its persistent NURBS body, selected a concave pocket edge, and showed
that a fold-only edit changes an exact interface at the actual floor. The
public operation then refused atomically with `InteractionWithFeature`. This
is historical evidence for the original uncoupled implementation, not the
current expected behavior for the admitted class.

Reproduce the historical baseline case after checking out `c95d74d` with:

```sh
cargo test --release --locked --offline --test embedded_edge_operations \
  multilayer_operations::one_rectangle_pocket_floor_refusal_is_atomic \
  -- --exact --nocapture
```

Result on the worktree base: **1 passed in 2.97 s** after incremental
compilation (4.23 s). The former 12-pocket T3 workflow was not completed on
this branch. Its stale expectation that every floor treatment refuses has now
been replaced by checks for either a valid accepted transaction or an atomic
typed refusal; the updated T3 workflow has not yet been rerun. An earlier
command with an unqualified `--exact` selector matched zero tests and is not
counted as validation.

Q12 approves the W/F/R disposition only for the stated edge class. The public
fillet transaction below is limited to one simple polygonal pocket cap with no
holes; it does not qualify plugin behavior or other closed-pocket layouts.

## W+F+R chamfer witness

The focused witness is `witness::chamfered_wfr_parent_stays_conforming_and_preserves_lower_domain`
in `tests/embedded_edge_terminations.rs` (implementation split between
`tests/support/embedded_edge_termination.rs` and its `proofs.rs` helper). It
uses exact rational coordinates with `a=2`, `b=c=1`, setback `s=1/4`, lower
height one, and upper height four. It is an exploratory local model, not yet a
closed production pocket.

Persistent parents remain exactly four, with unchanged IDs:

| Parent | Section / parameter spans | Axial range | Role |
|---|---|---|---|
| `W_upper` | Four linear section spans on `u=[0,2]`, knots `[0,0,1/2,1,3/2,2,2]`; `v` joins inner and outer rails | `[0,4]` | Upper wall material; C0 source or chamfer target section |
| `W_lower` | Same four linear spans and knot vector; `v=0` is the fixed outside rail and `v=1` is the W/F crease | `[-1,0]` | Coupled lower wall support |
| `F_lower` | Two logical legs `[0,1]` and `[1,2]`, each represented by two linear spans; same knot vector | `[-1,0]` | L-shaped floor band |
| `R_lower` | Two linear spans in each of `u,v`, split at `1/2`; four rectangular Bezier spans | `[-1,0]` | Remaining square floor region |

The source shared rail is the exact path
`(2,0)->(0,0)->(0,2)`. The chamfer target is
`(2,0)->(1/4,0)->(1/8,1/8)->(0,1/4)->(0,2)`. W uses this rail in reverse
parameter order from F. The knot at `u=1` is the L corner; inserted knots at
`1/2` and `3/2` expose the two sides of the chamfer contact for construction.

The exact interface table is:

| First trace | Second trace | Parameter domain and orientation |
|---|---|---|
| `W_upper` lower cap | `W_lower` upper cap | Full, direct |
| `W_lower` `v=1` | `F_lower` `v=1` | Full; reverse first tangent parameter |
| `F_lower` `v=0`, `u in [0,1]` | `R_lower` `v=1` (`y=c`) | Full side; direct tangent parameter |
| `F_lower` `v=0`, `u in [1,2]` | `R_lower` `u=1` (`x=c`) | Full side; reverse first tangent parameter |

The two `F/R` maps cover their complete sides and meet only at the shared
corner. Exact interface comparison checks their rational control traces.
During the lower blend, every ruled W/F quadrilateral has positive orientation:
the turn determinant is quadratic in blend parameter `t`, and all three
Bernstein coefficients are positive. Exact separating-axis certificates for
the corresponding quadratic orientation polynomials prove every non-adjacent
pair of spans disjoint across the whole blend, including pairs in different
parents and all four R spans. Declared adjacent pairs have the identical
shared trace with the orientation above. This establishes the section
partition; `NurbsBody::validate_structure` separately checks exact interface
conformity and face coverage but is not used as the sole non-overlap proof.

The outside W rail, the two open ends of W/F, the outside sides of R, and the
lower caps are exact homogeneous boundary nets unchanged by the blend. The R
parent itself is byte-for-byte identical. The rational Simpson oracle is
applied to each extracted degree-(1,1,1) stored Bezier span, using that span's
own local derivatives (so knot endpoints do not use the neighboring span's
one-sided derivative). Its tensor Simpson rule is exact for these trilinear
maps. It reports source lower volumes `W=5`, `F=3`, `R=1`; candidate volumes
`W=321/64`, `F=191/64`, `R=1`. Thus W/F transfer `+1/64` and `-1/64`, with the
union exactly 9 before and after. The W/F section areas change by `+1/32` and
`-1/32` at `z=0`; linear interpolation through height one integrates to half
those areas. The upper chamfer adds exactly `s^2/2 * 4 = 1/8`, independently
recomputed from the stored map.

## Circular fillet W+F+R witness

The synthetic fillet uses the same four persistent parent IDs and the same
section domains, but degree two in `u`. Its knot vector is
`[0,0,0,1/2,1/2,1,1,3/2,3/2,2,2,2]`: four temporary quadratic Bezier spans
share the contacts at `1/2`, `1`, and `3/2`. The source corner remains a C0
polyline with collinear rational controls and the target has a split rational
quarter-circle arc on the same spans. `W_lower` and `F_lower` blend between
these sections through `z=[-1,0]`; `W_upper` is a prism on the target section
through `z=[0,4]`; `R_lower` is unchanged.

The source and candidate bodies each validate with the same four IDs. Every
stored Bezier span passes the spatial orientation certificate before the
section coverage proof runs. Interface comparison proves W/F and both partial
F/R traces exactly. Each adjacent pair is checked for exact shared controls,
oppositely oriented incidence, and opposite Bernstein-certified tangent cones
over the complete blend; straight shared rails additionally have control hulls
in opposite half-planes. Non-adjacent pairs are separated or accepted only as
an exact vertex contact belonging to the incidence graph. Interior vertex fans
form one cycle, boundary fans one path, and the exterior is one fixed simple
rectangle with exact perimeter coverage. Together with positive orientation
on every span, these assertions establish degree-one coverage for this
specific W/F/R disk. Fixed external traces therefore preserve the material
under the floor. No persistent subdivision is created.

The volume oracle reads the actual `W_upper` integer controls back from each
parent. It checks that both are prisms, that the inner rail and the two
unmodified outer spans are identical, that the source corner spans lie on the
two coordinate axes, and that the stored target's two spans satisfy the
quarter-circle equation as an exact polynomial identity. Bernstein
coefficients of `X'W-XW'` and `Y'W-YW'` prove monotonicity on each arc half, so
the identity cannot describe a different loop: the stored boundary is the
full quarter circle. The source axes and target arc enclose exactly
`r^2 - pi*r^2/4`; multiplying by the stored prism height gives the actual
volume change. A Machin-series alternating rational interval bounds `pi`; for
this witness the volume interval width is asserted below `10^-18 mm^3`.
This is a geometry-level synthetic witness, not yet a treatment of a closed
pocket or a public operator.

Run the witness with:

```sh
cargo test --release --locked --offline --test embedded_edge_terminations -- --exact witness::chamfered_wfr_parent_stays_conforming_and_preserves_lower_domain --nocapture
```

Run the focused tests (chamfer witness, exact profile split, complete
synthetic fillet W+F+R witness and partition-proof regressions) with:

```sh
cargo test --release --locked --offline --test embedded_edge_terminations -- --nocapture
```

Result on the corrected branch: **8 passed**. The complete synthetic fillet
witness oracle reads stored upper-parent controls, proves the changed boundary
is precisely the quarter-circle arc (circle identity and Bernstein
monotonicity), verifies other section boundaries are unchanged, then compares
the analytic volume interval `(1-pi/4) r^2 h` using a Machin-series rational
bound for pi; the interval width is asserted below `10^-18 mm^3`. This remains
a synthetic local witness; the public transaction below is a separate real-
pocket path. Plugin integration and broader pocket classes remain open. Q12 is
approved only for the limited W/F/R layout and edge class described above.

## Real-pocket support-basis preparation

On the isolated `luna/native-pocket-termination` branch, preparation of the
single named rectangular blind pocket performs exact tangent degree elevation
on the two support parents and their pocket-floor parent when one unique cap
side of a pocket-wall fold is joined to those supports and to the matching
`pocket_floor` operation lineage. It also inserts the exact contact knots
`1/2` and `3/2` in the support parents, mapped from the fold-cap interfaces.
The fold parent remains degree one so the existing canonical fold editor still
accepts it. Selection is based on edge lineage and exact interface incidence;
the floor-side cap is the unique cap linked through both supports to the
corresponding floor lineage.

Each knot is propagated through the support's unique partial interface to the
floor only when it lies strictly inside the support-side interface domain;
endpoints and out-of-domain values are not extrapolated. On the focused pocket
the contact `1/2` maps through the partial floor interval `[3/4,1]` to `7/8`.
Unit tests cover the in-domain, endpoint and out-of-domain cases and round-trip
both parameter directions under all eight swap/flip orientations with
non-unit domains. The focused preparation test confirms the mapped `7/8` knot
is stored on the floor parent, parent IDs/count, boundary regions and edge
lineage are unchanged, the extracted rational maps and interfaces validate
exactly, and `audit_operand` replays to the same prepared body. The historical
uncoupled refusal was observed before the coupled public path was added.

The basis pass enriches geometric degrees of freedom without changing the map.
The public termination path uses the prepared state and transfers its edited
trace to the adjacent support and floor parents.

## Real-pocket W/F/R trace transfer and coverage proof

The public transaction test
`one_rectangle_pocket_floor_termination_runs_through_public_transaction`
constructs the candidate from the prepared rectangular-pocket operand. It
stores the exact degree-elevated edited fold parent as the source of copied
support traces, then transfers those traces across the two support interfaces
and two partial support-to-floor interfaces. The parent ID set and count
remain unchanged; structure and oriented interfaces compare exactly.

The cap oracle extracts the entire lower horizontal section at the actual floor,
cancels internal coedges, and compares the remaining oriented segment chain by
exact rational line overlay. It proves a single simple positive boundary cycle
and identical source/candidate cap boundary. Lower external regions and
cross-subcomplex interfaces are compared source-to-candidate, excluding only
links whose two full regions are exactly planar at the floor; those belong to
the cap-chain comparison. The NURBS interface coorientation check is run
explicitly on both bodies.

The visible `pocket_floor` lineage still names the complete upper face of the
same floor parent (axis 2, upper side, full parameter domain). The candidate
face is exactly planar at the floor, and its extracted terminal boundary
contains a curved co-edge projectively identical, up to orientation, to a
curved co-edge on the edited fold's lower terminal face. The runtime path
establishes planarity and exact trace transfer from lineage and interface data,
without recognizing this fixture or requiring a circular edge.

For this polygonal, hole-free witness only, a test-side local cell-complex audit
uses the parents in `lower_parent_ids` and their extracted Bezier spans. Exact
face incidence after the prepared knot insertions gives the local cell complex.
Its internal edge links are connected cycles or boundary intervals; vertex
links are connected spheres or disks; boundary faces form one orientable
connected shell with Euler characteristic 2; and the 3-complex has Euler
characteristic 1. Both source and candidate spans have positive interior
orientation. With the exact opposing interface maps, unchanged non-cap outer
faces, and equal simple positive cap boundary, the degree argument gives the
same degree-one coverage for this local domain. The proof does not qualify
curved pockets, pockets with holes, or other junctions.

The runtime resolves semantic floor lineage and exact two-support incidence,
temporarily elevates the source trace to the target tangent degree, performs
exact partial-domain transfer, checks all interfaces incident to the modified
parents and the whole-body cap boundary, and certifies local lower coverage.
Successful operation reports identify boundary singular strata with the exact
extracted Bezier span domain and vanishing order. Clearance checks exclude the
coupled support/floor hulls only after this lower-coverage proof passes; each
disjoint transaction uses its own affected-parent set.

Reproduce the first public fillet with:

```sh
cargo test --release --locked --offline --test embedded_edge_operations \
  one_rectangle_pocket_floor_termination_runs_through_public_transaction -- --nocapture
```

Checkpoint validation on this branch: the public transaction passes **1/1**
(82.67 s). The fillet retains the prepared parent ID set and count, preserves
exact interface conformity and orientation, reproduces the visible exact
floor co-edge, passes the independent volume oracle, and replays exactly from
the operand history. One run report counted 11 persistent knot insertions; the
test asserts a positive count, not the exact value. The report also records the
order-one stratum on the floor parent with its span interval.
This checkpoint admits only the one simple polygonal cap case without holes;
replacement, radius changes, a disjoint exterior operation, and other cap
topologies remain to be tested before widening the class.
