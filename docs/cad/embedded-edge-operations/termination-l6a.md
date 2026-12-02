# L6a pocket-floor termination: exploratory checkpoint

Kind: Capability development record; the candidate layout is not approved for
the public operator.
Worktree base: `c95d74d14050c5906b950b5f3009fde872c738b8` (`origin/main`,
2026-12-02).
Review gate: owner decision Q12, after the complete Jalon A witness is
available.

## Scope

Jalon A constructs a local W+F+R neighborhood for a straight orthogonal
concave edge, then couples its lower support so a fillet or chamfer ends at the
actual planar pocket floor. The persistent NURBS parent identities and count
must remain fixed through treatment; extracted Bezier cells are temporary.
The material below the floor, external interfaces and unrelated parents must
remain physically unchanged. The public `treat_edges` route and SolidCraft
plugin are explicitly out of scope until Q12 approves the concrete witness.

The current public path's baseline refusal is
`InteractionWithFeature`: editing the upper folded parent changes its lower
floor trace without changing the support beneath it. The exact diagnostic is
in `tests/references/embedded_multilayer_operations.rs`.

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
| Circular fillet W+F+R candidate and lower coupling | Pending | Exact interfaces, coverage and analytic volume oracle |
| Remote checkpoint for Q12 review | Pending publication | Candidate `54f33991426cff8905fafc8b0a4f5b7e54da8553` on `luna/native-pocket-termination` |

## Baseline refusal reproduction

The focused regression is
`multilayer_operations::one_rectangle_pocket_floor_refusal_is_atomic`. It
builds the named rectangular blind pocket, prepares its persistent NURBS body,
selects one concave pocket edge, constructs the local folded-parent edit and
checks the exact incident interfaces. At least one changed trace is on the
actual floor (`z = floor`); any other incident interface must remain exact.
The public operation refuses with `InteractionWithFeature`, and the serialized
operand is byte-identical before and after the refusal.

Reproduce only this case with:

```sh
cargo test --release --locked --offline --test embedded_edge_operations \
  multilayer_operations::one_rectangle_pocket_floor_refusal_is_atomic \
  -- --exact --nocapture
```

Result on the worktree base: **1 passed in 2.97 s** after incremental
compilation (4.23 s). The 12-pocket test was initially launched but stopped
after it exceeded 60 s; no full corpus result is claimed. An earlier command
with an unqualified `--exact` selector matched zero tests and is not counted as
validation.

No Q12 candidate is accepted by this report. No public operator or plugin
behavior is enabled by this work package.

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

Run the witness with:

```sh
cargo test --release --locked --offline --test embedded_edge_terminations -- --exact witness::chamfered_wfr_parent_stays_conforming_and_preserves_lower_domain --nocapture
```

Run the two focused tests (chamfer witness plus exact conic profile split) with:

```sh
cargo test --release --locked --offline --test embedded_edge_terminations -- --nocapture
```

Result: **2 passed in 0.60 s** after incremental compilation. The exact conic
profile split is a profile-level check only. The full fillet parent, independent
fillet volume oracle, closed-pocket preparation, public operator, plugin wiring
and Q12 decision remain open.
