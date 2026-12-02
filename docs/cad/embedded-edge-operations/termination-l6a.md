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
| W+F+R source partition | Pending | Parent/span/control inventory and exact boundary maps |
| Chamfer candidate and lower coupling | Pending | Exact interfaces, coverage and below-floor material proof |
| Circular fillet candidate and lower coupling | Pending | Exact interfaces, coverage and analytic volume oracle |
| Remote checkpoint for Q12 review | Pending | Branch SHA and one-command reproduction |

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
