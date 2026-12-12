# Cap rebuild search reception

Capability regression against 56490411 on the [existing T3 cohorts](t3.md).
These cases are now known. Run `make check-cap-history` without SEEDS.

| Case | Two replication seeds | Four further seeds |
|---|---:|---:|
| Built | 47/48 | 96/96 |
| Outer U | 24/32 | 40/64 |
| Tilted square holes | 55/64 | 110/124 |
| All edits | 401/420 | 824/864 |

All other family counts match the previous receipt. All 1225 accepted
edits had nonempty certified spans. The nine recovered outer U cases
are both radii and both chamfers on badcafe2026/gen10 and 9a7b36c8ed04/gen16,
plus F1 on ea8127b64950/gen22. Removed only these keys from the permitted
refusals. There are still 48 fold and 11 inconclusive edit refusals and
one separate initial build failure on 123456789abc/gen19. The search
does not establish that no other partition exists.

Run `cargo test --profile iter --lib alternate_corner_plans` for the
transformed layout generator and `cargo test --profile iter --test cap_plan_t2`
for history replay and certification including the single-hole U.

## Desktop smoke checks

SolidCraft control in two isolated desktop profiles, packaged design ribbon
with the standard 30 s guest limit. Full upper outline fillet R0.5 mm,
bottom clamp, top traction -1 MPa along Z, certified polynomial Q2 Rust h0.
Wall time brackets the fillet control request, including host overhead.
Single observations on a shared machine cannot establish a speedup.

| U specimen (mm) | Fillet wall s | Free DOFs | Energy N mm | Reaction Z N |
|---|---:|---:|---:|---:|
| 42 x 30 x 14, three holes | 26.085 | 1896 | 0.065615469696 | 792.451332252 |
| 42 x 30 x 6, one circular hole | 5.018 | 576 | 0.028190432160 | 856.725666137 |

The three-hole revision digest was
`d43cb2cb5cfdc0187e577553b377010680656a69fca702f87e56ff3c44dc39da`.
A section rebuild may still replace parent identities. Neither this test
nor the span sweep qualifies arbitrary reentrant junctions.
