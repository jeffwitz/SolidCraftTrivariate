# Blocker: admission of the historical oblique blind pocket experiment

**Resolved by [owner approval of option 1](../decisions/2026-12-22-ordered-oblique-pockets.md).**
The evidence and alternatives below describe the tree through `4d10de7f`.
The [new contract](../capabilities/oblique-pockets.md) replaces this gate;
it does not rescore the historical control or change the two study selectors.

**Capability · 2026-12-22 · historical decision request.** No new constructor,
new accepted recipe or relaxation of the refusal is proposed in this change.

## Evidence and obstruction

The [inventory](../reviews/2026-12-22-construction-routes/README.md)
found a byte dependency on a test recipe in `src/oblique_pockets_json.rs`.
The comparison is structural equality of the entire parsed recipe. Only
then does `build_oblique_blind_pockets()` run. Neither that public Rust
entry nor its material audit accepts dimensions. Deleting the comparison
alone would label an unchanged volume with mutually incompatible recipes.
Moving the constants to Rust, matching a digest, or renaming the fixture
would preserve the generality defect.

The existing [interchange test](../../tests/oblique_pockets.rs) changes
only the first depth from 7 to 8 and requires a refusal. This is not a
stock exit: at depth 8 the bottom is still 2 mm above the base and even
the highest profile ordinate is at most 2.032 + 2 + 8/5 < 10. The other
cutter has already ended at depth 5. This is not itself a proof of a new
partition. It rules out justifying this refusal by an exterior collision.
Accepting other depths under a plausible geometric predicate would change
that contract. Requiring exactly 7 is not a geometric predicate.

The storage refactor touches only the common scale and narrowing. The gate,
argument-free construction, historical test and experimental limitations
remain in force. This route is **not** a qualified general capability.

## Decision requested

1. **Recommended:** authorize replacing that admission contract and the
   parameter-free construction API with input-driven stock, ordered profiles,
   affine translations, depth events and exact intersection ordering. Keep
   the old refusal as a historical control, introduce a prospective changed
   depth check with independent material and lineage oracles, and refuse
   genuine unsupported topology changes. No change until approved.
2. Alternatively, keep this one study outside production once U0 covers its
   users, including the plugin, replay, publications and rendering. Isolate
   the experiment in a test-only target; do not silently drop input support.

Neither choice authorizes removing the separate mechanical study selectors
in `crossed_bending` or `pocket_convergence`. Those require their own
admission and reproducibility review. Continue the unrelated shared rail
and storage work without changing any of those domains.
