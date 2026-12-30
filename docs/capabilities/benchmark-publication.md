# Publication checks for benchmark archives

This check accepts a registered ZIP with the exact member names and
payloads in its pinned SHA-256 manifest. File order, compression and
timestamps may vary. Every member is read in memory. Sizes, ordinals and
names from a CAD drawing never influence the kernel. Geometry tolerances,
map regularity and analysis admission are unchanged.

Run `make check-fem-reference-parts` during integration. The check compares
the ZIP inventory under `docs/results` with the full publication registry.
The replay portion verifies all files of the drawings, observations and
[turned inputs](../results/turned-section-work/inputs.sha256). A missing or
unassigned ZIP, changed manifest, duplicate, extra, missing or changed
member fails the check. The original drawing and surface hashes are still
independently checked against the study ledger. Fifty seeded archives
exercise order independence, missing and changed members, repeated names,
unlisted data and duplicate manifests.

Run `make check-published-geometry` at publication. The remaining archives
require their individual audits. The full check still requires a replay
for every shipped STEP, model and archive. Frozen input authentication
does not rerun the physical experiment or qualify a stress value.

A previous T2 passed because the rotation study checked its drawings
independently of the publication registry. The full replay refused the
new archive. The added manifest records the fifteen original members at
`610b18a0f`. No observation was regenerated to pass this check.
