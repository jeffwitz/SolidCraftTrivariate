# Retired GitHub topics · 2026-12-22

This tag is a recovery index, **not a software release**. [branches.tsv](branches.tsv)
contains the original 389 remote topic names and their full commit IDs before
cleanup (tab-separated, no header). It does not contain local working files.
`main` and `gh-pages` remain live branches. The main integration point was
`5217ede2ecbaddc7e5b270ec4d7012292c070e25`.

The archive commit retains the independent history tips as parents so a fetch
of this tag alone makes every listed commit reachable. No experimental tree
was merged into `main`. The existence of a snapshot does not imply review,
qualification, or approval. **Never merge this archive commit into a branch.**

## Inspect or recover a topic locally

From the SolidCraftTrivariate repository, change `topic` to an exact name
from the index. The last line is optional; it creates a new local branch,
not a GitHub branch. It cannot overwrite an existing local branch.

```sh
git fetch origin tag archive-branches-20261222
topic='capability/locality-plan'
sha=$(git show archive-branches-20261222:branches.tsv | awk -v topic="$topic" '$1==topic {print $2}')
test -n "$sha" && git show -s --format=fuller "$sha"
test -n "$sha" && git branch "recovered/$topic" "$sha"
```

The former `claude/few-patch-sections` contract tip is `d47093492e5e26374f0a60d9af7a014d6ff7cf47`.
The contract under `docs/plans/2026-12-06-embedded-cap-contract.md` remains on main.
