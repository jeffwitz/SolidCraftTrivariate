# Claim: Code_Aster benchmark preflight blocked

**Date:** 2027-01-01
**Scope:** Add the six `tests/fixtures/rounded_planar_layered_body` cases to
`benchmarks/fem-reference-parts`, preserving all existing benchmark parts.

## Preflight

Checked from the repository worktree before any numerical run:

```text
command -v as_run       -> not found
command -v code_aster   -> not found
command -v micromamba   -> not found
command -v conda        -> not found
```

The configured Code_Aster profile and Python distribution checks returned no
matches:

```text
find /opt /usr/local /home/jeff -maxdepth 7 -type f \
  -path '*/share/aster/profile.sh' -print
  -> no matches

python3 importlib.metadata lookup for the exact distribution name
`code-aster` -> []
```

`df -h /` reported 112G available. The existing benchmark instructions call
for a 100 GiB reserve and 10 GiB additional space before a build; the current
free space is only slightly above that preflight threshold.

## Disposition

No Code_Aster calculation was run, and no other solver or archived numerical
result was substituted. No benchmark protocol or result files were created.

Resume only when a local Code_Aster 18.2.1 environment is available, with its
Python prefix containing `share/aster/profile.sh`. Recheck free disk space
before starting the benchmark campaign.
