# Polygon support replay inputs

Capability: regression checks for the existing support study. A face
ordinal identifies a side **in one fingerprinted model**. A new legal
partition of the same recipe does not have the same ordinal space.
Run `make check-inherited-corpus` (also part of `make check-full`). Use a
checkout containing the study commit below and Python 3.12. Missing Git
objects are a hard failure, not a reason to reuse a previous census.

1. `scripts/check_support_rebuild.py` runs the census with the current
   release CLI on **all 68 recipes**, under `build/support-rebuild`.
   `rebuild.json` pins the role index and pair summary for integration
   base `12040f932fffab9200ad0246e3835c7090f536e8` (3,611 polygon
   interfaces). To independently verify the pins, run the census,
   transverse transitions and role index on that base, followed by the
   coefficient replay and summary in `check_pair_parent_polygons.py`
   with the base CLI and 3,611 interfaces. Compare SHA-256 of the resulting
   role index and formatted pair summary. Do not refresh the pins from a
   failing candidate as part of qualification.
2. The historical control uses `git archive` to extract `src`, `Cargo.toml`
   and `Cargo.lock` at `9942367ef0a0d3f926bdc11a195a12ea4eb7804a` into
   an empty, temporary build directory. This is the study's original,
   dependency-free Rust compiler. Build it offline with the lockfile and
   run all **68 recipes again**, now under `build/support-census`. Use
   this same binary for the historical native audits, field exports and
   pair reports. Both original `cmp` checks are mandatory, including the
   3,136 polygon interfaces. No historical binary is deployed or used for
   production, or to rescue a failed current build.
3. Each pass requires fresh construction, audit, exact traces, both fields,
   transitions, roles and independent coefficient replay. The recorded
   `source_revision` identifies the census harness. `compiler.json` in
   each directory identifies the corresponding compiler revision and CLI
   digest (also in the census). Fail on a different recipe set, CLI hash
   mismatch, missing model, incomplete coverage, refusal or role drift.
   The other mechanics tests continue to use the current CLI.

These regression checks are not new observations on a held-out sample.
Run `python3 -m unittest discover -s tests -p 'test_support*.py'` for
corruption, provenance and coverage controls.
