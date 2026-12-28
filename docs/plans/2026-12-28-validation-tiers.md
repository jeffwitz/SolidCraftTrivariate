# Proposed separation of merge and release checks

This is a proposal for the next validation change. The [current gates](../validation.md) still apply. The qualification of PRs 370–384 used the full T3.

## What took time

[Run 52372178162](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52372178162) started against b0b63df71 and passed on bce9af53d. Times below are observations from that run, including independent builds on different runners.

| Concurrent job | Wall time | Rust log detail |
|---|---:|---|
| Rust A | 26 min 34 s | 80 test targets and 74 examples |
| Rust B | 49 min 53 s | 162 test targets plus documentation tests |
| Generality | 26 min 54 s | Separate generated sweep |
| Python | 15 min 27 s | Independent job |

Three test binaries in Rust B took 930.56 s of test execution combined. The log gives 375.07 s for `embedded_edge_operations`, 316.12 s for `section_bridges` and 239.37 s for `s4_through_cut`. The eight newly added Rust test binaries total 164.20 s. These numbers exclude compilation. Parallel job durations cannot be added to predict elapsed time.

## First step with unchanged coverage

Use the latest successful full run to update scheduling weights. The current two-way plan uses 46cdcaef and sends all new test targets to Rust B. Try moving `embedded_edge_operations` and `section_bridges` to A. Those two account for 691.19 s on B. Verify the union, absence of duplicates, all examples, doctests and complete logs using Cargo discovery. Only another run can establish the time saved.

## Suggested rules for the next gate

| When | Proposed evidence |
|---|---|
| Development and ordinary PRs | Retain focused tests and T2. |
| T3 before merging a batch | Compare the combined tree to the actual base. Run the core checks, every new or changed target, relevant permanent regressions, affected dependency groups and one end-to-end case per changed user route. |
| T4 for a release | Reuse the full current qualification on the release revision, including all 18 suites and the two complete Rust logs. Also require the paired FieldCraft build and command tests when shipping the application. Schedule long work outside development hours. |

* For edge changes, include geometry and STEP checks, preservation of untouched neighbors, successive operations and invalid-input refusals.
* For analysis changes, include non-affine continuity, partial clamps, pressure and distributed-force balance, and saved studies through the real FieldCraft command. Check invalidation after a mesh edit.
* For a shared exact primitive, default route, persisted representation, qualification rule or unknown dependency, run the full gate before merging. A missing decision must never silently omit a test.
* Record the base, head, included and omitted groups and reasons. A selective run must have its own verdict and cannot create an exhaustive qualification tag.

Compare the proposed choices with historical failed runs and a full shadow run before enabling them. A missed regression blocks adoption. The owner must approve a change to the validation contract.
