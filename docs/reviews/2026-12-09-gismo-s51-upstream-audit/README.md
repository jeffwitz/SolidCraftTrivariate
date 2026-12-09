# S5.1 upstream license and build audit

**Audit revision:** `83a40cdeaab2f023a651f93eba3683e2d037434d`
**Purpose:** inspect the optional G+Smo/gsElasticity build and its distribution
boundary. This is a technical inventory, not a legal opinion.

## Decision

Continue using the adapter as a local, optional development/preflight tool.
Keep the upstream checkouts and all generated binaries/libraries outside the
repository and release artifacts. Do not distribute the `libgismo.so` or the
reader/preflight executables until the license coverage of the pinned
gsElasticity translation units has been clarified.

G+Smo's pinned root license is MPL-2.0. The separate gsElasticity checkout
has no root license file at its pinned revision. Its API headers contain MPL
notices, but the compiled explicit-instantiation sources do not contain a
license notice. Its README calls the project a G+Smo submodule; that context
does not resolve the missing file-level information for this audit. Get
written upstream clarification before packaging a binary containing that
module.

## Exact source revisions

| Source | Exact revision | Evidence |
|---|---|---|
| G+Smo | `0cf223f37f1ccb367dd7253937cee01c22ef881e` (`v26.09.0`) | The signed release tag identifies this commit ([release](https://github.com/gismo/gismo/releases/tag/v26.09.0)). |
| gsElasticity | `48967e96d7c38ec84df62f6cedae275c11a75570` | Merge `#47`, “API compatibility for gismo v26.09” ([pinned commit](https://github.com/gismo/gsElasticity/commit/48967e96d7c38ec84df62f6cedae275c11a75570)). |
| G+Smo Eigen source subtree | tree `36efb24099a8e7637a3ba4117ae1e178160e830e` | `external/gsEigen`; `Macros.h` identifies Eigen 3.4.0 and carries an MPL-2.0 notice ([pinned file](https://github.com/gismo/gismo/blob/0cf223f37f1ccb367dd7253937cee01c22ef881e/external/gsEigen/src/Core/util/Macros.h)). |

`gsElasticity` is pinned independently by the build script. G+Smo's
`submodules.txt` has a commented legacy gsElasticity hash (`a94347d...`), not
the active pin used here. The script fetches and verifies `48967e...` directly
after cloning the optional repository.

## License and notice evidence

* The G+Smo source tree at `0cf223f...` contains `LICENSE.txt` with the full
  Mozilla Public License 2.0 text and `COPYRIGHT.txt` naming the G+Smo authors
  and contributors. The repository README describes G+Smo as distributed
  under MPL-2.0 ([pinned license](https://github.com/gismo/gismo/blob/0cf223f37f1ccb367dd7253937cee01c22ef881e/LICENSE.txt),
  [pinned copyright](https://github.com/gismo/gismo/blob/0cf223f37f1ccb367dd7253937cee01c22ef881e/COPYRIGHT.txt)).
* The pinned gsElasticity tree has no file named `LICENSE`, `COPYING`,
  `NOTICE`, or `COPYRIGHT` at any path. Its README says it is a G+Smo submodule
  and an independent Git repository ([pinned README](https://github.com/gismo/gsElasticity/blob/48967e96d7c38ec84df62f6cedae275c11a75570/README.md)).
* `src/gsElasticityAssembler.h` and `src/gsLinearMaterial.h`, used directly by
  the preflight driver, have MPL-2.0 notices and state that they are part of
  G+Smo ([assembler header](https://github.com/gismo/gsElasticity/blob/48967e96d7c38ec84df62f6cedae275c11a75570/src/gsElasticityAssembler.h)).
* A scan of 80 C++ source/header files under `gsElasticity/src` found an MPL
  notice in 61 files. The generated G+Smo `gsElasticity` object target
  compiles 19 `.cpp` explicit-instantiation units; none has an MPL or other
  license notice anywhere in that source file. Examples include
  `gsElasticityAssembler_.cpp`, which includes the noticed template header.
  This scan describes file contents, not a conclusion that those object files
  are unlicensed or excluded from the broader G+Smo license.
* The MPL-2.0 text says executable-form distribution of covered software
  requires source form to be made available, preserving notices and the
  recipient's rights ([MPL-2.0 §§3.1–3.4](https://www.mozilla.org/en-US/MPL/2.0/)).
  The classification of every gsElasticity file in this separately hosted
  repository remains unresolved here.

The upstream metadata and file-level evidence can be checked in the pinned
clones with:

```sh
git -C /tmp/gismo-s51-pinned rev-parse HEAD
git -C /tmp/gismo-s51-pinned/optional/gsElasticity rev-parse HEAD
git -C /tmp/gismo-s51-pinned/optional/gsElasticity ls-tree -r --name-only HEAD \
  | grep -Ei '(^|/)(license|copying|notice|copyright)(\.|$)'
```

The final command returns no paths for the pinned gsElasticity tree. The 19
compiled translation units are enumerated by
`/tmp/gismo-s51-pinned/build/optional/gsElasticity/CMakeFiles/gsElasticity.dir/build.make`.

## What this checkout builds, and what it distributes

The current repository change contains only the SolidCraft-authored reader,
preflight driver, build script and documentation. `tools/gismo/CMakeLists.txt`
has no install/package rule for those executables, and the script creates no
archive or release artifact.

At the pinned G+Smo revision, `optional/gsElasticity/CMakeLists.txt` defines
`gsElasticity` as an object library and adds those objects to G+Smo's module
list. The generated build target contains 19 gsElasticity translation units;
the result is included in `/tmp/gismo-s51-pinned/build/lib/libgismo.so.26.9.0`.
`cmake --install` puts a copy at
`/tmp/gismo-s51-pinned/install/lib/libgismo.so.26.9.0`. `ldd` confirms the
preflight executable dynamically depends on
`/tmp/gismo-s51-pinned/install/lib/libgismo.so.26`. The install prefix also
contains G+Smo headers (including `gsEigen`); the inspected prefix contains no
license/copyright/notice files. It is a local scratch install, not a package
ready for distribution.

When given a fresh scratch root, `build_pinned.sh` clones upstream under that
root, builds and installs there, and stores the reader executables in the
worktree-keyed `reader-builds/<sha>` directory. Passing an existing G+Smo
clone as the root places `build`, `install` and `reader-builds` inside that
external checkout. Neither mode copies upstream source into the SolidCraft
Git tree, and neither mode is wired into the main plugin or its release
packaging.

## Reproducibility review

**Good controls observed:**

* Both source revisions are constants in the script and checked as full SHAs
  before configuration. `verify_pins` repeats the checks after G+Smo
  configure/build/install and after reader configure/build.
* G+Smo v26.09.0 and gsElasticity `48967e...` were the source revisions used
  in the successful build. PARDISO, OpenMP, examples and unit tests are
  explicitly disabled; MKL use was off in the observed CMake cache.
* The reader cache is keyed by the SHA-256 prefix of the absolute
  `tools/gismo` source path. This avoids reusing a CMake cache whose
  `CMAKE_HOME_DIRECTORY` points at another worktree. The older unkeyed cache
  is left untouched.

**Remaining reproducibility limits:**

* Pin validation checks `HEAD`, not a clean tracked working tree. A local
  tracked source edit at the right HEAD could affect the build. Add a tracked
  diff check before treating a build as reproducible.
* The reader cache key is path-only, not source-revision/content-based. It
  isolates different worktree paths, but reusing the same path after changing
  branches relies on normal CMake regeneration and dependency tracking. A key
  incorporating the upstream SHA and SolidCraft source revision would make
  stale cache reuse more obvious.
* The gsElasticity bootstrap clones its default branch before fetching the
  pinned object ID. The resulting checkout is verified, so it cannot silently
  substitute a different revision; initial availability still depends on the
  remote allowing that SHA fetch. A direct `git init` plus fetch of the full
  pinned object would remove the unnecessary default-branch dependency.
* The build script verifies source object IDs but does not check commit/tag
  signatures. GitHub marks the G+Smo release tag as signed, but the script
  does not verify that signature; the gsElasticity pin is checked by object
  ID only.
* Compiler, CMake, OS libraries and the complete dependency environment are
  not locked. The observed environment was GCC 13.3, CMake 3.28.3 and system
  zlib. Source-pinned reproducibility is not bit-for-bit reproducible builds.
* Using the existing source checkout itself as `work_root` places generated
  build/install files in that external clone. Prefer the documented fresh
  scratch-root layout.

## Recommended workflow

1. Keep this integration opt-in and developer/test-only. Run it from a fresh
   scratch root; preserve only the command, full SHAs and test logs as project
   evidence.
2. Do not check in or attach the cloned trees, installed `libgismo.so`, reader
   executables, or a ZIP containing them. Do not publish those binaries as CI
   artifacts while gsElasticity's file-level coverage is unresolved.
3. Before any binary distribution, obtain upstream clarification for the
   compiled gsElasticity files and confirm the applicable license and notice
   set. Then have the owner review the packaging plan. For MPL-covered code,
   retain notices and provide the corresponding source form as required by
   the MPL; include G+Smo's license/copyright and the notices for Eigen and
   other included dependencies. Do not assume dynamic linking removes these
   distribution obligations.
4. If the license scope cannot be clarified, keep the optional reader local
   and omit the external G+Smo/gsElasticity binary integration from shipped
   packages.

No upstream message was sent and no licensing permission was inferred from
the build succeeding.

## Optional build-script hardening follow-up

The optional bootstrap was hardened in the S5.1 reader worktree without
changing the geometry kernel, plugin, dependency license assessment, or package
contents:

* G+Smo is fetched from the explicit `v26.09.0` tag ref and gsElasticity from
  its full pinned object ID; both full commit SHAs are checked. The G+Smo tag
  is also checked to resolve to the pinned commit. No moving default branch is
  cloned.
* Before and after each G+Smo configure/build/install and reader
  configure/build step, the script checks both pins and rejects tracked,
  untracked, or ignored files in either upstream source tree. It never cleans
  a dirty checkout.
* Build and install paths are outside the upstream source trees. Their cache
  keys contain both full upstream SHAs, the source path, configuration and
  toolchain fingerprints. The reader cache additionally includes its source
  content hash and absolute worktree path.
* Every run writes a local JSON environment manifest with the pinned SHAs,
  Eigen tree SHA, host, toolchain versions, relevant build environment,
  CMake flags, and output paths. The optional G+Smo/gsElasticity checkout,
  install, and executables remain external and are not packaged.
* `tools/gismo/test_build_pinned.sh` creates its own temporary source checkouts,
  checks the dry-run manifest, and verifies that tracked and untracked probes
  in both repositories plus an ignored G+Smo file are refused. It removes only
  its own temporary directory.

Validation on the script-hardening revision:

```text
rtk bash -n tools/gismo/build_pinned.sh
rtk bash -n tools/gismo/test_build_pinned.sh
rtk git diff --check
rtk proxy /usr/bin/time -p ./tools/gismo/test_build_pinned.sh
Pinned build script dry-run checks passed.
real 8.49
user 3.53
sys 2.22
```

The test performed source fetches and dry-runs only; it did not reconfigure or
rebuild G+Smo, run the XML reader, or run a mechanical solve. The earlier
pinned build and geometry/mechanics preflight results remain as recorded
above, but the refactored output layout and full build were not requalified by
this script-level test. The toolchain is recorded rather than locked, so the
manifest improves auditability but does not promise bit-for-bit reproducible
binaries. Signature verification and gsElasticity license clarification also
remain open.
