# Review of the 90 module candidates

Scope is the list provided after the main integration. Keep the candidate
set independent of generated builds. [The inventory](2026-12-28-module-review.csv)
records 47,384 supplied lines and 47,368 lines counted under the corresponding
top-level Rust modules. The latter counts each module file and its source
directory once. Neither number is a deletion allowance.

## Checks

* With all 90 module declarations disabled in a disposable copy, the
  library failed to compile with 19 diagnostics. The original scan missed
  imports through `super`. For example, elasticity needs analysis_space.
  Interchange needs the existing annular, ruled, coaxial, bend, orthogonal
  and axial readers.
* Restoring those direct dependencies and their conservative source
  closure kept 17 modules (4,223 lines). With the remaining 73 disabled,
  the library, the wasm32 SolidCraft adapter and the column solver library
  type-checked offline. This establishes build independence only for
  these entry points and features. No API compatibility, equivalent output,
  runtime reachability or build-time gain is inferred.
* The original CLI column is preserved as input_cli. The CLI screen starts
  at main and bin, follows visible crate, super and module paths and also
  counts possible matches in source text. Host and test columns are literal
  identifier searches of plugin, column solver, FieldCraft adapter, tests
  and examples. A token can be unrelated, as with a stress field. Inline
  unit tests, macros and external consumers require separate review.

To replay the build check, create a fresh checkout of kernel 197a2090e
and copy this CSV outside the checkout. Work only in the new checkout.
The script below disables declarations there. No source file is removed.

```sh
python3 - "$CSV" <<'PY'
import csv, pathlib, re, sys
with open(sys.argv[1]) as source:
    skip = {r['module'] for r in csv.DictReader(source)
            if r['library_dependency'] == '0'}
p = pathlib.Path('src/lib.rs')
text = p.read_text()
assert len(skip) == 73
p.write_text(re.sub(r'(?m)^(?:pub )?mod (\w+);',
                    lambda m: '' if m[1] in skip else m[0], text))
PY
cargo check --locked --offline --lib
cargo check --locked --offline --target wasm32-unknown-unknown \
    --manifest-path plugins/solidcraft-trivariate/Cargo.toml
cargo check --locked --offline --lib --manifest-path tools/column-elasticity/Cargo.toml
```

## Recommendation to the owner

Retain the 17 dependencies and the CLI, example and regression paths.
Only three candidates (1,090 lines) have no external token or CLI path
in either screen. Each has its own tests.
A separate library and binary check passed with just these three declarations disabled (cargo check --locked --offline --lib --bins).

| Module | Lines | Next decision |
|---|---:|---|
| host_design_edges | 415 | Private. Consider archiving after preserving the two edge-merging regression cases. |
| pocket_session | 456 | Public. Keep until API consumers and the three transactional state tests have a replacement. |
| travelling_bore_session | 219 | Public. Keep until the three bore motion tests and callers are accounted for. |

Create and verify an archive tag on the last complete commit before any
approved retirement. This review changes no module declaration, published
API or tag. Keep the column solver for existing sharp studies, in particular
its loaded-step policy and full-edge grading. The native shoulder treatment
covers a partial contact ending inside a face. Migrating old settings requires
an equivalent rule for the other edge topologies and replay of saved steps.
