# License scope and third-party notices

The root MIT license applies to original project software and its accompanying
software documentation. Contributors retain their respective rights. This
grant does not relicense third-party material, confer trademark rights or
grant rights in independently supplied CAD data, artwork, research papers
or screenshots. Keep copyright and permission notices with copies and
substantial portions. No CC license is implied.

## Material in this tree

- The SolidCraft plugin ABI derives from SolidCraft at 4ae1032c. Preserve
  [the specific MIT notice](plugins/solidcraft-trivariate/wit/SOLIDCRAFT-NOTICE.txt).
  The [SolidCraft brand terms](https://github.com/tangency-labs/solidcraft/blob/main/LICENSE-BRAND)
  are separate. No endorsement or permission to rebrand is claimed.
- [FieldCraft](https://github.com/tangency-labs/fieldcraft) patch context
  remains upstream material. Keep the upstream notices in tools/fieldcraft
  alongside the patches (notices from revision 35e834652d8548384c2da8ef1b28d588c9af2ffd). Check the actual host revision when distributing.
- The manual embeds MathJax 3.2.1 output and includes the unmodified
  [Apache-2.0 bundle license](docs/rtd/_static/mathjax/LICENSE).
- The locked core, figure helper and plugin dependencies are listed with
  their license texts in [Rust notices](RUST-NOTICES.txt). Regenerate
  with `python3 scripts/rust_notices.py --write` after reviewing changes.
  The list conservatively includes build and target-specific crates.

## Distribution boundaries

The optional FieldCraft bridge uses a separate upstream checkout and
dependency graph. Its workstation package requires FieldCraft notices and a
separate dependency report. The Rust list above does not cover that graph,
the compiler runtime, Python environments or external tools.

Never assume an external program is MIT because it is invoked by a script.
Check the precise versions, linkage and distribution terms before shipping
native libraries or binaries. In particular, keep G+Smo and gsElasticity
external pending the [file-level review](tools/gismo/README.md).
The STEP inventory calls a locally installed FreeCAD and OCCT. See the
[dependency versions and terms](docs/capabilities/step-inventory.md).
No rights to redistribute Gmsh, TetGen, DiskScissors or data sets are
granted here. Do not copy upstream sources into the native kernel.

For new contributions, identify the origin, version, license and required
notices of third-party material, and verify authority to license original
contributions under MIT. Report unresolved ownership before distribution.
