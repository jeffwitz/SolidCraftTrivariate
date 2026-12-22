# Reference scope: historical FieldCraft and partial interfaces

These are regression inputs from this repository's `0bb73ff6`, **not** a
new campaign or a production reader. The original `oracle.py` (standard
library, test only), manifest index and five `*_h0.json` files come from
`tests/references/gismo_elasticity/`. The index is left byte-identical;
only level zero is vendored. Its higher-level entries describe files in
[the archive](https://github.com/jeffwitz/SolidCraftTrivariate/tree/0bb73ff6/tests/references/gismo_elasticity),
not additional tests here. `traction.json` is the `q16_surface_integral.expected`
object for each h0 entry of the archived `boundary_load_audit.json`, keyed
by case. The two affine samples are from `tests/references/gismo_conforming_view/`.
Treat former held-out examples as **known** examples now.

The independent reader reconstructs homogeneous controls, source incidence,
canonical scalar connectivity, orientation, load/support sets and checks
hashes. The new Rust test `transfer.rs` checks today's geometry and boundary
export against those inputs and integrates the constant traction using the
affine load face in the XML. The map named `gismo_expected` is an expected
ordering, not a new reading of G+Smo's global indices. See the
[adapter scope](../../../docs/capabilities/gismo-native-parent-export.md).

Counterexample to using the feature alone: `x40_y80` has twenty
`outer/profile` sides, including both support and load. The frozen selection
is **feature and plane**, five supports on y=0 and one load on y=50. Check
all nine Cartesian XML controls on each Q2 side and require the complete
selected sets. These are geometry checks for a prescribed benchmark load,
not a rule for inventing a persistent host identity.
