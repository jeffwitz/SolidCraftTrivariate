# Regular Q2 mechanics from a native feature history

The displacement mechanical job admits a native feature revision whose definition exactly reproduces its stored body, whose cell-wise degrees are at most two and whose temporary conforming analysis view passes the existing strict regularity audit. All three axes must have positive degree. The ordinary geometry, material, boundary selection and support checks still apply.

The function `mechanical_job::native_q2_analysis_body` returns the derived one-patch-per-cell Q2 geometry for an external solver. Control values and boundaries are refined in exact arithmetic, region provenance is retained, and the persisted native design is immutable. The Rust solve path uses the same replay and regularity audit before assembling its ordinary rational Q2 space. Unsupported features, unsupported conformity, singular maps and unsupported polynomial degrees produce explicit refusals.

The demonstrated designs and their limitations are documented in the [native mechanics smoke test](../reviews/s52-native-mechanics/README.md).
