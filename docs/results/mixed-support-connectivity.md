# Does one immersed basis function tie separated material?

[Protocol a857e1e6](mixed-support-connectivity-protocol.md) ·
[Implementation 243bb733](../capabilities/mixed-support-connectivity.md) ·
[Counts](mixed-support-connectivity.json)

The plain and rounded histories produced **the same counts** in each row.
Both use the original partial construction. Counts refer to scalar
functions before clamping and small-support extension. They are not
free displacement degrees of freedom.

| Grid | Occupied leaves | With multiple fragments | Fragments | Active functions | Split functions | Functions after separation |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 270 | 12 | 282 | 616 | 45 | 684 |
| Central THB band | 1220 | 0 | 1220 | 1792 | 159 | 1986 |

A leaf-only check would miss every split in the second row. The counts
do not establish that a given load causes a large stress error, or
that local refinement worsens accuracy. In all four runs the occupied
leaves agreed with positive numerical volumes, section reversal preserved
each column multiplicity and the folded extraction reproduced all original
rows and unity exactly. There were no history refusals.

The independent interval rule for the open fork identified exactly the
same parent indices in 50 development cases and ten held-out cases.
Control partitions of a whole bar caused no splits. Tests include a
1/10¹⁸ gap and bridge at the topology level only. During test design a
five-cell grid was too coarse to retain a support missing both bridges.
Seven cells allow that check. No detector rule changed for this test.

## Reproduction

Use the [mixed sweep dependencies](../capabilities/mixed-physical.md#run)
and SymPy. The archive digest is in the counts file.

    export PYTHONPATH=scripts:scripts/experiments:tests
    cargo build --release --locked --example mixed_moments
    python3 -m unittest discover -s tests -p test_mixed_connectivity.py
    python3 -c 'from test_mixed_connectivity import check_forks; check_forks(0x385ac7d3,10)'
    python3 tests/references/compare_mixed_supports.py --kernel target/release/examples/mixed_moments
