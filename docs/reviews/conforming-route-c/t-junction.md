# Derived conforming partition on a T-junction

Three affine parents meet on full or partial rectangular interfaces. The
stock face is 10,000 length units wide. A narrow neighbor spans the
fraction given below, the other neighbor occupies the remainder. Only the
narrow parent receives interior knots in the independent transverse
direction. All knots are simple. Changing the narrow parent width leaves
the outer bounds fixed.

The partial interface splits the stock into two strips; each transverse
interval on the narrow neighbor propagates into the stock and the other
neighbor. For k distinct inserted knots this predicts 2(k+1), k+1 and k+1
temporary cells, respectively. All three native parents are retained.

| Relative strip width | Inserted transverse knots | Native spans, total | Derived stock cells | Derived narrow cells | Derived remaining cells | Total derived cells |
|---:|---:|---:|---:|---:|---:|---:|
| 1/10 | 1 | 4 | 4 | 2 | 2 | 8 |
| 1/100 | 1 | 4 | 4 | 2 | 2 | 8 |
| 1/1,000 | 1 | 4 | 4 | 2 | 2 | 8 |
| 1/10,000 | 1 | 4 | 4 | 2 | 2 | 8 |
| 1/10,000 | 0 | 3 | 2 | 1 | 1 | 4 |
| 1/10,000 | 2 | 5 | 6 | 3 | 3 | 12 |
| 1/10,000 | 4 | 7 | 10 | 5 | 5 | 20 |
| 1/10,000 | 8 | 11 | 18 | 9 | 9 | 36 |

The regression checks each per-parent prediction both against
`conforming_partition_shape` and against the extracted cells of the
checked shell, verifies refusal with a budget one below the exact total,
and checks the serialized native body before and after each trial. The
experiment concerns partition cardinality only. It measures neither matrix
conditioning nor cell-shape quality.

Kernel under test: `4de6e5549fe2d1a4fbc6d2b858c458ee6261830d`.

```sh
cargo test --locked --offline --profile iter --test native_nurbs_body_views t_junction_ -- --nocapture
```
