use super::*;

fn loop_with_weights(joints: [[i64; 2]; 4], d: [i64; 4]) -> Vec<Part> {
    (0..4)
        .map(|k| {
            let p = segment(
                &joints[k].map(|x| Q::from_integer(x.into())),
                &joints[(k + 1) % 4].map(|x| Q::from_integer(x.into())),
            );
            let rows = p
                .iter()
                .enumerate()
                .map(|(i, h)| {
                    let scalar = Q::from_integer((d[k] + i as i64).into());
                    h.clone().map(|q| q * &scalar)
                })
                .collect();
            (rows, k, unit())
        })
        .collect()
}

// A rational identity in one parameter follows from more zeros than the
// sum of degrees of the two curves. The check compares Cartesian values.
fn same_clock(a: &Part, b: &Part) {
    assert_eq!((a.1, &a.2), (b.1, &b.2));
    let n = a.0.len() + b.0.len() - 2;
    for i in 0..=n {
        let t = Q::new(i.into(), n.into());
        assert_eq!(
            affine(&bezier::evaluate(&a.0, &t)),
            affine(&bezier::evaluate(&b.0, &t))
        );
    }
}

#[test]
fn positive_local_scales_preserve_every_parameter() {
    let mut state = 0x5d56_215c_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 35) as i64
    };
    for _ in 0..50 {
        let w = 256 + next() % 128;
        let h = 256 + next() % 128;
        let d = std::array::from_fn(|_| (1i64 << 46) + next());
        let points = [[0, 0], [w, 0], [w, h], [0, h]];
        for xy in [
            points,
            points.map(|[x, y]| [-y + 51, x - 88]),
            points.map(|[x, y]| [7 * x, 7 * y]),
        ] {
            let parts = loop_with_weights(xy, d);
            let ord = [0, 1, 2, 3];
            assert_eq!(
                chart::<i128>(&parts, ord, Gauge::Original).err(),
                Some(section_bound::STORAGE_WIDE)
            );
            assert_eq!(
                chart::<i128>(&parts, ord, Gauge::Aligned).err(),
                Some(section_bound::STORAGE_WIDE)
            );
            let (q, _) = chart::<i128>(&parts, ord, Gauge::Local).unwrap();
            assert!(q <= section_bound::limit());
            let alt = local_weights(&parts).unwrap();
            for k in 0..4 {
                same_clock(&parts[k], &alt[k]);
                assert_eq!(alt[k].0.last(), alt[(k + 1) % 4].0.first());
                assert!(alt[k].0.iter().all(|h| h[2].is_positive()));
            }
        }
    }
}

#[test]
fn reject_invalid_controls_unrepresentable_coordinates_and_reversals() {
    assert!(local_weights(&[]).is_err());
    let cyclic = [0, 1, 2, 3];
    let mut parts = loop_with_weights([[0, 0], [0, 2], [2, 2], [2, 0]], [10, 14, 15, 19]);
    assert!(chart::<i128>(&parts, cyclic, Gauge::Local).is_err());
    parts[0].0[0][2] = Q::zero();
    assert!(local_weights(&parts).is_err());
    parts[1].0.clear();
    assert!(local_weights(&parts[1..]).is_err());
    let mut huge = loop_with_weights([[0, 0], [10, 0], [10, 3], [0, 3]], [1; 4]);
    for part in &mut huge {
        for h in &mut part.0 {
            h[0] += Q::new(1.into(), num_bigint::BigInt::from(1) << 240) * &h[2];
        }
    }
    assert_eq!(
        chart::<i128>(&huge, cyclic, Gauge::Local).err(),
        Some(section_bound::STORAGE_WIDE)
    );
}
