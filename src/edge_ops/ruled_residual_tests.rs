use super::*;
use crate::edge_ops::curved_band::certify_curved_piece;
fn n(i: i64) -> Q {
    Q::from_integer(i.into())
}

// Each straight boundary traverses [0,length] with its own quadratic
// rational clock. The product of the clocks outgrows the stored range.
#[test]
fn independent_clocks_keep_the_swept_box_and_all_shared_spokes() {
    let mut seed = 0x5cd33a1_u64;
    for _ in 0..50 {
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 33) as i64
        };
        let (w, h) = ((1 << 33) + next(), (1 << 34) + next());
        let (length, width, depth) = (2 * (1 + next() % 50), 1 + next() % 20, 1 + next() % 16);
        for (rotation, scale, d) in [
            (0, 1, [0, 0, 0]),
            (1, 2, [7, -23, 41]),
            (2, 3, [-17, 4, -12]),
        ] {
            let curve = |offset, level, weight| -> Curve {
                [1, weight, 1]
                    .into_iter()
                    .enumerate()
                    .map(|(i, g)| {
                        let mut p = [offset + i as i64 * length / 2, level, 0];
                        p.rotate_left(rotation);
                        let [x, y, z]: [i64; 3] =
                            std::array::from_fn(|k| g * (d[k] + scale * p[k]));
                        [x, y, z, g].map(n)
                    })
                    .collect()
            };
            let mut up = [0, 0, scale * depth].map(n);
            up.rotate_left(rotation);
            let front = curve(0, 0, w);
            let b = curve(0, width, h);
            let c = curve(length, width, 1);
            let strips = [
                Strip {
                    id: "left".into(),
                    front,
                    back: &b,
                    inward: &up,
                },
                Strip {
                    id: "right".into(),
                    front: curve(length, 0, 1),
                    back: &c,
                    inward: &up,
                },
            ];
            assert!(matches!(
                ruled_extrusion(String::new(), &strips[0].front, &b, &up, [n(0), n(1)]),
                Err(Error::ArithmeticOverflow)
            ));
            let pieces = build(&strips).unwrap();
            for (j, piece) in pieces.iter().enumerate() {
                let block = &piece.block;
                assert!(!piece.curve_reversed);
                assert!(certify_curved_piece(block)
                    .unwrap()
                    .collapsed_face
                    .is_none());
                // The exact Cartesian hull and its two end planes, without
                // evaluating any Cartesian coordinates in floating point.
                for (i, p) in block.controls.iter().enumerate() {
                    let mut xyz: [i128; 3] = std::array::from_fn(|k| {
                        i128::from(p[k]) - i128::from(p[3]) * i128::from(d[k])
                    });
                    xyz.rotate_right(rotation);
                    let unit = i128::from(scale) * i128::from(p[3]);
                    assert_eq!(xyz[1], unit * i128::from(width) * ((i / 2) % 2) as i128);
                    assert_eq!(xyz[2], unit * i128::from(depth) * (i % 2) as i128);
                    let lo = unit * i128::from(length) * j as i128;
                    let hi = lo + unit * i128::from(length);
                    assert!((lo..=hi).contains(&xyz[0]));
                    if i < 4 {
                        assert_eq!(xyz[0], lo)
                    }
                    if i + 4 >= block.controls.len() {
                        assert_eq!(xyz[0], hi)
                    }
                }
            }
            let a = &pieces[0].block.controls;
            assert_eq!(a[a.len() - 4..], pieces[1].block.controls[..4]);
            let mut bad = pieces[0].block.clone();
            bad.controls[1][3] += 1;
            assert!(certify_curved_piece(&bad).is_none());
        }
    }
}

#[test]
fn invalid_or_unencodable_strip_fails_without_mutating_sources() {
    let plain = vec![[0, 0, 0, 1].map(n), [1, 0, 0, 1].map(n)];
    let mut back = vec![[0, 1, 0, 1].map(n), [1, 1, 0, 1].map(n)];
    back[1][0] = n(i64::MAX) + n(1);
    let check = |c: &Curve| {
        build(&[Strip {
            id: "offset".into(),
            front: plain.clone(),
            back: c,
            inward: &[0, 0, 1].map(n),
        }])
    };
    let saved = back.clone();
    assert!(matches!(check(&back), Err(Error::ArithmeticOverflow)));
    assert_eq!(saved, back);
    back[0][3] = Q::zero();
    assert!(matches!(check(&back), Err(Error::InvalidCurve)));
}
