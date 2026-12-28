//! Public long-edge case and similarity copies. No broad campaign.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::{section, whole},
    exact::bezier::Q,
    json::parse,
    nurbs_body::WideNurbsBody,
};
use std::array::from_fn;
fn r(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn q(a: i128) -> Q {
    Q::from_integer(a.into())
}
fn base() -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(include_str!("references/trihedral_saddles.json")).unwrap())
        .unwrap()
}
fn box_body(l: [i128; 3]) -> WideNurbsBody {
    let mut b = base();
    for (i, h) in b.parents[0].controls.iter_mut().enumerate() {
        *h = from_fn(|j| {
            if j == 3 {
                1
            } else {
                l[j] * ((i >> (2 - j)) & 1) as i128
            }
        })
    }
    b
}
fn move_stock(b: &mut WideNurbsBody, scale: i128) {
    for v in &mut b.parents {
        for h in &mut v.controls {
            let [x, y, z, w] = *h;
            *h = [
                scale * z + 13 * w,
                scale * x - 137 * w,
                scale * y + 51 * w,
                w,
            ];
        }
    }
}
fn roll(b: &WideNurbsBody, k: usize, end: [bool; 2], radius: i128) -> whole::RoundedStock {
    whole::construct(b, &b.parents[0].id, k, end, r(radius, 1), [1, 8], "new").unwrap()
}
#[test]
fn long_edges() {
    let sizes = [80, 50, 10];
    for (lengths, scale, k, upper) in [
        (sizes, 1, 0, [false, false]),
        (sizes, 1, 1, [false, true]),
        (sizes, 3, 0, [true, true]),
        ([8000, 50, 10], 2, 0, [true, false]),
        (sizes, 1, 2, [false, true]),
    ] {
        let mut b = box_body(lengths);
        if scale != 1 {
            move_stock(&mut b, scale)
        }
        let s = section::construct(
            &b,
            &b.parents[0].id,
            k,
            upper,
            [r(2, 5), r(3, 5)],
            r(scale, 1),
            1,
            2,
            "new",
        )
        .unwrap();
        let full = roll(&b, k, upper, scale);
        assert_eq!(s.max_deviation_mm, q(0));
        assert_eq!(full.max_deviation_mm, q(0));
        for (body, lo, hi) in [
            (&full.body, q(0), q(1)),
            (
                &s.body,
                Q::new(2.into(), 5.into()),
                Q::new(3.into(), 5.into()),
            ),
        ] {
            let mut n = 0;
            for f in &body.boundary_regions {
                if f.feature != "new/rolling_surface" {
                    continue;
                }
                n += 1;
                let v = body.parent(&f.region.parent_id).unwrap();
                for a in [0, 1] {
                    for j in [0, 1, 3, 4] {
                        let p = v.evaluate([r(a, 1), r(j, 4), r(0, 1)]).unwrap().point;
                        let p = if scale == 1 {
                            p
                        } else {
                            [
                                (&p[1] + q(137)) / q(scale),
                                (&p[2] - q(51)) / q(scale),
                                (&p[0] - q(13)) / q(scale),
                            ]
                        };
                        assert_eq!(p[k], q(lengths[k]) * if a == 0 { &lo } else { &hi });
                        let radial = |i: usize| {
                            let t = (k + 1 + i) % 3;
                            let center = if upper[i] { lengths[t] - 1 } else { 1 };
                            (&p[t] - q(center)).pow(2)
                        };
                        assert_eq!(radial(0) + radial(1), q(1))
                    }
                }
            }
            assert_eq!(n, 2);
        }
    }
}
#[test]
fn reject_oversize_or_bad_budget() {
    let b = box_body([80, 50, 10]);
    let old = b.to_json();
    for (radius, spans) in [(10, [1, 8]), (0, [1, 8]), (1, [0, 8]), (1, [1, 7])] {
        assert!(whole::construct(
            &b,
            &b.parents[0].id,
            0,
            [false; 2],
            r(radius, 1),
            spans,
            "new"
        )
        .is_err());
    }
    assert_eq!(old, b.to_json())
}
