use num_traits::{One, ToPrimitive, Zero};
use solidcraft_trivariate::{
    edge_ops::{
        concentric::{concentric_fronts, Family, Refusal},
        curves::RationalBezierSpan as Span,
        RationalMeasure as Mm,
    },
    exact::{
        bezier::{evaluate, Q},
        planar::{cross2, sub},
    },
};
fn mm(n: i128, d: i128) -> Mm {
    Mm {
        numerator: n,
        denominator: d,
    }
}
#[path = "references/concentric_input.rs"]
mod fixture;
use fixture::section;
fn joints(family: &Family) {
    for f in &family.fronts {
        let xy = |p: &[Q; 3]| [&p[0] / &p[2], &p[1] / &p[2]];
        assert!(!f.arcs.is_empty());
        for (a, b) in f.arcs.iter().zip(f.arcs.iter().cycle().skip(1)) {
            assert!(a.iter().all(|h| h[2] > Q::zero()));
            let p = xy(a.last().unwrap());
            assert_eq!(p, xy(&b[0]));
            let x = sub(&p, &xy(&a[a.len() - 2]));
            let y = sub(&xy(&b[1]), &p);
            assert!(cross2(&x, &y).is_zero());
            assert!(&x[0] * &y[0] + &x[1] * &y[1] > Q::zero());
        }
    }
}
#[test]
fn native_opening() {
    let source = section();
    let f = concentric_fronts(&source, &[1, 3, 5, 7, 9].map(|i| mm(i, 5)), &[]).unwrap();
    eprintln!(
        "{} {}, {} spans per front",
        f.method,
        f.error_mm,
        f.fronts[0].arcs.len()
    );
    joints(&f);
    let t = concentric_fronts(
        &transformed(&source),
        &[2, 6, 10, 14, 18].map(|i| mm(i, 5)),
        &[],
    )
    .unwrap();
    joints(&t);
}
fn ellipse(a: i128, b: i128, den: i128) -> Vec<Span> {
    let mut basis = [[1, 0, 2], [1, 1, 1], [0, 1, 1]];
    (0..4)
        .map(|_| {
            let controls = basis
                .map(|[x, y, w]| [x * a * w, y * b * w, 0, w * den])
                .to_vec();
            basis = basis.map(|[x, y, w]| [-y, x, w]);
            Span {
                degree: 2,
                controls,
            }
        })
        .collect()
}
fn transformed(source: &[Span]) -> Vec<Span> {
    // Scale by two, turn by a rational 3-4-5 rotation, translate, reverse.
    source
        .iter()
        .rev()
        .map(|s| Span {
            degree: s.degree,
            controls: s
                .controls
                .iter()
                .rev()
                .map(|&[x, y, _, w]| [6 * x - 8 * y + 85 * w, 8 * x + 6 * y - 65 * w, 0, 5 * w])
                .collect(),
        })
        .collect()
}
fn oracle(f: &Family, a: f64, b: f64, moved: bool) {
    // The true parallel ellipse has support sqrt((a nx)^2+(b ny)^2)+d.
    // Independent floating readback on sampled directions of its returned net.
    let pts: Vec<_> = f.fronts[0]
        .arcs
        .iter()
        .flat_map(|p| {
            (0..=4).map(move |i| {
                let t = i as f64 / 4.;
                let c = match p.len() {
                    2 => vec![1. - t, t],
                    3 => vec![(1. - t).powi(2), 2. * t * (1. - t), t * t],
                    _ => panic!(),
                };
                let h: [f64; 3] = std::array::from_fn(|k| {
                    c.iter()
                        .zip(p)
                        .map(|(t, q)| t * q[k].to_f64().unwrap())
                        .sum()
                });
                let (x, y) = (h[0] / h[2], h[1] / h[2]);
                if moved {
                    (
                        (3. * (x - 17.) + 4. * (y + 13.)) / 10.,
                        (-4. * (x - 17.) + 3. * (y + 13.)) / 10.,
                    )
                } else {
                    (x, y)
                }
            })
        })
        .collect();
    for i in 0..64 {
        let (y, x) = (i as f64 * std::f64::consts::TAU / 64.).sin_cos();
        let max = pts
            .iter()
            .map(|(u, v)| u * x + v * y)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!((max - ((a * x).hypot(b * y) + 0.01)).abs() < 0.001);
    }
}
#[test]
fn seeded_ellipses_and_reversed_similarities() {
    let mut seed = 0x5e07_u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i128::from(seed >> 24)
    };
    for _ in 0..50 {
        let b = 100 + next();
        let a = b + 1 + next();
        let e = ellipse(a, b, 1000);
        for (src, k) in [(e.clone(), 1), (transformed(&e), 2)] {
            let family = concentric_fronts(&src, &[mm(k, 100)], &[]).unwrap();
            joints(&family);
            oracle(&family, a as f64 / 1000., b as f64 / 1000., k == 2);
        }
    }
}
fn polygon(points: &[[i128; 2]]) -> Vec<Span> {
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&[a, b], &[c, d])| Span {
            degree: 1,
            controls: vec![[a, b, 0, 1], [c, d, 0, 1]],
        })
        .collect()
}
#[test]
fn exact_circle_and_round_corner() {
    let circle = ellipse(2, 2, 1);
    let square = polygon(&[[0, 0], [4, 0], [4, 4], [0, 4]]);
    for (c, k) in [(circle.clone(), 1), (transformed(&circle), 2)] {
        let f = concentric_fronts(&c, &[mm(k, 2)], &[]).unwrap();
        assert!(f.error_mm.is_zero());
        joints(&f);
        for p in &f.fronts[0].arcs {
            for i in 0..=8 {
                let [x, y, w] = evaluate(p, &Q::new(i.into(), 8.into()));
                let (x, y) = if k == 1 {
                    (x / &w, y / &w)
                } else {
                    (
                        x / &w - Q::from_integer(17.into()),
                        y / &w + Q::from_integer(13.into()),
                    )
                };
                assert_eq!(&x * &x + &y * &y, Q::new((25 * k * k).into(), 4.into()));
            }
        }
    }
    let f = concentric_fronts(&square, &[mm(1, 1)], &[]).unwrap();
    assert!(f.error_mm.is_zero());
    joints(&f);
    assert_eq!(f.fronts[0].arcs.len(), 8);
    let [x, y, w] = evaluate(&f.fronts[0].arcs[1], &Q::new(1.into(), 2.into()));
    let x = x / &w - Q::from_integer(4.into());
    let y = y / &w;
    assert_eq!(&x * &x + &y * &y, Q::one());
}
#[test]
fn nearby_front_and_invalid_sources_refuse_atomically() {
    let square = polygon(&[[0, 0], [4, 0], [4, 4], [0, 4]]);
    let other = polygon(&[[6, 0], [10, 0], [10, 4], [6, 4]]);
    let before = format!("{square:?}{other:?}");
    assert!(concentric_fronts(&square, &[mm(9, 10)], &other).is_ok());
    assert!(matches!(
        concentric_fronts(&square, &[mm(9, 10), mm(1, 1)], &other),
        Err(Refusal::UnresolvedClearance { .. })
    ));
    assert_eq!(format!("{square:?}{other:?}"), before);
    let mut gap = square.clone();
    gap[0].controls[0][0] = 1;
    assert_eq!(
        concentric_fronts(&gap, &[mm(1, 1)], &[]),
        Err(Refusal::NotClosed)
    );
    gap[1].controls[0][3] = 0;
    assert_eq!(
        concentric_fronts(&gap, &[mm(1, 1)], &[]),
        Err(Refusal::InvalidSource)
    );
    let dent = polygon(&[[0, 0], [6, 0], [6, 6], [3, 5], [0, 6]]);
    assert_eq!(
        concentric_fronts(&dent, &[mm(1, 1)], &[]),
        Err(Refusal::UnboundedDeviation)
    );
    let mut twice = square.clone();
    twice.extend(square.clone());
    assert_eq!(
        concentric_fronts(&twice, &[mm(1, 1)], &[]),
        Err(Refusal::NotRadiallyOrdered)
    );
    for ds in [vec![], vec![mm(0, 1)], vec![mm(2, 1), mm(1, 1)]] {
        assert_eq!(
            concentric_fronts(&square, &ds, &[]),
            Err(Refusal::InvalidDistances)
        );
    }
}

#[test]
fn rejects_out_of_section_sources_and_obstacles_without_projection() {
    let source = polygon(&[[0, 0], [4, 0], [4, 4], [0, 4]]);
    let mut lifted = source.clone();
    for span in &mut lifted {
        for [_, _, height, weight] in &mut span.controls {
            *height = *weight;
        }
    }
    let before = format!("{source:?}{lifted:?}");
    for (profile, obstacles) in [(&source, &lifted), (&lifted, &source)] {
        assert_eq!(
            concentric_fronts(profile, &[mm(1, 1)], obstacles),
            Err(Refusal::InvalidSource)
        );
    }
    assert_eq!(format!("{source:?}{lifted:?}"), before);
}
