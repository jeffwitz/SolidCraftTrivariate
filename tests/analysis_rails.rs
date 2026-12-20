use solidcraft_trivariate::{
    analysis_rails::{self as rails, Entity, Start},
    exact::bezier::{self, Q},
    nurbs_cross::NurbsCurve2 as Curve,
};

fn q(v: i64) -> Q {
    Q::from_integer(v.into())
}
fn run(c: &[Curve], events: &[Q], budget: usize) -> Result<rails::Cycle, &'static str> {
    let names: Vec<_> = (0..c.len()).map(|i| format!("curve-{i}")).collect();
    let entities: Vec<_> = c
        .iter()
        .enumerate()
        .map(|(i, curve)| Entity {
            id: &names[i],
            curve,
            events: if i == 0 { events } else { &[] },
        })
        .collect();
    rails::plan("sweep", &entities, &q(4), budget)
}
fn triangle(l: i64, h: i64) -> Vec<Curve> {
    let edge = |a, b| Curve {
        degree: 1,
        knots: vec![0, 0, 1, 1],
        controls: vec![a, b],
    };
    let (a, b, c) = ([0, 0, 1], [2 * l, 0, 1], [l, l, 1]);
    vec![
        Curve {
            degree: 2,
            knots: vec![0, 0, 0, 1, 1, 2, 2, 2],
            controls: vec![a, [l / 2, -h, 1], [l, -h, 1], [3 * l / 2, -h, 1], b],
        },
        edge(b, c),
        edge(c, a),
    ]
}
fn transform(p: [i64; 3], s: i64, dx: i64, dy: i64) -> [i64; 3] {
    let [x, y, w] = p;
    if s == 0 {
        p
    } else {
        [-y * s + dx * w, x * s + dy * w, w]
    }
}
#[test]
fn seeded_exact_parabolas_preserve_design_events() {
    let mut seed = 0x5729_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64
    };
    for _ in 0..50 {
        let l = 4 + 2 * (next() % 1000);
        let h = 1 + next() % (l / 2);
        let (dx, dy) = (next(), -next());
        for s in [0, 1, 2 + next() % 10] {
            let mut c = triangle(l, h);
            for p in c.iter_mut().flat_map(|x| &mut x.controls) {
                *p = transform(*p, s, dx, dy);
            }
            let a = run(&c, &[], 8).unwrap();
            assert_eq!(a, run(&c, &[], 8).unwrap());
            let r = &a.rails[0];
            assert_eq!(r.removed_knots, [q(1)]);
            assert_eq!(r.charts.len(), 1);
            assert!(a.rails.iter().all(|r| r.charts[0].corner));
            // Analytic x=2Lt, y=-4ht(1-t); no extraction or control differences as oracle.
            for i in 0..=8 {
                let m = transform([16 * l * i, -4 * h * i * (8 - i), 64], s, dx, dy).map(q);
                let p = bezier::evaluate(&r.charts[0].controls, &(q(i) / q(8)));
                assert_eq!([&p[0] * q(64), &p[1] * q(64)], [m[0].clone(), m[1].clone()]);
            }
            let b = run(&c, &[q(1) / q(2), q(1)], 8).unwrap();
            assert!(b.rails[0].removed_knots.is_empty());
            assert_eq!(
                b.rails[0]
                    .charts
                    .iter()
                    .map(|c| c.start)
                    .collect::<Vec<_>>(),
                [Start::Entity, Start::Protected, Start::Protected]
            );
            assert!(!b.rails[0].charts[1].corner);
        }
    }
}
#[test]
fn tangent_but_different_curvature_is_not_a_subdivision() {
    let mut c = triangle(10, 4);
    c[0].controls[3][0] += 1;
    let a = run(&c, &[], 8).unwrap();
    let joint = &a.rails[0].charts[1];
    assert!(a.rails[0].removed_knots.is_empty());
    assert_eq!(joint.start, Start::RetainedKnot);
    assert!(!joint.corner);
}
#[test]
fn invalid_input_and_budget_are_atomic() {
    let original = triangle(12, 5);
    let previous = run(&original, &[], 8).unwrap();
    let bytes = format!("{previous:?}");
    for i in 0..6 {
        let mut c = triangle(12, 5);
        match i {
            0 => c[1].controls[0][0] += 1,
            1 => c[1].controls[0][2] = 0,
            2 => c[0].controls[1] = c[0].controls[0],
            3 => c[1].knots.pop().map(|_| ()).unwrap(),
            4 => c[2].controls[1][1] += 1,
            _ => c[0].knots[2] = 2,
        }
        let before = format!("{c:?}");
        assert!(run(&c, &[], 8).is_err());
        assert_eq!(format!("{c:?}"), before);
    }
    assert!(run(&original, &[q(1)], 1).is_err());
    assert!(run(&original, &[q(1), q(1)], 8).is_err());
    assert!(run(&original, &[q(2)], 8).is_err());
    assert_eq!(format!("{previous:?}"), bytes);
}
