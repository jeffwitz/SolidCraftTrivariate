use solidcraft_trivariate::{
    analysis_annulus::{self as sweep, Mesh, Request},
    analysis_rails::Entity,
    exact::bezier::{self, Q},
    nurbs_cross::NurbsCurve2 as Curve,
};
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
fn rotate([x, y, w]: [i64; 3]) -> [i64; 3] {
    [-y, x, w]
}
fn rings(a: i64, b: i64) -> (Vec<Curve>, Vec<Curve>) {
    let mut corner = [a, a, 1];
    let mut quarter = vec![[b, 0, 1], [b, b, 1], [0, 2 * b, 2]];
    let (mut outside, mut inside) = (vec![], vec![]);
    for _ in 0..4 {
        outside.push(Curve {
            degree: 1,
            knots: vec![0, 0, 1, 1],
            controls: vec![corner, rotate(corner)],
        });
        inside.push(Curve {
            degree: 2,
            knots: vec![0, 0, 0, 1, 1, 1],
            controls: quarter.clone(),
        });
        quarter = quarter.into_iter().map(rotate).collect();
        corner = rotate(corner);
    }
    (outside, inside)
}
fn entities<'a>(curves: &'a [Curve], events: &'a [Q]) -> Vec<Entity<'a>> {
    curves
        .iter()
        .zip(["north", "west", "south", "east"])
        .enumerate()
        .map(|(i, (curve, id))| Entity {
            id,
            curve,
            events: if i == 0 { events } else { &[] },
        })
        .collect()
}
fn run(
    outer: &[Curve],
    inner: &[Curve],
    h: i64,
    events: &[Q],
    cap: usize,
) -> Result<Mesh, &'static str> {
    sweep::plan(&Request {
        stock: "profile",
        removal: "opening",
        outer: &entities(outer, &[]),
        inner: &entities(inner, events),
        height: q(h),
        layers: 3,
        radial_break: q(1) / q(3),
        max_elements: cap,
        max_kappa: q(50),
        speed_ratio: q(4),
        chart_budget: 32,
    })
}
#[test]
fn fifty_circular_sweeps_and_equivariance() {
    let mut seed = 0x5ca1ab1e_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64
    };
    for _ in 0..50 {
        let b = 10 + next() % 50;
        let a = 2 * b + next() % b;
        let h = b + next() % b;
        let (mut outer, mut inner) = rings(a, b);
        let m = run(&outer, &inner, h, &[], 256).unwrap();
        let (s, dx, dy) = (2 + next() % 7, next() % 100, -(next() % 100));
        for p in outer
            .iter_mut()
            .chain(&mut inner)
            .flat_map(|x| &mut x.controls)
        {
            let [x, y, w] = rotate(*p);
            *p = [s * x + dx * w, s * y + dy * w, w];
        }
        let n = run(&outer, &inner, h * s, &[], 256).unwrap();
        assert_eq!(m.sectors.len(), n.sectors.len());
        for (u, v) in m.sectors.iter().zip(&n.sectors) {
            assert_eq!(u.interval, v.interval);
            let original = &u.elements[0][0];
            let copy = &v.elements[0][0];
            assert_eq!(
                original.proof.kappa2_squared_upper,
                copy.proof.kappa2_squared_upper
            );
            assert_eq!(
                &original.proof.det_lower * q(s * s * s),
                copy.proof.det_lower
            );
            for (p, r) in original.net.iter().zip(&copy.net) {
                assert_eq!(
                    r,
                    [
                        q(dx) * &p[3] - q(s) * &p[1],
                        q(dy) * &p[3] + q(s) * &p[0],
                        q(s) * &p[2],
                        p[3].clone()
                    ]
                    .as_ref()
                );
            }
            // Analytic circle, independent of how the four quarters were clocked.
            let (p, _) =
                bezier::evaluate_tensor(original.degree, &original.net, &[q(0), q(2) / q(5), q(1)])
                    .unwrap();
            assert_eq!(&p[0] * &p[0] + &p[1] * &p[1], q(b * b) * &p[3] * &p[3]);
        }
    }
}
#[test]
fn clockwise_protected_opening_and_atomic_refusals() {
    let (outer, mut inner) = rings(22, 9);
    inner.reverse();
    for c in &mut inner {
        c.controls.reverse();
    }
    let half = q(1) / q(2);
    let m = run(&outer, &inner, 12, &[half], 256).unwrap();
    assert!(m.sectors.iter().all(|s| s.interval[0] > s.interval[1]));
    assert!(m.sectors.iter().any(|s| s.rail == 0 && s.chart == 1));
    let before = format!("{m:?}");
    assert!(run(&outer, &inner, 12, &[], 1).is_err());
    assert!(run(&outer, &inner, 0, &[], 256).is_err());
    assert!(run(&outer, &inner, 10000000, &[], 256).is_err());
    let (_, touch) = rings(22, 22);
    assert!(run(&outer, &touch, 12, &[], 256).is_err());
    inner[0].controls[0][2] = 0;
    assert!(run(&outer, &inner, 12, &[], 256).is_err());
    assert_eq!(format!("{m:?}"), before);
}
