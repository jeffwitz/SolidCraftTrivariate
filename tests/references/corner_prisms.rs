//! Independent conic/line identities and homogeneous seam audit of a mixed fan.
use super::*;
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation as Op, RationalMeasure},
    section_patches::mixed_sweep::direct::{extrude_corners, RimSource},
};
type P = [Q; 2];
fn mm(n: i64) -> RationalMeasure {
    RationalMeasure {
        numerator: i128::from(n),
        denominator: 2,
    }
}
fn round(r: i64) -> Op {
    Op::Fillet { radius_mm: mm(r) }
}
fn bevel(a: i64, b: i64) -> Op {
    Op::Chamfer {
        setback_first_mm: mm(a),
        setback_second_mm: mm(b),
    }
}
fn frame(turn: usize, shift: i64) -> PocketFrame {
    let mut f = PocketFrame {
        origin: [shift, 2 * shift, -shift].map(q),
        x_axis: [1, 0, 0].map(q),
        y_axis: [0, 1, 0].map(q),
        normal: [0, 0, 1].map(q),
    };
    for a in [&mut f.x_axis, &mut f.y_axis, &mut f.normal] {
        a.rotate_left(turn);
    }
    f
}
fn local(h: &H, f: &PocketFrame) -> [Q; 3] {
    [&f.x_axis, &f.y_axis, &f.normal]
        .map(|d| (0..3).map(|k| (&h[k] / &h[3] - &f.origin[k]) * &d[k]).sum())
}
fn minus(a: &P, b: &P) -> P {
    std::array::from_fn(|k| &a[k] - &b[k])
}
fn dot(a: &P, b: &P) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1]
}
fn length2(a: &P) -> Q {
    dot(a, a)
}
fn collinear(a: &P, b: &P) -> bool {
    &a[0] * &b[1] == &a[1] * &b[0]
}
fn audit_treatment(p: &[P], i: usize, op: Op, edge: &[P], points: &[P]) {
    let a = &edge[0];
    let b = &edge[3];
    let incoming = minus(&p[(i + p.len() - 1) % p.len()], &p[i]);
    let outgoing = minus(&p[(i + 1) % p.len()], &p[i]);
    let (sa, sb) = match op {
        Op::Fillet { radius_mm: r } => (r, r),
        Op::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } => (a, b),
    };
    for (point, v, r) in [(a, &incoming, sa), (b, &outgoing, sb)] {
        let d = minus(point, &p[i]);
        assert!(collinear(&d, v) && dot(&d, v) > q(0));
        let distance = Q::new(r.numerator.into(), r.denominator.into());
        assert_eq!(length2(&d), &distance * &distance);
    }
    if matches!(op, Op::Fillet { .. }) {
        let o = std::array::from_fn(|k| &a[k] + &b[k] - &p[i][k]);
        let r2 = length2(&minus(a, &o));
        assert!(collinear(&minus(&edge[1], a), &incoming));
        assert!(collinear(&minus(&edge[2], b), &outgoing));
        for x in points {
            let radial = minus(x, &o);
            assert_eq!(length2(&radial), r2);
            assert!(dot(&radial, &minus(a, &o)) >= q(0) && dot(&radial, &minus(b, &o)) >= q(0));
        }
    } else {
        for x in edge {
            assert!(collinear(&minus(x, a), &minus(b, a)));
        }
    }
}
fn check(p: &[P], ops: &[(usize, Op)], f: &PocketFrame, depth: &Q) -> Spline {
    let fan = extrude_corners(p, ops, f, depth, p.len() + ops.len()).unwrap();
    let s = fan.spline;
    assert_eq!(s.elements.len(), p.len() + ops.len());
    assert_eq!(s.faces.len(), s.elements.len());
    assert_eq!(fan.rim.len(), s.elements.len());
    assert!(s.faces.iter().all(|face| face.order == 0));
    check_columns(&s);
    let nets: Vec<_> = s.elements.iter().map(|e| s.bernstein(e)).collect();
    let mut seen = BTreeSet::new();
    let mut sides = BTreeSet::new();
    for (k, net) in nets.iter().enumerate() {
        let next = (k + 1) % nets.len();
        for a in 0..4 {
            let off = 2 * a * (a + 1);
            for z in 0..4 {
                let (l, r) = (off + 4 * a + z, off + z);
                assert_eq!(net[l], nets[next][r]);
                assert_eq!(
                    s.rows[s.elements[k].first + l],
                    s.rows[s.elements[next].first + r]
                );
            }
        }
        for (i, h) in net.iter().enumerate() {
            assert!(h[3] > q(0));
            let v = local(h, f);
            assert_eq!(v[2], depth * q((i % 4) as i64) / q(3));
            let foot = local(&net[i - i % 4], f);
            assert_eq!(v[..2], foot[..2]);
            assert_eq!(h[3], net[i - i % 4][3]);
        }
        let xy = |h: &H| {
            let [x, y, _] = local(h, f);
            [x, y]
        };
        let edge = [24, 28, 32, 36].map(|i| xy(&net[i]));
        match fan.rim[k] {
            RimSource::Side(i) => {
                assert!(sides.insert(i));
                let dir = minus(&p[(i + 1) % p.len()], &p[i]);
                assert!(dot(&minus(&edge[3], &edge[0]), &dir) > q(0));
                for x in edge {
                    assert!(collinear(&minus(&x, &p[i]), &dir));
                }
            }
            RimSource::Treatment { vertex, operation } => {
                assert!(seen.insert(vertex) && ops.contains(&(vertex, operation)));
                // The homogeneous implicit-circle residual has degree at
                // most six. Seven distinct rational roots identify it.
                let points: Vec<_> = (0..=6)
                    .map(|i| {
                        xy(&direct(
                            net,
                            s.elements[k].kind,
                            &q(1),
                            &(q(i) / q(6)),
                            &q(0),
                        ))
                    })
                    .collect();
                audit_treatment(p, vertex, operation, &edge, &points);
            }
        }
    }
    assert_eq!(seen.len(), ops.len());
    assert_eq!(sides.len(), p.len());
    s
}

#[test]
fn simultaneous_generated() {
    let mut seed = 0xa593712bu32;
    for case in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let h = 14 + i64::from(seed % 13);
        let w = 17 + i64::from((seed >> 7) % 12);
        let d = q(1 + i64::from((seed >> 18) % 22));
        let mut points = vec![[w, h], [0, h]];
        if case % 2 == 0 {
            points.extend([[0, 4], [3, 0]]);
        } else {
            points.push([0, 0]);
        }
        points.push([w, 0]);
        let n = points.len();
        let mut ops = vec![(0, round(1 + i64::from(seed % 10))), (1, bevel(3, 5))];
        if case % 3 != 0 {
            ops.push((n - 1, round(1 + i64::from((seed >> 10) % 8))));
        }
        if case % 4 != 0 {
            ops.push((2, bevel(2, 3)));
        }
        let rotation = (seed as usize) % n;
        points.rotate_right(rotation);
        for (v, _) in &mut ops {
            *v = (*v + rotation) % n;
        }
        let p: Vec<_> = points.into_iter().map(|a| a.map(q)).collect();
        let original = check(&p, &ops, &frame(0, 0), &d);
        let scale = 2 + case % 3;
        let moved: Vec<_> = p
            .iter()
            .map(|a| a.each_ref().map(|x| x * q(scale)))
            .collect();
        ops.reverse();
        for (_, op) in &mut ops {
            match op {
                Op::Fillet { radius_mm: r } => r.numerator *= i128::from(scale),
                Op::Chamfer {
                    setback_first_mm: a,
                    setback_second_mm: b,
                } => {
                    a.numerator *= i128::from(scale);
                    b.numerator *= i128::from(scale);
                }
            }
        }
        let other = check(
            &moved,
            &ops,
            &frame(1 + case as usize % 2, case - 31),
            &(d * q(scale)),
        );
        assert_eq!(original.rows, other.rows);
    }
}
#[test]
fn all_rounded_and_short_wall() {
    let p = [[0, 0], [12, 0], [12, 7], [0, 7]].map(|a| a.map(q));
    for ops in [
        [(0, round(5)), (1, round(7)), (2, round(6)), (3, round(4))],
        [
            (0, bevel(3, 5)),
            (1, round(8)),
            (2, bevel(5, 3)),
            (3, round(5)),
        ],
    ] {
        let s = check(&p, &ops, &frame(0, 0), &q(9));
        jets::check(&s, false);
    }
}
#[test]
fn invalid_batches_are_atomic() {
    let p = [[0, 0], [9, 0], [9, 6], [0, 6]].map(|a| a.map(q));
    let f = frame(0, 0);
    for (ops, cap, reason) in [
        (vec![(0, round(3)), (0, bevel(1, 2))], 6, "sector_duplicate"),
        (vec![(0, round(8)), (3, bevel(3, 4))], 6, "sector_overlap"),
        (vec![(0, round(8)), (3, round(5))], 6, "sector_overlap"),
        (vec![(0, round(3)), (1, bevel(2, 1))], 5, "post_cell_budget"),
        (vec![(1, bevel(0, 1))], 5, "sector_distance"),
        (vec![], 4, "sector_vertex"),
        (vec![(4, round(1))], 5, "sector_vertex"),
    ] {
        let before = (p.clone(), ops.clone());
        assert_eq!(
            extrude_corners(&p, &ops, &f, &q(1), cap).err(),
            Some(reason)
        );
        assert_eq!(before, (p.clone(), ops));
    }
    let p = [[0, 0], [4, 0], [5, 1], [0, 6]].map(|a| a.map(q));
    assert_eq!(
        extrude_corners(&p, &[(1, round(1))], &f, &q(1), 5).err(),
        Some("sector_angle")
    );
    assert_eq!(
        extrude_corners(&p, &[(1, bevel(1, 1))], &f, &q(1), 5).err(),
        Some("sector_irrational_length")
    );
}
