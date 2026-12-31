//! Independent polar form for four quadratic sides and arbitrary
//! inserted breaks. Check every homogeneous coefficient, including
//! reversed sides and the joins shared by four separate cells.
use super::*;

fn q(i: i64, j: i64) -> Q {
    Q::new(i.into(), j.into())
}

fn value(p: &[H], s: &Q, t: &Q, k: usize) -> Q {
    (Q::one() - s) * (Q::one() - t) * &p[0][k]
        + (s + t - s * t * q(2, 1)) * &p[1][k]
        + s * t * &p[2][k]
}

fn span(a: &Q, b: &Q, i: usize) -> [Q; 2] {
    match i {
        0 => [a.clone(), a.clone()],
        1 => [a.clone(), b.clone()],
        _ => [b.clone(), b.clone()],
    }
}

fn check(corners: [H; 4], mid: [H; 4]) {
    let unit = [Q::zero(), Q::one()];
    let parts: Vec<Part> = (0..4)
        .map(|k| {
            (
                vec![
                    corners[k].clone(),
                    mid[k].clone(),
                    corners[(k + 1) % 4].clone(),
                ],
                k,
                unit.clone(),
            )
        })
        .collect();
    let mut forced = Forced {
        breaks: std::array::from_fn(|_| unit.to_vec()),
        u: vec![Q::zero(), q(3, 8), Q::one()],
        v: vec![Q::zero(), q(2, 9), q(5, 6), Q::one()],
    };
    let patch = nets_forced(&parts, [0, 1, 2, 3], &unit, &forced).unwrap();
    let mut cells = patch.nets.iter();
    for u in forced.u.windows(2) {
        for v in forced.v.windows(2) {
            let (degree, net) = cells.next().unwrap();
            assert_eq!(degree, &[2, 2]);
            for i in 0..=2 {
                for j in 0..=2 {
                    let [s, t] = span(&u[0], &u[1], i);
                    let [l, r] = span(&v[0], &v[1], j);
                    let x = (&s + &t) / q(2, 1);
                    let y = (&l + &r) / q(2, 1);
                    for k in 0..3 {
                        let (u0, v0) = (Q::one() - &x, Q::one() - &y);
                        let chord = &corners[0][k] * &u0 * &v0
                            + &corners[1][k] * &x * &v0
                            + &corners[2][k] * &x * &y
                            + &corners[3][k] * &u0 * &y;
                        let actual = &net[i * 3 + j][k];
                        let direct = value(&parts[0].0, &s, &t, k) * &v0
                            + value(&parts[1].0, &l, &r, k) * &x
                            + value(&parts[2].0, &(Q::one() - &s), &(Q::one() - &t), k) * &y
                            + value(&parts[3].0, &(Q::one() - &l), &(Q::one() - &r), k) * &u0
                            - chord;
                        assert_eq!(actual, &direct);
                    }
                }
            }
        }
    }
    assert!(cells.next().is_none());
    let mut negative = parts;
    for p in &mut negative {
        p.0[1][2] = q(1, 8);
    }
    forced.u = unit.to_vec();
    forced.v = unit.to_vec();
    assert!(matches!(
        nets_forced(&negative, [0, 1, 2, 3], &unit, &forced),
        Err("section_patches_nonpositive_weight")
    ));
}

#[test]
fn inserted_cells_preserve_the_exact_coons_tensor() {
    let mut seed = 20261231_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 23) as i64
    };
    for _ in 0..50 {
        let w = next() + 10;
        let h = next() + 9;
        let controls = [[0, 0], [w, 0], [w, h], [0, h]];
        let z = next() + 3;
        let (dx, dy) = (next() - 12, next() - 11);
        let mid = std::array::from_fn(|i| {
            let a = controls[i];
            let b = controls[(i + 1) % 4];
            [
                q(a[0] + b[0] + next() - 11, 2),
                q(a[1] + b[1] + next() - 11, 2),
                Q::one() + q(next(), 32),
            ]
        });
        let corners = controls.map(|[x, y]| [q(x, 1), q(y, 1), Q::one()]);
        check(corners.clone(), mid.clone());
        let turn = |[x, y, w]: H| [-q(z, 1) * y + q(dx, 1) * &w, q(z, 1) * x + q(dy, 1) * &w, w];
        check(corners.map(turn), mid.map(turn));
    }
}
