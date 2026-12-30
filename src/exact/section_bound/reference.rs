//! Independent coefficient oracle. Retain the former rational Bernstein
//! product path here to check the sparse monomial computation exactly.
use super::*;
use crate::exact::tensor_jacobian::{self as jac, TensorBernstein as B};
use num_traits::One;

fn columns<C: Coefficient + Copy>([a, b]: [usize; 2], h: &[[C; 4]]) -> Result<[B; 4]> {
    let derivative = |axis, k| {
        let (d, v) = jac::homogeneous_coordinate_derivative_numerator([a, b, 0], h, k, axis)?;
        B::new(d, v)
    };
    Ok([
        derivative(0, 0)?,
        derivative(0, 1)?,
        derivative(1, 0)?,
        derivative(1, 1)?,
    ])
}

/// Squared lengths and signed area in one common Bernstein basis.
fn metrics([x, y, u, v]: &[B; 4]) -> Result<[B; 3]> {
    let mut det = x.product(v)?;
    det.add_signed(&y.product(u)?, -1)?;
    // Multiply by the constant one represented at the missing degrees.
    let mut f = x.product(x)?;
    f.add_signed(&y.product(y)?, 1)?;
    let mut g = u.product(u)?;
    g.add_signed(&v.product(v)?, 1)?;
    Ok([
        f.product(&B::new([2, 0, 0], vec![Q::one(); 3])?)?,
        g.product(&B::new([0, 2, 0], vec![Q::one(); 3])?)?,
        det.product(&B::new([1, 1, 0], vec![Q::one(); 4])?)?,
    ])
}
fn weight_fourth<C: Coefficient + Copy>([a, b]: [usize; 2], h: &[[C; 4]]) -> Result<Net> {
    let w = B::new(
        [a, b, 0],
        h.iter().map(|p| Q::from_integer(p[3].into())).collect(),
    )?;
    let w2 = w.product(&w)?;
    Ok(Net::from(([4 * a, 4 * b, 0], w2.product(&w2)?.values)))
}
fn polynomials<C: crate::exact::vector::Coefficient + Copy>(
    [a, b]: [usize; 2],
    h: &[[C; 4]],
) -> Result<[Net; 5]> {
    let xy = columns([a, b], h)?;
    let [f, g, d] = metrics(&xy)?;
    let [x, y, u, v] = xy;
    let mut s = x.product(&u)?;
    s.add_signed(&y.product(&v)?, 1)?;
    let s = s.product(&B::new([1, 1, 0], vec![Q::one(); 4])?)?;
    let net = |p: B| Net::from(([4 * a, 4 * b, 0], p.values));
    Ok([net(f), net(g), net(s), net(d), weight_fourth([a, b], h)?])
}

fn check(a: &Net, b: &Net) {
    assert_eq!(a.coeff.len(), b.coeff.len());
    for (u, v) in a.coeff.iter().zip(&b.coeff) {
        assert_eq!(u * &b.scale, v * &a.scale);
    }
}

#[test]
fn planar_metric_matches_every_rational_coefficient_before_and_after_restriction() {
    let mut s = 0x9acb47f13_u64;
    let mut integer = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(s as i64)
    };
    for trial in 0..50 {
        let d = [1 + trial % 3, 1 + trial / 3 % 3];
        let count = (d[0] + 1) * (d[1] + 1);
        let mut h = Vec::new();
        for _ in 0..count {
            let w = if trial % 4 == 0 {
                1
            } else {
                integer().abs() + 1
            };
            let sign = if trial % 2 == 0 { 1 } else { -1 };
            let x = (integer() << 24) + i128::from(trial as u32) * w;
            let y = (integer() << 20) - w;
            let xy = if trial % 3 == 0 { [-y, x] } else { [x, y] };
            h.push([xy[0] * sign, xy[1], 0, w]);
        }
        let new = nets(d, &h).unwrap();
        let old = polynomials(d, &h).unwrap();
        for (lhs, rhs) in new.iter().zip(&old) {
            check(lhs, rhs);
            let (left, right) = lhs.half(trial % 2).unwrap();
            let (first, last) = rhs.half(trial % 2).unwrap();
            check(&left, &first);
            check(&right, &last);
        }
        for f in &new[..4] {
            let d = &new[4];
            let naive = f
                .coeff
                .iter()
                .zip(&d.coeff)
                .map(|(x, y)| Q::new(x * &d.scale, y * &f.scale))
                .max();
            assert_eq!(ratio(f, d), naive);
        }
    }
}

#[test]
fn malformed_planar_metrics_and_nonpositive_denominators_are_refused() {
    let mut c = [[0i64, 0, 0, 1]; 4];
    assert!(nets([1, 1], &c[..3]).is_err());
    assert!(nets([1, 0], &c[..2]).is_err());
    assert!(nets([usize::MAX, 1], &c).is_err());
    c[1][3] = 0;
    assert!(nets([1, 1], &c).is_err());
    let f = Net::from(([1, 0, 0], vec![Q::one(), Q::one()]));
    let d = Net::from(([1, 0, 0], vec![Q::one(), Q::zero()]));
    assert!(ratio(&f, &d).is_none());
}
