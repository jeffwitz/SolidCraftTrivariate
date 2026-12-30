//! A rational direction can be exact even when the unit vector is not.
//! Propose rational offsets, then certify their distances to the ideal
//! intersection of the three support planes, including oblique end trims.
use super::*;

pub(super) fn direction(v: Point3) -> Result<Point3> {
    let square = dot(&v, &v);
    if square.is_one() {
        return Ok(v);
    }
    if square.is_zero() {
        return Err("degenerate support direction");
    }
    // Proposal precision only. Insufficient precision fails the exact
    // residual test below, also for nearly parallel end planes.
    let upper = crate::exact::polynomial::sqrt_enclosure(&square, 34)?.1;
    Ok(mul(&v, &upper.recip()))
}

/// Least-norm vector with u·m = u·u and v·m = v·v. Two walls at a
/// mitre need not meet at right angles to each other.
pub(super) fn meet(u: &Point3, v: &Point3) -> Result<Point3> {
    let (a, b, c) = (dot(u, u), dot(v, v), dot(u, v));
    if c.is_zero() {
        return Ok(add(u, v));
    }
    let d = &a * &b - &c * &c;
    if !d.is_positive() {
        return Err("parallel mitre planes");
    }
    Ok(add(
        &mul(u, &(&b * (&a - &c) / &d)),
        &mul(v, &(&a * (&b - &c) / d)),
    ))
}

// |x - k sqrt(s)|^2 <= q, using only exact rationals. A wrong side is
// never accepted, even when the allowance exceeds the requested shift.
fn residual(x: Q, k: &Q, s: Q, q: Q) -> bool {
    if k.is_zero() {
        return x.is_zero();
    }
    if !(&x * k).is_positive() {
        return false;
    }
    let (a, b) = (&x * &x, k * k * s);
    let lhs = &a + &b - q;
    !lhs.is_positive() || &lhs * &lhs <= fraction(4, 1) * a * b
}

/// For A with the three plane normals as rows, the i-th column of
/// inv(A) is the corresponding cross product over det(A). Bound each
/// residual times that column by a third of the local allowance.
pub(super) fn certify(rows: [&Point3; 3], a: &Point3, b: &Point3, k: &Q, mitre: bool) -> Result<Q> {
    let budget = margin::allowance(&k.abs());
    let zero = Q::zero();
    let targets = [
        (k, &zero),
        (&zero, k),
        (&zero, if mitre { k } else { &zero }),
    ];
    let det = dot(rows[0], &cross(rows[1], rows[2]));
    if det.is_zero() {
        return Err("singular offset frame");
    }
    let allowance = &budget * &budget * &det * &det / fraction(9, 1);
    for (i, (u, v)) in targets.into_iter().enumerate() {
        let g = rows[i];
        let dual = cross(rows[(i + 1) % 3], rows[(i + 2) % 3]);
        let limit = &allowance / dot(&dual, &dual);
        let sq = dot(g, g);
        if !residual(dot(g, a), u, sq.clone(), limit.clone()) || !residual(dot(g, b), v, sq, limit)
        {
            return Err("finish offset cannot certify local profile tolerance");
        }
    }
    let limit = fraction(3, 1) * k * k;
    if dot(a, a) > limit || dot(b, b) > limit {
        return Err("finish offsets exceed the separation ball");
    }
    Ok(budget)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn oblique_trim_requires_a_bounded_intersection_not_only_a_short_normal() {
        let v = |a, b, c| [a, b, c].map(|i| fraction(i, 1));
        let n = v(0, 0, 1);
        let b = v(1, 1, 0);
        let end = v(1, -1, 0);
        let approx = direction(b.clone()).unwrap();
        let k = Q::one();
        let budget = certify([&n, &b, &end], &n, &approx, &k, false).unwrap();
        let stretched = mul(&approx, &(&k + fraction(2, 1) * budget));
        assert!(certify([&n, &b, &end], &n, &stretched, &k, false).is_err());
        assert!(certify([&n, &b, &b], &n, &approx, &k, false).is_err());
        // Correct projections onto the active planes, wrong terminal plane.
        let wrong = add(&approx, &end);
        assert!(certify([&n, &b, &end], &n, &wrong, &k, false).is_err());
    }
    #[test]
    fn both_sides_of_the_radical_and_zero_offset_are_checked() {
        let one = Q::one();
        let two = fraction(2, 1);
        let q = fraction(1, 100);
        for sign in [one.clone(), -one.clone()] {
            for n in [14, 15] {
                assert!(residual(
                    fraction(n, 10) * &sign,
                    &sign,
                    two.clone(),
                    q.clone()
                ));
            }
            for n in [-14, 13, 16] {
                assert!(!residual(
                    fraction(n, 10) * &sign,
                    &sign,
                    two.clone(),
                    q.clone()
                ));
            }
        }
        assert!(!residual(q.clone(), &Q::zero(), one, q));
    }
}
