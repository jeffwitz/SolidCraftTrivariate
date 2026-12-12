//! Two distinct radii on orthogonal stock edges. Parameter d is the
//! original affine depth. On [0,r] use the first round's actual depth
//! H=d²/(r Q), Q=1+(1-d/r)². Elsewhere H=d and Q=1.
use super::*;
use crate::exact::polynomial::{self as p, Polynomial};
use contour::q;

pub(super) struct Segment {
    pub weight: Polynomial,
    pub depth: Polynomial,
    pub offset: Polynomial,
}

fn sample(d: &Q, r: &Q, b: &Q, inner: bool) -> Result<(Q, Q)> {
    if d.is_zero() {
        return Ok((Q::zero(), p::sqrt_enclosure(&(b / r), 24)?.0));
    }
    let (h, dh) = if inner {
        let t = Q::one() - d / r;
        let w = Q::one() + &t * &t;
        (d * d / (r * &w), q(2) * (Q::one() - &t * &t) / (&w * &w))
    } else {
        (d.clone(), Q::one())
    };
    let x = if d == b {
        b.clone()
    } else {
        p::sqrt_enclosure(&(&h * (q(2) * b - &h)), 24)?.0
    };
    if x.is_zero() {
        return Err("unequal_round_precision");
    }
    let slope = ((&dh * (b - h) / &x) * q(1 << 24)).round() / q(1 << 24);
    Ok((x, slope))
}

pub(super) fn segment(a: &Q, z: &Q, r: &Q, b: &Q) -> Result<Segment> {
    let delta = z - a;
    let d = vec![a.clone(), delta.clone()];
    let (weight, depth) = if a.max(z) <= r {
        let t = p::sub(&vec![Q::one()], &p::scale(&d, &r.recip()));
        (
            p::add(&vec![Q::one()], &p::mul(&t, &t)),
            p::scale(&p::mul(&d, &d), &r.recip()),
        )
    } else if a.min(z) >= r {
        (vec![Q::one()], d)
    } else {
        return Err("unequal_round_missing_split");
    };
    let (x0, m0) = sample(a, r, b, a.max(z) <= r)?;
    let (x1, m1) = sample(z, r, b, a.max(z) <= r)?;
    let row = [
        x0.clone(),
        &x0 + m0 * &delta / q(3),
        &x1 - m1 * &delta / q(3),
        x1.clone(),
    ];
    if row.windows(2).any(|w| (&w[1] - &w[0]) * &delta < Q::zero()) {
        return Err("unequal_round_nonmonotone");
    }
    let x = p::bernstein_to_power(&row);
    let xw = p::mul(&x, &weight);
    // |x²-H(2b-H)| <= eps*x implies |x-sqrt(H(2b-H))| <= eps,
    // including the shared zero by continuity. All bounds are rational.
    let residual = p::sub(
        &p::mul(&xw, &xw),
        &p::mul(&depth, &p::sub(&p::scale(&weight, &(q(2) * b)), &depth)),
    );
    let bound = p::scale(&p::mul(&xw, &weight), &super::super::caps::approx());
    for c in [p::add(&bound, &residual), p::sub(&bound, &residual)] {
        if p::power_to_bernstein(&c, p::degree(&c))?
            .iter()
            .any(Signed::is_negative)
        {
            return Err("unequal_round_bound");
        }
    }
    Ok(Segment {
        weight,
        depth,
        offset: p::sub(&vec![b.clone()], &x),
    })
}

pub(super) fn prepare(mut e: Extrusion, upper: bool, r: &Q, b: &Q) -> Result<Extrusion> {
    let cap = e.z[usize::from(upper)].clone();
    let w = |d: &Q| if upper { &cap - d } else { &cap + d };
    for (lo, hi) in [(Q::zero(), r.clone()), (r.clone(), b.clone())] {
        let mut todo = vec![(lo, hi, 0)];
        while let Some((a, z, level)) = todo.pop() {
            if segment(&a, &z, r, b).is_ok() {
                let k = e.w_of(&w(&z));
                e = spans::split_at(e, &k)?;
            } else if level < 6 {
                let m = (&a + &z) / q(2);
                todo.push((a, m.clone(), level + 1));
                todo.push((m, z, level + 1));
            } else {
                return Err("unequal_round_bound");
            }
        }
    }
    Ok(e)
}
