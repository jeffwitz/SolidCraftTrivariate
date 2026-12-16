//! Two distinct radii on orthogonal stock edges. Parameter d is the
//! original affine depth. On [0,r] use the first round's actual depth
//! H=d²/(r Q), Q=1+(1-d/r)². Elsewhere H=d and Q=1.
use super::*;
use crate::exact::polynomial::{self as p, Polynomial};
use contour::q;

#[derive(Clone)]
pub(super) struct Segment {
    pub weight: Polynomial,
    pub depth: Polynomial,
    pub weighted_offset: Polynomial,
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

/// A second large denominator in the polynomial fit can exhaust the
/// integer gauge of the whole net. Fit the numerator X=Q*x directly,
/// sharing Q with the exact smaller round. A cubic numerator replaces
/// the product of a cubic and a quadratic.
fn numerator_jet(d: &Q, r: &Q, b: &Q, inner: bool, grid: &Q) -> Result<(Q, Q)> {
    let (x, slope) = sample(d, r, b, inner)?;
    let t = if inner { Q::one() - d / r } else { Q::zero() };
    let w = Q::one() + &t * &t;
    let dxw = &slope * &w - q(2) * &t * &x / r;
    // At d=r the affine depth speed is twice as large on the inner
    // side. Quantize one physical slope for both incident segments.
    let speed = if inner && d == r { q(2) } else { Q::one() };
    let snap = |value: &Q| -> Result<Q> {
        Ok(crate::exact::vector::compact_coordinate(
            &(value * grid),
            grid,
            &super::super::caps::approx(),
        )? / grid)
    };
    let y = if d == b { b.clone() } else { snap(&(x * w))? };
    Ok((y, snap(&(dxw * b / &speed))? * speed / b))
}

fn segment(a: &Q, z: &Q, r: &Q, b: &Q, grid: Option<&Q>) -> Result<Segment> {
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
    let jet = |d: &Q| match grid {
        Some(g) => numerator_jet(d, r, b, a.max(z) <= r, g),
        None => sample(d, r, b, a.max(z) <= r),
    };
    let (x0, m0) = jet(a)?;
    let (x1, m1) = jet(z)?;
    let row = [
        x0.clone(),
        &x0 + m0 * &delta / q(3),
        &x1 - m1 * &delta / q(3),
        x1.clone(),
    ];
    let x = p::bernstein_to_power(&row);
    let xw = if grid.is_some() {
        // Monotonicity is in physical space. W is positive. Multiply
        // by delta to cover both top and bottom traversal directions.
        let derivative = p::sub(
            &p::mul(&p::derivative(&x), &weight),
            &p::mul(&x, &p::derivative(&weight)),
        );
        let oriented = p::scale(&derivative, &delta);
        if p::power_to_bernstein(&oriented, p::degree(&oriented))?
            .iter()
            .any(Signed::is_negative)
        {
            return Err("unequal_round_nonmonotone");
        }
        x
    } else {
        if row.windows(2).any(|w| (&w[1] - &w[0]) * &delta < Q::zero()) {
            return Err("unequal_round_nonmonotone");
        }
        p::mul(&x, &weight)
    };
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
        weighted_offset: p::sub(&p::scale(&weight, b), &xw),
        weight,
        depth,
    })
}

impl Segment {
    fn restrict(&self, first: &Q, last: &Q) -> Result<Self> {
        let restrict = |f: &Polynomial| -> Result<_> {
            let row = p::power_to_bernstein(f, p::degree(f))?;
            Ok(p::bernstein_to_power(&p::restrict_bernstein(
                &row, first, last,
            )?))
        };
        Ok(Self {
            weight: restrict(&self.weight)?,
            depth: restrict(&self.depth)?,
            weighted_offset: restrict(&self.weighted_offset)?,
        })
    }
}

/// Fit once for the whole support. On a compact retry, any extra
/// parent knots restrict the common meridian exactly.
pub(super) struct Meridian {
    upper: bool,
    small: Q,
    large: Q,
    compact: bool,
    segments: BTreeMap<(Q, Q), Segment>,
}

impl Meridian {
    pub(super) fn new(upper: bool, r: &Q, b: &Q, compact: bool) -> Result<Self> {
        // Dyadic subdivisions share the same prime factors. Keep the
        // rounding of X and of the scaled slope within APPROX/8 each.
        // The polynomial residual, not this grid, certifies the fit.
        let grid = compact.then(|| super::dyadic_grid(&(q(4) / super::super::caps::approx())));
        let mut segments = BTreeMap::new();
        for (lo, hi) in [(Q::zero(), r.clone()), (r.clone(), b.clone())] {
            let mut todo = vec![(lo, hi, 0)];
            while let Some((a, z, level)) = todo.pop() {
                let key = if upper {
                    (z.clone(), a.clone())
                } else {
                    (a.clone(), z.clone())
                };
                if let Ok(piece) = segment(&key.0, &key.1, r, b, grid.as_ref()) {
                    segments.insert(key, piece);
                } else if level < 6 {
                    let m = (&a + &z) / q(2);
                    todo.push((a, m.clone(), level + 1));
                    todo.push((m, z, level + 1));
                } else {
                    return Err("unequal_round_bound");
                }
            }
        }
        Ok(Self {
            upper,
            small: r.clone(),
            large: b.clone(),
            compact,
            segments,
        })
    }

    pub(super) fn prepare(&self, mut e: Extrusion) -> Result<Extrusion> {
        let cap = e.z[usize::from(self.upper)].clone();
        for (a, z) in self.segments.keys() {
            let height = if self.upper { &cap - a } else { &cap + z };
            let k = e.w_of(&height);
            e = spans::split_at(e, &k)?;
        }
        Ok(e)
    }

    pub(super) fn segment(&self, a: &Q, z: &Q) -> Result<Segment> {
        if let Some(s) = self.segments.get(&(a.clone(), z.clone())) {
            return Ok(s.clone());
        }
        if !self.compact {
            // Preserve the original fit on already accepted histories.
            return segment(a, z, &self.small, &self.large, None);
        }
        for ((lo, hi), part) in &self.segments {
            if a.min(z) >= lo.min(hi) && a.max(z) <= lo.max(hi) {
                let length = hi - lo;
                return part.restrict(&((a - lo) / &length), &((z - lo) / &length));
            }
        }
        Err("unequal_round_missing_split")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::ToPrimitive;

    #[test]
    fn compact_meridians_follow_both_arcs_and_restrict_exactly() {
        let mut seed = 0xa11c_793e_fbe9_u64;
        for i in 0..52 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let scale = 1 + ((seed >> 17) % 5) as i64;
            let r = q(scale) / q(4);
            let b = &r * q(3 + ((seed >> 31) % 5) as i64) / q(2);
            let upper = i % 2 == 0;
            let profile = Meridian::new(upper, &r, &b, true).unwrap();
            let reverse = Meridian::new(!upper, &r, &b, true).unwrap();
            assert!(profile.segment(&q(0), &b).is_err());
            for ((a, z), s) in &profile.segments {
                let opposite = reverse.segment(z, a).unwrap();
                let mid = (a + z) / q(2);
                let half = profile.segment(a, &mid).unwrap();
                assert!(p::degree(&s.weighted_offset) <= 3);
                for k in 0..=8 {
                    let t = q(k) / q(8);
                    let depth = a + (z - a) * &t;
                    let den = p::evaluate(&s.weight, &t);
                    let h = p::evaluate(&s.depth, &t) / &den;
                    let offset = p::evaluate(&s.weighted_offset, &t) / &den;
                    assert_eq!(
                        offset,
                        p::evaluate(&opposite.weighted_offset, &(q(1) - &t))
                            / p::evaluate(&opposite.weight, &(q(1) - &t))
                    );
                    if k <= 4 {
                        let t2 = &t * q(2);
                        assert_eq!(
                            offset,
                            p::evaluate(&half.weighted_offset, &t2)
                                / p::evaluate(&half.weight, &t2)
                        );
                    }
                    if depth.is_zero() {
                        assert_eq!(offset, b);
                    }
                    if depth == b {
                        assert!(offset.is_zero());
                    }
                    // Independent check in physical coordinates. The
                    // production proof covers the complete interval.
                    let radius = b.to_f64().unwrap();
                    let height = h.to_f64().unwrap();
                    let ideal = radius - (height * (2.0 * radius - height)).sqrt();
                    assert!(
                        (offset.to_f64().unwrap() - ideal).abs() <= crate::tolerance::approx_mm()
                    );
                }
            }
        }
    }
}
