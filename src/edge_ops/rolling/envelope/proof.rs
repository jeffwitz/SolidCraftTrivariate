//! Uniform a posteriori bound against the true two-surface rolling branch.
use super::super::isolate::Tube;
use super::*;
use crate::exact::polynomial::{degree, power_to_bernstein as bern, sqrt_enclosure};
use crate::tolerance::APPROX;

fn range(p: &P) -> Result<I> {
    let b = bern(p, degree(p))?;
    Ok(I::hull(b.iter()).outward())
}
fn positive(p: &P) -> Result<Q> {
    let low = range(p)?.0;
    if low.is_positive() {
        Ok(low)
    } else {
        Err("unproved positive section denominator")
    }
}
fn dot(a: &Curve, b: &Curve, g: &[Q; 3]) -> P {
    (0..3).fold(vec![Q::zero()], |x, k| {
        add(&x, &scale(&mul(&a[k], &b[k]), &g[k]))
    })
}
fn length(v: &[Q; 3], g: &[Q; 3]) -> Result<Q> {
    sqrt_enclosure(&(0..3).map(|k| &v[k] * &v[k] * &g[k]).sum(), 48).map(|x| x.1)
}
fn delta(m: &Model, r: &Rail) -> Curve {
    from_fn(|k| sub(&r.p[k], &mul(&m.x[k + 3], &r.d)))
}

// Compute the six residual numerators BEFORE bounding. Interval evaluation
// of two nearly coincident curves separately would destroy the cancellation.
fn residual(m: &Model, g: &[Q; 3]) -> Result<[Q; 6]> {
    let mut res = from_fn(|_| Q::zero());
    for (i, r) in m.rails.iter().enumerate() {
        let d = positive(&r.d)?;
        let q = &d * &d;
        let v = delta(m, r);
        res[3 * i] = range(&dot(&v, &r.du, g))?.abs_max() / (&q * &d);
        res[3 * i + 1] = range(&dot(&v, &r.dv, g))?.abs_max() / (&q * &d);
        res[3 * i + 2] = range(&sub(&dot(&v, &v, g), &mul(&r.d, &r.d)))?.abs_max() / (int(2) * q);
    }
    Ok(res)
}

fn errors(s: &Setup, t: &Tube, u: &I, res: &[Q; 6]) -> Result<(Q, Q)> {
    // Weighted contraction implies ||x - root|| <= ||M F(x)||/(1-q).
    let relative = (0..6)
        .map(|i| (0..6).map(|j| t.inverse[i][j].abs() * &res[j]).sum::<Q>() / &t.widths[i])
        .max()
        .unwrap()
        / (Q::one() - &t.contraction);
    let error = |i: usize| &relative * &t.widths[i];
    let g = &s.frame.metric;
    let c = length(&from_fn(|i| error(3 + i)), g)?;
    let a = s.pair.a.jet([u, &t.span[0]])?;
    let b = s.pair.b.jet([&t.span[1], &t.span[2]])?;
    let speed = |v: &V| length(&from_fn(|i| v[i].abs_max()), g);
    let rail = (speed(&a.v)? * error(0)).max(speed(&b.u)? * error(1) + speed(&b.v)? * error(2));
    Ok((rail, c))
}

// x is the fitted midpoint relative to the fitted center. The true
// weighted inner control, relative to the true center, is x*/|x*|.
fn surface_error(m: &Model, g: &[Q; 3], e: &Q, c: &Q) -> Result<Q> {
    let [a, b] = &m.rails;
    let denom = mul(&a.d, &b.d);
    let lower = positive(&denom)?;
    let x: Curve = from_fn(|k| {
        let p = add(&mul(&a.p[k], &b.d), &mul(&b.p[k], &a.d));
        sub(&scale(&p, &int(2).recip()), &mul(&denom, &m.x[3 + k]))
    });
    let lo = positive(&m.w)?;
    let hi = range(&m.w)?.1;
    let w = mul(&m.w, &denom);
    let eta = e + c;
    let eps =
        range(&sub(&mul(&w, &w), &dot(&x, &x, g)))?.abs_max() / (&lower * &lower * &lo) + &eta;
    if eps >= lo {
        return Err("unproved non-antipodal rolling section");
    }
    let mut worst = e.clone();
    for (i, r) in m.rails.iter().enumerate() {
        let d = delta(m, r);
        let mut defect = from_fn(|_| Q::zero());
        for k in 0..3 {
            let weighted = add(&r.tangent[k], &mul(&m.w, &mul(&d[k], &r.d)));
            let p = mul(&m.w, &mul(&weighted, &m.rails[1 - i].d));
            defect[k] = range(&sub(&p, &mul(&x[k], &r.d)))?.abs_max();
        }
        let center_control =
            length(&defect, g)? / (&lo * &lower * positive(&r.d)?) + &hi * c + (&eta + &eps) / &lo;
        // Elevate the ideal conic to cubic. The ideal point relative to
        // its center has length one, so the weight error costs at most eps.
        worst = worst.max((e + int(2) * (center_control + &eps)) / int(3));
    }
    Ok(worst / lo.min(Q::one()))
}

pub(super) fn certify(
    s: &Setup,
    m: &Model,
    pieces: usize,
    previous: &mut Option<[I; 6]>,
) -> Result<(Q, Q)> {
    let res = residual(m, &s.frame.metric)?;
    let controls =
        m.x.iter()
            .map(|p| bern(p, degree(p)))
            .collect::<Result<Vec<_>>>()?;

    let (mut contact, mut center) = (Q::zero(), Q::zero());
    let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into());
    for j in 0..pieces {
        let at = |i: usize| Q::new(i.into(), pieces.into());
        let station = |i| &s.lo + (&s.hi - &s.lo) * at(i);
        let u = I(station(j), station(j + 1));
        let tube = s.pair.isolate(&u, previous.as_ref())?;
        for (curve, domain) in controls.iter().zip(&tube.span) {
            let hull = poly::restrict_bernstein(curve, &at(j), &at(j + 1))?;
            if hull.iter().any(|v| v < &domain.0 || v > &domain.1) {
                return Err("fit leaves the certified solution box");
            }
        }
        let (e, c) = errors(s, &tube, &u, &res)?;
        contact = contact.max(e);
        center = center.max(c);
        if &contact * &s.frame.radius > limit {
            return Err("rolling trim exceeds distance budget");
        }
        *previous = Some(tube.right);
        enclose(
            &u,
            &s.pair,
            &s.others,
            &s.frame,
            tube.bounds,
            tube.contraction,
        )?;
    }
    let bound = surface_error(m, &s.frame.metric, &contact, &center)? * &s.frame.radius;
    if bound > limit {
        return Err("rolling envelope exceeds distance budget");
    }
    Ok((&contact * &s.frame.radius, bound))
}
