//! A positive polynomial denominator for a non-square planar hodograph.
//! Work in local Bezier coordinates on the entire closed span.
use super::*;
use crate::{
    exact::polynomial::{self as poly, Polynomial as Poly},
    tolerance::{APPROX, COLUMN_RELATIVE},
};

fn relative_limit(radius: &Q) -> Q {
    (q(COLUMN_RELATIVE.numerator.into()) / q(COLUMN_RELATIVE.denominator.into()))
        .min(q(APPROX.numerator.into()) / q(APPROX.denominator.into()) / radius)
}

fn positive(v: &Poly) -> bool {
    poly::power_to_bernstein(v, poly::degree(v)).is_ok_and(|c| c.iter().all(Signed::is_positive))
}

// An endpoint interpolation of sqrt(A) with exact first derivatives.
// A single Newton correction at the midpoint changes neither endpoint
// jet. Round that correction on a relative grid to control bit growth.
// Acceptance only depends on the subsequent exact whole-span test.
fn candidate(a: &Poly, eps: &Q) -> Result<Poly> {
    use poly::{add, bernstein_to_power, derivative, evaluate, scale};
    let jet = |x: Q| -> Result<(Q, Q)> {
        let r = rational_sqrt(&evaluate(a, &x))
            .filter(Signed::is_positive)
            .ok_or("expected exact regular endpoint speeds")?;
        let delta = evaluate(&derivative(a), &x) / (q(6) * &r);
        Ok((r, delta))
    };
    let (b, d) = jet(q(0))?;
    let (c, e) = jet(q(1))?;
    let h = bernstein_to_power(&[b.clone(), &b + d, &c - e, c.clone()]);
    let mid = q(1) / q(2);
    let v = evaluate(&h, &mid);
    require(v.is_positive(), "nonpositive length interpolant")?;
    let delta = q(8) * (evaluate(a, &mid) - &v * &v) / v;
    let unit = b.min(c) * eps;
    let correction = (delta / &unit).round() * unit;
    let bubble = vec![q(0), q(0), q(1), -q(2), q(1)];
    Ok(add(&h, &scale(&bubble, &correction)))
}

// (1-eps)^2 H^2 < D.D < (1+eps)^2 H^2 suffices for the
// relative error of the displacement vector D_perp/H. A positive
// lower bound for both ideal and actual curvature reach is checked
// separately, without taking any irrational square roots.
pub(super) fn speed(x: &Poly, y: &Poly, radius: &Q, turn: &Poly) -> Result<Poly> {
    use poly::{add, mul, scale, sub};
    let a = add(&mul(x, x), &mul(y, y));
    let eps = relative_limit(radius);
    let h = candidate(&a, &eps)?;
    let square = mul(&h, &h);
    let limit = |s: Q| scale(&square, &(&s * &s));
    require(
        positive(&h)
            && positive(&sub(&a, &limit(q(1) - &eps)))
            && positive(&sub(&limit(q(1) + &eps), &a)),
        "normal deviation not certified over complete span",
    )?;
    require(
        positive(&sub(&scale(&mul(&a, &h), &(q(1) - eps)), turn)),
        "unproven bounded curvature clearance",
    )?;
    Ok(h)
}

pub(super) fn mark(
    out: &mut WideNurbsBody,
    op: &str,
    ids: &BTreeSet<String>,
    radius: &Q,
) -> Result<()> {
    for f in &mut out.boundary_regions {
        if ids.contains(&f.region.parent_id)
            && f.lineage.field("operation_id").and_then(Json::text) == Ok(op)
        {
            let Json::Object(ref mut data) = f.metadata else {
                return Err("missing finish metadata");
            };
            let relative = relative_limit(radius);
            data.insert("approximation".into(),object([
                ("method",Json::String("Bernstein enclosure of squared normal length with Hermite endpoint jets".into())),
                ("domain",Json::String("all closed meridian and rail spans of this region".into())),
                ("relative_to_local_radius",Json::String(relative.to_string())),
                ("maximum_deviation_mm",Json::String((relative*radius).to_string())),
            ]));
        }
    }
    Ok(())
}
