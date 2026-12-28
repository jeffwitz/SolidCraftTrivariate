//! Exact moving normals on prismatic strips with a rational unit field.
//! A common polynomial multiplier changes the gauge of a whole parent.
use super::*;
use crate::{
    edge_ops::{
        curves::RationalBezierSpan,
        offset::{certified_speed, planar_hodograph_polynomials},
    },
    exact::{
        bezier::multiply_polynomial,
        polynomial::{self as poly, Polynomial as Poly},
        spline::{SplineError, MAX_DEGREE},
        spline_tensor,
    },
};
use std::sync::Arc;

type Rail = BTreeMap<usize, [Q; 3]>;
pub(super) type Rails = BTreeMap<String, Arc<Rail>>;

pub(super) fn needed(body: &WideNurbsBody, sides: &Sides) -> bool {
    body.parents
        .iter()
        .any(|p| sides.get(&p.id).is_some_and(|s| p.degrees[1 - s.axis] > 2))
}

// Only request the moving frame for a quadratic when the primitive
// classifier encounters a genuine noncircular conic on that strip.
fn noncircular(p: &Parent, face: Side, e: &Edit) -> bool {
    let ids = face.indices(p, false);
    ids.windows(3).step_by(2).any(|w| {
        let v: [H; 3] = std::array::from_fn(|i| e.frame.xy(p.controls[w[i] * p.shape[2]]));
        let [a, b, c] = v.each_ref().map(affine);
        (&b[0] - &a[0]) * (&c[1] - &a[1]) != (&c[0] - &a[0]) * (&b[1] - &a[1])
            && exact_circle(&v).is_none()
    })
}

pub(super) fn sweep(
    body: &WideNurbsBody,
    floor: &str,
    op: &str,
    mut e: Edit,
    heights: &BTreeMap<String, [Q; 2]>,
    sides: &Sides,
    law: Option<&Profile>,
) -> Result<WideNurbsBody> {
    let mut lifted = body.clone();
    let mut bounded_ids = BTreeSet::new();
    for p in &mut lifted.parents {
        let Some(&face) = sides.get(&p.id) else {
            continue;
        };
        let d = p.degrees[1 - face.axis];
        if d <= 2 && !(d == 2 && law.is_some_and(|l| l.bounded) && noncircular(p, face, &e)) {
            continue;
        }
        let (replacement, rail, approx) = lift(p, face, &e, law)?;
        if approx {
            bounded_ids.insert(p.id.clone());
        }
        e.frames.insert(p.id.clone(), Arc::new(rail));
        *p = replacement;
    }
    lifted.validate_structure()?;
    lifted.validate_interface_orientation()?;
    let corners = continuation(&lifted, &e, sides, heights)?;
    let mut result = paired(&lifted, floor, op, &e, heights, sides, &corners, law)?;
    bounded::mark(&mut result, op, &bounded_ids, &e.radius)?;
    Ok(result)
}

struct Span {
    approx: bool,
    speed: Poly,
    // normal x, normal y, speed, each multiplied by the radius numerator
    shift: [Poly; 3],
}

// With D=(X'W-XW',Y'W-YW') and S²=D·D, the curvature is
// W² det(D,D') / S³. Require 1-r*kappa>0 throughout the strip.
fn span(
    e: &Edit,
    points: &[[i128; 4]],
    law: Option<&Profile>,
    side: i128,
    weight: &Q,
) -> Result<Span> {
    use poly::{degree, derivative, mul, scale, sub};
    let controls = points
        .iter()
        .map(|h| [h[e.frame.axes[0]], h[e.frame.axes[1]], 0, h[3]])
        .collect();
    let src = RationalBezierSpan {
        degree: points.len() - 1,
        controls,
    };
    let (_, _, w, x, y) =
        planar_hodograph_polynomials(&src).map_err(|_| "invalid rail hodograph")?;
    let numerator = match law {
        Some(profile) if profile.eased => {
            let r = profile.hermite(
                e,
                &e.frame.xy(points[0]),
                &e.frame.xy(points[points.len() - 1]),
            );
            mul(&w, &poly::bernstein_to_power(&r))
        }
        _ => poly::bernstein_to_power(
            &points
                .iter()
                .map(|&c| {
                    let h = e.frame.xy(c);
                    &h[2] * law.map_or_else(|| e.radius.clone(), |law| law.at(e, &h))
                })
                .collect::<Vec<_>>(),
        ),
    };
    let cross = sub(&mul(&x, &derivative(&y)), &mul(&y, &derivative(&x)));
    let turn = scale(&mul(&mul(&w, &numerator), &cross), &q(side));
    let (speed, approx) = match certified_speed(&x, &y) {
        Ok((speed, _)) => {
            let reach = sub(&mul(&mul(&speed, &speed), &speed), &turn);
            require(
                poly::power_to_bernstein(&reach, degree(&reach))?
                    .iter()
                    .all(Signed::is_positive),
                "unproven rail curvature clearance",
            )?;
            (speed, false)
        }
        Err(_) if law.is_some_and(|l| l.bounded) => {
            (bounded::speed(&x, &y, &e.radius, &turn)?, true)
        }
        Err(_) => return Err("no exact positive rational normal on the rail"),
    };
    // Adjacent spans must share their endpoint weight even when their
    // parametric speeds differ.
    let factor = weight / &speed[0];
    let speed = scale(&speed, &factor);
    let shift = [
        scale(&y, &(-q(side) * &factor)),
        scale(&x, &(q(side) * factor)),
        speed.clone(),
    ]
    .map(|v| mul(&v, &numerator));
    Ok(Span {
        speed,
        shift,
        approx,
    })
}

fn lift(p: &Parent, face: Side, e: &Edit, law: Option<&Profile>) -> Result<(Parent, Rail, bool)> {
    let axis = 1 - face.axis;
    let d = p.degrees[axis];
    let k = &p.knots[axis];
    let mut ids = face.indices(p, e.frame.z(p.controls[p.shape[2] - 1]) == e.top);
    let sign = if ids[0] < ids[1] { 1 } else { -1 };
    ids.sort_unstable();
    require(
        k[d + 1..k.len() - d - 1]
            .chunks(d)
            .all(|c| c.len() == d && c.iter().all(|x| *x == c[0])),
        "expected Bezier extraction along the rail",
    )?;
    let mut weight = q(1);
    let mut spans = Vec::new();
    for i in (0..ids.len() - 1).step_by(d) {
        let points: Vec<_> = ids[i..=i + d]
            .iter()
            .map(|i| p.controls[i * p.shape[2]])
            .collect();
        let section = span(e, &points, law, sign, &weight)?;
        weight = poly::evaluate(&section.speed, &q(1));
        spans.push(section);
    }
    let n = spans
        .iter()
        .map(|s| {
            s.shift
                .iter()
                .map(poly::degree)
                .fold(d + poly::degree(&s.speed), usize::max)
        })
        .max()
        .ok_or("no rail spans")?;
    require(n <= MAX_DEGREE, "normal exceeds degree budget")?;
    let net: Vec<_> = p.controls.iter().map(|c| c.map(q)).collect();
    let (shape, controls) = spline_tensor::map_axis(p.shape, &net, axis, |line| {
        let mut result = Vec::new();
        for (i, s) in spans.iter().enumerate() {
            let v = multiply_polynomial(&line[i * d..=i * d + d], &s.speed, n)
                .map_err(|_| SplineError::InvalidDegree)?;
            if i != 0 && result.pop().as_ref() != v.first() {
                return Err(SplineError::InvalidKnots);
            }
            result.extend(v);
        }
        Ok(result)
    })
    .map_err(|_| "inconsistent normal denominator")?;
    let mut knots = p.knots.clone();
    knots[axis] = vec![Ratio::zero(); n + 1];
    for i in 1..spans.len() {
        knots[axis].extend(std::iter::repeat_n(k[(i + 1) * d], n));
    }
    knots[axis].extend(std::iter::repeat_n(Ratio::one(), n + 1));
    let mut degrees = p.degrees;
    degrees[axis] = n;
    let parent = Parent::from_exact(p.id.clone(), degrees, knots, shape, &controls)
        .map_err(|_| "rational frame storage overflow")?;
    let rail = coefficients(&parent, face, &controls, &spans, n)?;
    Ok((parent, rail, spans.iter().any(|s| s.approx)))
}

fn coefficients(
    p: &Parent,
    face: Side,
    controls: &[Point],
    spans: &[Span],
    n: usize,
) -> Result<Rail> {
    let mut ids = face.indices(p, false);
    ids.sort_unstable();
    let mut result = Rail::new();
    for (j, s) in spans.iter().enumerate() {
        let [x, y, z] = s.shift.each_ref().map(|c| poly::power_to_bernstein(c, n));
        let (x, y, z) = (x?, y?, z?);
        for i in 0..=n {
            let id = ids[j * n + i];
            let h = id * p.shape[2];
            require(z[i].is_positive(), "nonpositive frame scale")?;
            let radius = &z[i] / &controls[h][3];
            let scale = q(p.controls[h][3]) / &z[i];
            let row = [&x[i] * &scale, &y[i] * scale, radius];
            require(
                result.insert(id, row.clone()).is_none_or(|old| old == row),
                "tangent break in rational wall",
            )?;
        }
    }
    Ok(result)
}
