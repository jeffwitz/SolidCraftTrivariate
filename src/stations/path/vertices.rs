//! Replace corners of a rational polyline by tangent circles. An exact
//! length and an exact unit turn direction are required, not sampled.
use super::*;
use crate::exact::polynomial::rational_sqrt;
fn direction(d: Point3) -> Result<(Point3, Q)> {
    let l = rational_sqrt(&dot3_q(&d, &d))
        .filter(Signed::is_positive)
        .ok_or("path requires nonzero rational lengths and sines")?;
    Ok((d.map(|v| v / &l), l))
}
/// Points include both endpoints. Each interior point supplies one radius.
/// The first point and the initial tangent must agree with the frame.
pub fn filleted_path(frame: &Frame, points: &[Point3], radii: &[Q]) -> Result<Vec<Step>> {
    frame.validate()?;
    if points.len() != radii.len() + 2 || points[0] != frame.origin {
        return Err("ambiguous polyline path".into());
    }
    let mut steps = vec![];
    let mut axes = frame.axes.clone();
    let mut prev = Q::zero();
    for (i, leg) in points.windows(2).enumerate() {
        let (a, len) = direction(difference(&leg[1], &leg[0]))?;
        if a != axes[2] {
            return Err("nontangent initial frame".into());
        }
        let Some(radius) = radii.get(i) else {
            if len <= prev {
                return Err("insufficient final leg".into());
            }
            steps.push(Step::Line(len - prev));
            break;
        };
        let (b, _) = direction(difference(&points[i + 2], &leg[1]))?;
        let cos = dot3_q(&a, &b);
        if cos.is_negative() || !radius.is_positive() {
            return Err("corner requires a positive radius and turn at most a quadrant".into());
        }
        let (v, sin) = direction(from_fn(|k| &b[k] - &a[k] * &cos))?;
        let t = &sin / (Q::one() + &cos);
        let cut = radius * &t;
        if len <= &prev + &cut {
            return Err("overlapping path setbacks".into());
        }
        let normal = from_fn(|k| dot3_q(&axes[k], &v));
        for (e, m) in axes[..2].iter_mut().zip(&normal) {
            for k in 0..3 {
                e[k] -= m * ((Q::one() - &cos) * &v[k] + &sin * &a[k]);
            }
        }
        axes[2] = b;
        steps.push(Step::Line(len - prev - &cut));
        steps.push(Step::Arc {
            normal,
            radius: radius.clone(),
            half_tan: t,
        });
        prev = cut;
    }
    Ok(steps)
}
