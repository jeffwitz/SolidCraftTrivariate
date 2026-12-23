//! Piecewise tangent paths, exact on rational input. Tangent and two
//! material axes are advanced together by a rotation in the bend plane.
mod rounded;
mod separate;
mod vertices;
use super::*;
use crate::exact::frame::difference;
pub use vertices::filleted_path;

#[derive(Clone, Debug)]
pub enum Step {
    Line(Q),
    /// A sketch endpoint with an explicit straight tangent constraint.
    LineTo(Point3),
    /// Direction towards the centre in the current material plane.
    /// Positive tangent of the half angle, at most one (a quadrant).
    Arc {
        normal: [Q; 2],
        radius: Q,
        half_tan: Q,
    },
}

const NET_OVERFLOW: &str = "rational homogeneous net exceeds i64";

fn rotation(f: &Frame, normal: &[Q; 2], r: &Q, t: &Q) -> Vec<Station> {
    let inward: Point3 = from_fn(|i| &normal[0] * &f.axes[0][i] + &normal[1] * &f.axes[1][i]);
    // Bernstein controls of (1-u², 2u, 1+u²), u = t * station.
    [
        [Q::one(), Q::zero(), Q::one()],
        [Q::one(), t.clone(), Q::one()],
        [Q::one() - t.pow(2), n(2) * t, Q::one() + t.pow(2)],
    ]
    .map(|[c, s, w]| {
        let delta: Point3 = from_fn(|i| (&w - &c) * &inward[i] + &s * &f.axes[2][i]);
        from_fn(|k| {
            let (j, i) = (k / 4, k % 4);
            match (j, i) {
                (2, 3) => w.clone(),
                (_, 3) => Q::zero(),
                (2, _) => &w * &f.origin[i] + r * &delta[i],
                _ => &w * &f.axes[j][i] - &normal[j] * &delta[i],
            }
        })
    })
    .into()
}

fn arc(
    section: &RegularSection,
    pose: &mut Frame,
    normal: &[Q; 2],
    r: &Q,
    t: &Q,
) -> Result<Segment> {
    if !(normal[0].pow(2) + normal[1].pow(2)).is_one()
        || !r.is_positive()
        || !t.is_positive()
        || t > &Q::one()
    {
        return Err("invalid radius, bend normal or half-angle tangent".into());
    }
    let values = section
        .unit_prism()
        .parents
        .iter()
        .flat_map(|p| p.controls.chunks_exact(2))
        .map(|pair| {
            let h = &pair[0];
            (&normal[0] * n(h[0]) + &normal[1] * n(h[1])) / n(h[3])
        });
    let limit = values.clone().max().unwrap();
    if r <= &limit {
        return Err(format!(
            "indeterminate: bend radius must exceed directional control support {limit} mm"
        ));
    }
    let speed = [
        n(2) * t * (r - limit) / (Q::one() + t.pow(2)),
        n(2) * t * (r - values.min().unwrap()),
    ];
    let columns = rotation(pose, normal, r, t);
    let end = &columns[2];
    let column = |k: usize| from_fn(|i| &end[4 * k + i] / &end[11]);
    let (a, b) = (column(0), column(1));
    pose.origin = column(2);
    pose.axes = [a.clone(), b.clone(), cross3_q(&a, &b)];
    pose.validate()?;
    Ok(Segment { columns, speed })
}

/// The exact polar inverse on each arc proves separation by every material
/// plane. Its adjacent neighbours stay on the opposite sides of the common
/// tangent-normal plane. Distant pairs require an independent separator.
pub fn sweep(
    section: &RegularSection,
    frame: &Frame,
    steps: &[Step],
    closed: bool,
) -> Result<Solid> {
    frame.validate()?;
    if steps.is_empty() || steps.len() > spline::MAX_EXTRACTED_CELLS {
        return Err("invalid station path length".into());
    }
    let mut pose = frame.clone();
    let mut parts = vec![];
    for (i, s) in steps.iter().enumerate() {
        let segment = match s {
            Step::Line(d) => rigid::straight(&mut pose, d.clone()),
            Step::LineTo(p) => {
                let delta = difference(p, &pose.origin);
                let d = dot3_q(&delta, &pose.axes[2]);
                if (0..3).any(|k| &pose.axes[2][k] * &d != delta[k]) {
                    return Err(format!("nontangent path join at {i}"));
                }
                rigid::straight(&mut pose, d)
            }
            Step::Arc {
                normal,
                radius,
                half_tan,
            } => arc(section, &mut pose, normal, radius, half_tan),
        }
        .map_err(|why| format!("segment {i}: {why}"))?;
        parts.push(segment);
    }
    if closed && pose != *frame {
        return Err("closed path must return to the exact start pose".into());
    }
    separate::prove(section, frame, &parts, closed)?;
    match store::lift(section, &parts, closed) {
        Err(e) if !closed && parts.len() > 1 && e == NET_OVERFLOW => {
            rounded::compile(section, frame, parts)
        }
        r => r,
    }
}
