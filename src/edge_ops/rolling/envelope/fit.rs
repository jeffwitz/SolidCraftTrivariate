//! Interpolation proposes a branch. Only the subsequent uniform residual
//! bound, against the same isolated solutions, can admit the proposal.
use super::super::support::Jet;
use super::*;
use crate::exact::{
    polynomial::{bernstein_to_power, sqrt_enclosure},
    spline_tensor::interpolate_line,
};

fn dot(a: &[Q; 3], b: &[Q; 3], g: &[Q; 3]) -> Q {
    (0..3).map(|k| &a[k] * &b[k] * &g[k]).sum()
}

// Coefficients in the two exact support tangents. Use the closest
// tangent vector to the weighted middle-control displacement.
fn direction(j: &Jet, target: &[Q; 3]) -> Result<[Q; 2]> {
    let (a, b) = (&j.u, &j.v);
    let at = |x: &V| from_fn(|i| x[i].0.clone());
    let (a, b) = (at(a), at(b));
    let g = &j.metric;
    let (aa, ab, bb) = (dot(&a, &a, g), dot(&a, &b, g), dot(&b, &b, g));
    let (x, y) = (dot(&a, target, g), dot(&b, target, g));
    let det = &aa * &bb - &ab * &ab;
    if !det.is_positive() {
        return Err("degenerate tangent frame");
    }
    Ok([(&bb * &x - &ab * &y) / &det, (&aa * y - ab * x) / det])
}
fn sample(s: &Setup, u: Q) -> Result<[Q; 11]> {
    let u = I::point(u);
    let (x, _) = s.pair.seed(&u)?;
    let v = x.clone().map(I::point);
    let a = s.pair.a.jet([&u, &v[0]])?;
    let b = s.pair.b.jet([&v[1], &v[2]])?;
    let mid = from_fn(|i| (&a.p[i].0 + &b.p[i].0) / int(2) - &x[3 + i]);
    let w = sqrt_enclosure(&dot(&mid, &mid, &s.frame.metric), 48)?.1;
    if w.is_zero() {
        return Err("antipodal contacts");
    }
    let tangent = |j: &Jet| direction(j, &from_fn(|i| &mid[i] / &w - &w * (&j.p[i].0 - &x[3 + i])));
    let [a0, a1] = tangent(&a)?;
    let [b0, b1] = tangent(&b)?;
    let [v, s, t, cx, cy, cz] = x;
    Ok([v, s, t, cx, cy, cz, w, a0, a1, b0, b1])
}

pub(super) fn model(s: &Setup, degree: usize, section: bool) -> Result<Model> {
    if !(1..=crate::exact::spline::MAX_DEGREE).contains(&degree) {
        return Err("invalid rolling fit order");
    }
    let samples = (0..=degree)
        .map(|i| sample(s, &s.lo + (&s.hi - &s.lo) * Q::new(i.into(), degree.into())))
        .collect::<Result<Vec<_>>>()?;
    let net = interpolate_line(&samples)?;
    let factor = denominator(s, section, 1);
    project(
        s,
        &net.iter().map(|h| rounded(h, &factor)).collect::<Vec<_>>(),
    )
}

type Sample = [Q; 11];
// Curved polynomial trims multiply station denominators through several
// powers. Align proposal units with the actual span ends to avoid a second
// independent denominator. This never changes the source or proof budget.
fn denominator(s: &Setup, section: bool, spans: usize) -> Q {
    use num_integer::Integer;
    if section
        && s.pair
            .a
            .net
            .shape
            .iter()
            .chain(&s.pair.b.net.shape)
            .any(|&n| n > 2)
    {
        let step = (&s.hi - &s.lo) / Q::from_integer(spans.into());
        let base = s.lo.denom().lcm(step.denom());
        let shift = 25u64.saturating_sub(base.bits());
        return Q::from_integer(base << shift);
    }
    Q::from_integer((1_u64 << 29).into())
}
fn rounded(p: &Sample, factor: &Q) -> Sample {
    from_fn(|k| (&p[k] * factor).round() / factor)
}

pub(super) fn project(s: &Setup, net: &[Sample]) -> Result<Model> {
    let field =
        |k: usize| bernstein_to_power(&net.iter().map(|p| p[k].clone()).collect::<Vec<_>>());
    let x: [P; 6] = from_fn(field);
    let w = field(6);
    let u = vec![s.lo.clone(), &s.hi - &s.lo];
    let a = Rail::new(&s.pair.a, [&u, &x[0]], field(7), field(8))?;
    let b = Rail::new(&s.pair.b, [&x[1], &x[2]], field(9), field(10))?;
    Ok(Model {
        x,
        w,
        rails: [a, b],
    })
}

// Local quadratic interpolation proposes a middle pole per span. Share
// the average of adjacent *rounded* middle poles at every internal knot.
// Uniform spacing makes both one-sided derivatives identical exactly.
pub(super) fn quadratic(s: &Setup, spans: usize) -> Result<Vec<[Sample; 3]>> {
    let samples = (0..=2 * spans)
        .map(|i| {
            sample(
                s,
                &s.lo + (&s.hi - &s.lo) * Q::new(i.into(), (2 * spans).into()),
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let factor = denominator(s, true, spans);
    let mid: Vec<Sample> = samples
        .windows(3)
        .step_by(2)
        .map(|a| {
            rounded(
                &from_fn(|k| int(2) * &a[1][k] - (&a[0][k] + &a[2][k]) / int(2)),
                &factor,
            )
        })
        .collect();
    let end = |i: usize| {
        if i == 0 || i == spans {
            rounded(&samples[2 * i], &factor)
        } else {
            from_fn(|k| (&mid[i - 1][k] + &mid[i][k]) / int(2))
        }
    };
    Ok((0..spans)
        .map(|i| [end(i), mid[i].clone(), end(i + 1)])
        .collect())
}
