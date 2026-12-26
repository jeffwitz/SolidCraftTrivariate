//! Independent rational translations of cutting profiles, with a swept
//! certificate against every other operand. Never perturb endpoints alone.
use super::*;
use crate::{
    exact::{bezier, polynomial},
    tolerance::APPROX,
};
use curved_skeleton::Span;

fn distance2(a: &P, b: &P) -> Q {
    let v = planar::sub(a, b);
    planar::dot(&v, &v)
}
fn translate(net: &mut [[Q; 3]], delta: &P) {
    for h in net {
        let w = h[2].clone();
        for i in 0..2 {
            h[i] += &delta[i] * &w;
        }
    }
}

struct Line {
    a: P,
    b: P,
    v: P,
    len: Q,
}
impl Line {
    fn new(s: &Span) -> Result<Self> {
        let [p, q] = s.controls.as_slice() else {
            return Err("expected affine obstacle".into());
        };
        let (a, b) = (affine(p), affine(q));
        let v = planar::sub(&b, &a);
        let len = planar::dot(&v, &v);
        if p[2] != q[2] || len.is_zero() {
            return Err("invalid obstacle".into());
        }
        Ok(Self { a, b, v, len })
    }
    fn side(&self, h: &[Q; 3]) -> Q {
        planar::orient(&self.a, &self.b, &affine(h)) * &h[2]
    }
    fn projection(&self, p: &P) -> Q {
        planar::dot(&planar::sub(p, &self.a), &self.v) / &self.len
    }
    fn normal_shift(&self, p: P) -> P {
        planar::sub(&planar::lerp(&self.a, &self.b, &self.projection(&p)), &p)
    }
}

// Opposite nonzero endpoint signs imply a unique simple root on a
// quadratic. Enclose it on the source clock, without floating comparisons.
fn bracket(line: &Line, net: &[[Q; 3]]) -> Result<[Q; 2]> {
    if net.len() != 3 || line.side(&net[0]) * line.side(&net[2]) >= Q::zero() {
        return Err("unproved simple crossing".into());
    }
    let sign = line.side(&net[0]).is_positive();
    let [mut a, mut b] = unit();
    for _ in 0..48 {
        let mid = (&a + &b) / Q::from_integer(2.into());
        if line.side(&bezier::evaluate(net, &mid)).is_positive() == sign {
            a = mid
        } else {
            b = mid
        }
    }
    Ok([a, b])
}

fn clear(line: &Line, sweep: &[[Q; 3]]) -> bool {
    let points: Vec<_> = sweep.iter().map(affine).collect();
    (0..2).any(|i| {
        points.iter().all(|p| p[i] < line.a[i] && p[i] < line.b[i])
            || points.iter().all(|p| p[i] > line.a[i] && p[i] > line.b[i])
    }) || sweep.iter().all(|p| line.side(p).is_positive())
        || sweep.iter().all(|p| line.side(p).is_negative())
}

// A linear homotopy of the signed numerator keeps both endpoint
// signs. Its unique zero stays in the joint bracket. Restrict BOTH
// nets there and bound the whole swept hull, including the trim tails.
fn certify_pair(line: &Line, s: &Span, delta: &P, limit: &Q) -> Result<Option<Q>> {
    let net = &s.controls;
    let mut shifted = net.clone();
    translate(&mut shifted, delta);
    let sweep = [net.as_slice(), shifted.as_slice()].concat();
    if clear(line, &sweep) {
        return Ok(None);
    }
    let [a, b] = bracket(line, net)?;
    let [c, d] = bracket(line, &shifted)?;
    if line.side(&net[0]) * line.side(&shifted[0]) <= Q::zero() {
        return Err("endpoint sign changed".into());
    }
    let reduced: Vec<_> = shifted.iter().map(|h| line.side(h)).collect();
    polynomial::rational_crossings(&reduced).ok_or("joint root remains irrational")?;
    let (lo, hi) = (a.min(c), b.max(d));
    let mut hull = vec![];
    for curve in [net, &shifted] {
        for h in bezier::restrict(curve, &lo, &hi)? {
            let p = affine(&h);
            let u = line.projection(&p);
            if u <= Q::zero() || u >= Q::one() {
                return Err("unproved interior event".into());
            }
            hull.push(p);
        }
    }
    let mut bound = Q::zero();
    for p in &hull {
        for q in &hull {
            bound = bound.max(distance2(p, q));
        }
    }
    if &bound > limit {
        return Err("trim envelope exceeded".into());
    }
    Ok(Some(bound))
}
// Only fully affine profiles are stationary line obstacles. Every other
// profile must pass the swept-box test below, including mixed profiles.
fn affine_loop(l: &Loop) -> bool {
    l.spans
        .iter()
        .all(|s| s.controls.len() == 2 && s.controls[0][2] == s.controls[1][2])
}

fn swept(span: &Span, delta: Option<&P>) -> Vec<P> {
    let mut pts: Vec<_> = span.controls.iter().map(affine).collect();
    if let Some(d) = delta {
        pts.extend(span.controls.iter().map(|h| {
            let p = affine(h);
            [&p[0] + &d[0], &p[1] + &d[1]]
        }));
    }
    pts
}

fn separate(a: &Loop, b: &Loop, x: Option<&P>, y: Option<&P>) -> Result<()> {
    for s in &a.spans {
        let p = swept(s, x);
        for t in &b.spans {
            let q = swept(t, y);
            if !(0..2).any(|k| {
                p.iter().all(|u| q.iter().all(|v| u[k] < v[k]))
                    || p.iter().all(|u| q.iter().all(|v| u[k] > v[k]))
            }) {
                return Err("unproved separation of swept curved profiles".into());
            }
        }
    }
    Ok(())
}

fn certificate(lines: &[Line], spans: &[Span], delta: &P, limit: &Q) -> Result<(usize, Q)> {
    let mut count = 0;
    let mut worst = planar::dot(delta, delta);
    for line in lines {
        for s in spans {
            if let Some(bound) = certify_pair(line, s, delta, limit)? {
                count += 1;
                worst = worst.max(bound);
            }
        }
    }
    if count == 0 || &worst > limit {
        return Err("no certified joint translation".into());
    }
    Ok((count, worst))
}

fn candidate(
    line: &Line,
    span: &Span,
    lines: &[Line],
    spans: &[Span],
    relative_limit: Option<&Q>,
) -> Result<(P, usize, Q)> {
    let [t, _] = bracket(line, &span.controls)?;
    let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into()).pow(2);
    let limit = relative_limit.map_or(limit.clone(), |v| limit.min(v.clone()));
    let budget = if relative_limit.is_some() {
        16384
    } else {
        1024
    };
    // Enumerate in increasing denominator order. This is a search
    // budget only. All acceptance predicates are exact.
    let mut seen = BTreeSet::new();
    for d in 1..=budget {
        let den = Q::from_integer(d.into());
        let r = (&t * &den).round() / den;
        if r.is_zero() || r.is_one() || !seen.insert(r.clone()) {
            continue;
        }
        let delta = line.normal_shift(affine(&bezier::evaluate(&span.controls, &r)));
        if planar::dot(&delta, &delta) > limit {
            continue;
        }
        if let Ok((count, bound)) = certificate(lines, spans, &delta, &limit) {
            return Ok((delta, count, bound));
        }
    }
    Err("no bounded common event clock".into())
}

fn motion(
    contour: &Loop,
    id: &str,
    lines: &[Line],
    relative_limit: Option<&Q>,
) -> Result<Option<TranslationCertificate>> {
    let mut spans = contour.spans.clone();
    for s in &mut spans {
        s.controls = bezier::remove_common_factor(&s.controls);
        if s.controls.len() < 2 || s.controls.iter().any(|h| !h[2].is_positive()) {
            return Err("invalid curved tool".into());
        }
    }
    for line in lines {
        for s in &spans {
            let net = &s.controls;
            if net.len() != 3 || clear(line, net) {
                continue;
            }
            let d: Vec<_> = net.iter().map(|h| line.side(h)).collect();
            if d[0].signum() == d[2].signum() || polynomial::rational_crossings(&d).is_some() {
                continue;
            }
            let [lo, hi] = bracket(line, net)?;
            if bezier::restrict(net, &lo, &hi)?.iter().any(|h| {
                let u = line.projection(&affine(h));
                u <= Q::zero() || u >= Q::one()
            }) {
                continue;
            }
            let (shift, events, bound_mm2) = candidate(line, s, lines, &spans, relative_limit)?;
            let operation_id = id.to_owned();
            return Ok(Some(TranslationCertificate {
                operation_id,
                shift,
                events,
                bound_mm2,
            }));
        }
    }
    Ok(None)
}

pub(super) fn adapt(input: &mut Sketch) -> Result<Vec<TranslationCertificate>> {
    adapt_with_limit(input, None)
}
fn adapt_with_limit(
    input: &mut Sketch,
    relative_limit: Option<&Q>,
) -> Result<Vec<TranslationCertificate>> {
    let mut motions = BTreeMap::new();
    let mut curved = vec![];
    let mut lines = vec![];
    for (i, l) in std::iter::once(&input.outer)
        .chain(input.operations.iter().map(|o| &o.contour))
        .enumerate()
    {
        if affine_loop(l) {
            for s in &l.spans {
                lines.push(Line::new(s)?);
            }
        } else {
            curved.push((i, l))
        }
    }
    for &(i, _) in &curved {
        if i == 0 {
            continue;
        }
        let op = &input.operations[i - 1];
        if !op.add {
            if let Some(m) = motion(&op.contour, &op.operation_id, &lines, relative_limit)? {
                motions.insert(i, m);
            }
        }
    }
    // In the tool frame the stock translates by the opposite vector.
    // The certificate already contains the full *untranslated* restricted
    // stock net, hence also the event path in the world frame.
    if !affine_loop(&input.outer) {
        for (i, op) in input.operations.iter().enumerate() {
            if op.add || !affine_loop(&op.contour) {
                continue;
            }
            let edges = op
                .contour
                .spans
                .iter()
                .map(Line::new)
                .collect::<Result<Vec<_>>>()?;
            if let Some(mut m) = motion(&input.outer, &op.operation_id, &edges, relative_limit)? {
                m.shift = m.shift.map(|v| -v);
                motions.insert(i + 1, m);
            }
        }
    }
    // Prove simultaneous motions on the immutable original nets. Neither
    // sequential translations nor endpoint-only boxes certify the sweep.
    let shift = |i: usize| motions.get(&i).map(|m| &m.shift);
    for (k, &(i, a)) in curved.iter().enumerate() {
        for &(j, b) in &curved[k + 1..] {
            if shift(i).is_some() || shift(j).is_some() {
                separate(a, b, shift(i), shift(j))?
            }
        }
    }
    // The relative certificate above covers only the stock. Every
    // other tool must be clear of this moving affine loop for the sweep.
    for (&i, m) in &motions {
        let a = &input.operations[i - 1].contour;
        if affine_loop(a) {
            for (j, op) in input.operations.iter().enumerate() {
                if j + 1 != i {
                    separate(a, &op.contour, Some(&m.shift), shift(j + 1))?;
                }
            }
        }
    }
    for (&i, m) in &motions {
        for piece in &mut input.operations[i - 1].contour.spans {
            translate(&mut piece.controls, &m.shift);
        }
    }
    Ok(motions.into_values().collect())
}

// For a single stock with mutually separated removal profiles, a lower
// bound on the local scale follows from the quadrant radii, edge lengths,
// and the largest separating coordinate gap between each pair of tools.
pub(super) fn relative(input: &mut Sketch) -> Result<Vec<TranslationCertificate>> {
    use crate::tolerance::COLUMN_RELATIVE;
    let mut size = None;
    let mut include = |d: Q| size = Some(size.take().map_or(d.clone(), |s: Q| s.min(d)));
    for contour in std::iter::once(&input.outer).chain(input.operations.iter().map(|o| &o.contour))
    {
        for s in &contour.spans {
            if s.controls.len() == 2 {
                include(Line::new(s)?.len)
            } else {
                let net = bezier::remove_common_factor(&s.controls);
                let [a, b, c] = net.as_slice() else {
                    return Err("relative placement requires lines or quadrants".into());
                };
                let radius = distance2(&affine(a), &affine(b));
                if radius != distance2(&affine(b), &affine(c)) {
                    return Err("noncanonical quadrant".into());
                }
                include(radius);
            }
        }
    }
    for (i, op) in input.operations.iter().enumerate() {
        if affine_loop(&op.contour) == affine_loop(&input.outer) || op.add {
            return Err("relative placement requires straight against circular profiles".into());
        }
        for other in &input.operations[..i] {
            let bounds = |l: &Loop, k: usize| {
                let mut v = l
                    .spans
                    .iter()
                    .flat_map(|s| s.controls.iter())
                    .map(|h| affine(h)[k].clone())
                    .collect::<Vec<_>>();
                v.sort();
                [v[0].clone(), v.last().unwrap().clone()]
            };
            let mut gap = Q::zero();
            for k in 0..2 {
                let [a, b] = bounds(&op.contour, k);
                let [c, d] = bounds(&other.contour, k);
                gap = gap.max(a - d).max(c - b);
            }
            if gap.is_zero() {
                return Err("uncertified local clearance".into());
            }
            include(gap.pow(2));
        }
    }
    let factor = Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    );
    let limit = size.ok_or("empty local scale")? * factor.pow(2);
    adapt_with_limit(input, Some(&limit))
}
