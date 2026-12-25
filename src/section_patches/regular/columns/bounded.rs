//! A single rational translation of a curved profile, with a swept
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
// All fixed profiles are affine. Reject any other curved operand rather
// than treating its chord polygon as the obstacle.
fn obstacles(input: &Sketch, moving: usize) -> Result<Vec<Line>> {
    std::iter::once(&input.outer)
        .chain(
            input
                .operations
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != moving)
                .map(|(_, o)| &o.contour),
        )
        .flat_map(|l| &l.spans)
        .map(Line::new)
        .collect()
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

fn candidate(line: &Line, span: &Span, lines: &[Line], spans: &[Span]) -> Result<(P, usize, Q)> {
    let [t, _] = bracket(line, &span.controls)?;
    let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into()).pow(2);
    // Enumerate in increasing denominator order. This is a search
    // budget only. All acceptance predicates are exact.
    let mut seen = BTreeSet::new();
    for d in 1..=1024 {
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

pub(super) fn adapt(sketch: &mut Sketch) -> Result<Option<TranslationCertificate>> {
    for i in 0..sketch.operations.len() {
        let op = &sketch.operations[i];
        if op.add || op.contour.spans.iter().all(|s| s.controls.len() == 2) {
            continue;
        }
        let Ok(lines) = obstacles(sketch, i) else {
            continue;
        };
        let mut spans = op.contour.spans.clone();
        for s in &mut spans {
            s.controls = bezier::remove_common_factor(&s.controls);
            if s.controls.len() < 2 || s.controls.iter().any(|h| !h[2].is_positive()) {
                return Err("invalid curved tool".into());
            }
        }
        for line in &lines {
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
                let (shift, events, bound_mm2) = candidate(line, s, &lines, &spans)?;
                let operation_id = op.operation_id.clone();
                for piece in &mut sketch.operations[i].contour.spans {
                    translate(&mut piece.controls, &shift);
                }
                return Ok(Some(TranslationCertificate {
                    operation_id,
                    shift,
                    events,
                    bound_mm2,
                }));
            }
        }
    }
    Ok(None)
}
