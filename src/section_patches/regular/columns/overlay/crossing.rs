//! Two transverse intersections between a polygon and a rational contour.
//! The crossing signs select the retained arcs on the oriented input loops.
use super::*;
use crate::exact::{bezier, polynomial};
use curved_skeleton::Span;

#[derive(Clone, PartialOrd, Ord, PartialEq, Eq)]
struct Site(usize, Q);

struct Event {
    polygon: Site,
    curve: Site,
    entering: bool,
}

fn reverse(spans: &mut [Span]) {
    spans.reverse();
    for span in spans {
        span.controls.reverse();
        if let Some(s) = &mut span.source {
            s.interval.reverse()
        }
    }
}

// Use the orientation of the certified chord polygon, including any
// subdivisions required for the proof, while retaining the authored spans.
fn oriented(input: &Sketch, op: &Operation) -> Result<Vec<Span>> {
    let checked = curved_skeleton::certify_separation(Sketch {
        operations: vec![op.clone()],
        ..input.clone()
    })?;
    let points: Vec<_> = checked.operations[0]
        .contour
        .spans
        .iter()
        .map(|s| affine(&s.controls[0]))
        .collect();
    let mut spans = op.contour.spans.clone();
    if planar::signed_area(&points).is_negative() {
        reverse(&mut spans);
    }
    for s in &mut spans {
        s.controls = bezier::remove_common_factor(&s.controls);
    }
    Ok(spans)
}

fn events(polygon: &[Span], curve: &[Span]) -> Result<[Event; 2]> {
    let mut hits = vec![];
    for (i, s) in polygon.iter().enumerate() {
        let [a, b] = s.controls.as_slice() else {
            return Err("expected polygonal interface".into());
        };
        if a[2] != b[2] {
            return Err("non-affine polygon clock".into());
        }
        let (p, q) = (affine(a), affine(b));
        let v = planar::sub(&q, &p);
        let len = planar::dot(&v, &v);
        if len.is_zero() {
            return Err("collapsed polygon edge".into());
        }
        let side = |h: &[Q; 3]| planar::orient(&p, &q, &affine(h)) * &h[2];
        for (j, arc) in curve.iter().enumerate() {
            let d: Vec<_> = arc.controls.iter().map(side).collect();
            if d.iter().all(Signed::is_positive) || d.iter().all(Signed::is_negative) {
                continue;
            }
            let roots =
                polynomial::rational_crossings(&d).ok_or("unresolved or tangent crossing")?;
            for t in roots {
                if t.is_negative() || t >= Q::one() {
                    continue;
                }
                let point = affine(&bezier::evaluate(&arc.controls, &t));
                let u = planar::dot(&planar::sub(&point, &p), &v) / &len;
                if u.is_negative() || u > Q::one() {
                    continue;
                }
                if u.is_zero() || u.is_one() {
                    return Err("crossing at polygon vertex".into());
                }
                let slope: Vec<_> = d.windows(2).map(|w| [&w[1] - &w[0]]).collect();
                let [derivative] = bezier::evaluate(&slope, &t);
                if t.is_zero() {
                    // A crossing at a knot must cross on both one-sided jets.
                    let prev = &curve[(j + curve.len() - 1) % curve.len()].controls;
                    if side(&prev[prev.len() - 2]) * &derivative >= Q::zero() {
                        return Err("touch at source knot".into());
                    }
                }
                hits.push(Event {
                    polygon: Site(i, u),
                    curve: Site(j, t),
                    entering: derivative.is_positive(),
                });
            }
        }
    }
    hits.sort_by_key(|h| !h.entering);
    let [enter, exit]: [Event; 2] = hits
        .try_into()
        .map_err(|_| "expected two transverse intersections")?;
    if !enter.entering || exit.entering {
        return Err("inconsistent crossings".into());
    }
    Ok([enter, exit])
}

// Follow the oriented loop from one event to the next, possibly wrapping
// through the seam or retaining two disjoint pieces of the same span.
fn path(spans: &[Span], from: &Site, to: &Site) -> Result<Vec<Span>> {
    if from == to {
        return Err("coincident crossing events".into());
    }
    let end = to.0 + if to < from { spans.len() } else { 0 };
    let mut pieces = vec![];
    for i in from.0..=end {
        let mut s = spans[i % spans.len()].clone();
        let a = if i == from.0 {
            from.1.clone()
        } else {
            Q::zero()
        };
        let b = if i == end { to.1.clone() } else { Q::one() };
        if a == b {
            continue;
        }
        let source = s.source.as_mut().ok_or("missing source clock")?;
        let [l, r] = &source.interval;
        source.interval = [&a, &b].map(|t| l + (r - l) * t);
        s.controls = bezier::restrict(&s.controls, &a, &b)?;
        s.exact_line &= a.is_zero() && b.is_one();
        pieces.push(s);
    }
    Ok(pieces)
}

fn contour(original: &Loop, mut rim: Vec<Span>, arc: Vec<Span>) -> Result<Loop> {
    rim.extend(arc);
    Ok(Loop {
        recipe_id: original.recipe_id.clone(),
        spans: curved_skeleton::consistent_gauge(rim)?,
    })
}

pub(super) fn plan_crossing(input: Sketch) -> Result<Plan> {
    let [level, cut] = input.operations.as_slice() else {
        return Err("unsupported through-cut overlay".into());
    };
    if !level.add || cut.add || !cut.z[0].is_zero() || cut.z[1] != level.z[1] {
        return Err("expected a through removal after a level change".into());
    }
    let polygon = oriented(&input, level)?;
    let cutter = oriented(&input, cut)?;
    let [enter, exit] = events(&polygon, &cutter)?;
    // The cutter enters the polygon where the polygon exits the cutter.
    let rim = path(&polygon, &enter.polygon, &exit.polygon)?;
    let shared = rim.iter().map(|s| s.entity_id.clone()).collect();
    let outside = path(&cutter, &exit.curve, &enter.curve)?;
    let mut inside = path(&cutter, &enter.curve, &exit.curve)?;
    reverse(&mut inside);
    let mut hole = cut.clone();
    hole.contour = contour(&cut.contour, rim.clone(), outside)?;
    let leftover = contour(&level.contour, rim, inside)?;
    let mut low = cell(
        input.outer.clone(),
        vec![hole],
        band(&input, vec![])?.ok_or("empty stock")?,
    );
    let mut high = cell(
        leftover,
        vec![],
        band(&input, vec![level])?.ok_or("empty level")?,
    );
    for c in [&mut low, &mut high] {
        c.sketch = curved_skeleton::certify_separation(c.sketch.clone())?;
    }
    Ok((vec![low, high], shared))
}
