//! The line x=H/s pulls the box edge back to the sketch. Its two hits
//! must become radial seams: no parent can straddle the change of lift.
use super::{q, ring, xy, Arc, Exit, Point, Result, Side, Strip, Q};
use crate::{
    exact::{bezier, polynomial},
    tolerance::APPROX,
};
use num_traits::{Signed, Zero};

// Limit the denominator of a proxy, not the precision of the rational
// root test. The complete wall must still pass the physical APPROX gate.
pub(super) const MAX_PROXY_DENOMINATOR: usize = 1 << 13;

fn cut(strip: &mut Strip<'_>, arc: Arc, pieces: &mut Vec<Arc>) -> Result<()> {
    let values: Vec<_> = arc
        .net
        .iter()
        .map(|[x, _, w]| x - &strip.limit * w)
        .collect();
    let signs: Vec<_> = values
        .iter()
        .filter(|v| !v.is_zero())
        .map(|v| v.is_positive())
        .collect();
    let changes = signs.windows(2).filter(|s| s[0] != s[1]).count();
    if changes == 0 && !signs.is_empty() {
        pieces.push(arc);
        return Ok(());
    }
    if changes != 1 {
        return Err("ambiguous box edge intersection");
    }
    split(
        arc,
        &values,
        0,
        &q(1),
        MAX_PROXY_DENOMINATOR,
        pieces,
        |amount, du, a| {
            let chart = &strip.cycle.rails[a.rail].charts[a.chart];
            let width = &strip.req.size[0];
            let speed = width
                * polynomial::sqrt_enclosure(&(&chart.local_speed2[1] / (width * width)), 32)?.1;
            let bound = (amount + speed * du) * q(1).max(strip.req.slope.clone());
            accept(&mut strip.deviation, bound)
        },
    )
}

pub(super) fn accept(deviation: &mut Q, bound: Q) -> Result<()> {
    if bound > Q::new(APPROX.numerator.into(), APPROX.denominator.into()) {
        return Err("edge approximation exceeds envelope");
    }
    *deviation = deviation.clone().max(bound);
    Ok(())
}

/// One isolated crossing of a homogeneous linear form. Fix one coordinate
/// with a nonzero pivot. The caller proves uniqueness and bounds the lift.
pub(super) fn split(
    arc: Arc,
    values: &[Q],
    axis: usize,
    pivot: &Q,
    budget: usize,
    pieces: &mut Vec<Arc>,
    certify: impl FnOnce(Q, Q, &Arc) -> Result<()>,
) -> Result<()> {
    let (u, du) = polynomial::crossing_parameter(values, budget)?;
    let (mut a, mut b) = bezier::split(&arc.net, &u);
    let delta = -polynomial::evaluate(&polynomial::bernstein_to_power(values), &u) / pivot;
    if !delta.is_zero() {
        if a.len() < 4 {
            // Cubic is the lowest degree with two independent endpoint jets.
            a = bezier::elevate(&a, 3)?;
            b = bezier::elevate(&b, 3)?;
        }
        // Equal homogeneous shifts on the two controls adjoining each end
        // preserve both jets at the old ends and C1 at the new join.
        for h in a.iter_mut().rev().take(2).chain(b.iter_mut().take(2)) {
            h[axis] += &delta;
        }
        let w = arc.net.iter().map(|h| &h[2]).min().unwrap();
        certify(delta.abs() / w, du, &arc)?;
    }
    let [start, end] = &arc.interval;
    let middle = start + (end - start) * u;
    pieces.push(Arc {
        interval: [start.clone(), middle.clone()],
        net: a,
        ..arc
    });
    pieces.push(Arc {
        interval: [middle, end.clone()],
        net: b,
        ..arc
    });
    Ok(())
}

pub(super) fn partition(strip: &mut Strip<'_>) -> Result<(Vec<Arc>, Point)> {
    let mut pieces = Vec::new();
    let original = ring::arcs(&strip.cycle, 1)?;
    for arc in &original {
        cut(strip, arc.clone(), &mut pieces)?;
    }
    let mut hits = vec![];
    for (i, p) in pieces.iter().enumerate() {
        let [x, y] = xy(&p.net[0]);
        if x == strip.limit {
            let prev = &pieces[(i + pieces.len() - 1) % pieces.len()].net;
            let dx = |h| &xy(h)[0] - &strip.limit;
            if dx(&prev[prev.len() - 2]) * dx(&p.net[1]) >= Q::zero() {
                return Err("non-transverse box edge contact");
            }
            hits.push(y);
        }
    }
    let [a, b] = hits.as_slice() else {
        return Err("expected one transverse chord");
    };
    let center = [strip.limit.clone(), (a + b) / q(2)];
    // Simplicity of the source must not follow merely from its proxy.
    ring::verify_fan(&subdivide(&original, 2)?, &strip.corners, &center)?;
    Ok((pieces, center))
}

/// Split in proportion to the surviving chart interval. A small end
/// fragment is never uniformly split again just because its neighbour is.
pub(super) fn subdivide(pieces: &[Arc], count: usize) -> Result<Vec<Arc>> {
    let mut arcs = vec![];
    for p in pieces {
        let [a, b] = &p.interval;
        let len = (b - a).abs() * q(count) + q(1) / q(2);
        let n = (1..=count).rev().find(|&j| q(j) <= len).unwrap_or(1);
        for i in 0..n {
            let [u, v] = [q(i) / q(n), q(i + 1) / q(n)];
            arcs.push(Arc {
                net: bezier::restrict(&p.net, &u, &v)?,
                interval: [&u, &v].map(|t| a + (b - a) * t),
                ..*p
            });
        }
    }
    Ok(arcs)
}

/// Pin the two crossing rays by inserting their collinear outer stations
/// into the corner search. Then return to the rectangle's four clocks.
pub(super) fn correspondence(
    strip: &Strip,
    arcs: &[Arc],
    center: &Point,
    uniform: bool,
) -> Result<Vec<Side>> {
    let c = &strip.corners;
    if strip.exit != Exit::AcrossEdge {
        return ring::match_sides(arcs, c, center, uniform);
    }
    let e = &strip.limit;
    // Split an outer edge exactly when its endpoints straddle the line.
    // Keep the original edge and interval beside each new station.
    let mut polygon = Vec::new();
    let mut intervals = Vec::new();
    for (edge, a) in c.iter().enumerate() {
        let b = &c[(edge + 1) % c.len()];
        polygon.push(a.clone());
        if (a[0] < *e) != (b[0] < *e) {
            let t = (e - &a[0]) / (&b[0] - &a[0]);
            polygon.push(crate::exact::planar::lerp(a, b, &t));
            intervals.push((edge, q(0), t.clone()));
            intervals.push((edge, t, q(1)));
        } else {
            intervals.push((edge, q(0), q(1)));
        }
    }
    let mut sides = ring::match_sides(arcs, &polygon, center, uniform)?;
    for side in &mut sides {
        let (edge, a, b) = &intervals[side.edge];
        side.edge = *edge;
        for t in &mut side.bounds {
            *t = a + (b - a) * &*t;
        }
    }
    Ok(sides)
}
