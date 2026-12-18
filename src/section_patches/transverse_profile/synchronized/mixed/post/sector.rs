//! An exact triangular fan extruded along parallel treated edges.
//! No trimmed surfaces or pre-existing volume partition.
use super::*;
use crate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    exact::{
        planar::{orient, sub, Point as P},
        polynomial::rational_sqrt,
    },
    section_patches::{through_cut::validate_pocket_frame, PocketFrame},
};

/// The outer span of each prism follows either a trimmed sketch side
/// (identified by its initial vertex) or the new profile of a corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RimSource {
    Side(usize),
    Treatment {
        vertex: usize,
        operation: EdgeOperation,
    },
}

pub struct CornerFan {
    pub spline: Spline,
    pub rim: Vec<RimSource>,
}

struct Span {
    start: P,
    source: RimSource,
    circle: Option<P>,
}

fn contact(p: &P, v: &P, r: RationalMeasure) -> Result<(P, Q)> {
    if !r.is_positive() {
        return Err("sector_distance");
    }
    let d = Q::new(r.numerator.into(), r.denominator.into());
    let length =
        rational_sqrt(&(&v[0] * &v[0] + &v[1] * &v[1])).ok_or("sector_irrational_length")?;
    if length <= d {
        return Err("sector_clearance");
    }
    let t = d / length;
    Ok((std::array::from_fn(|i| &p[i] + &v[i] * &t), t))
}

fn convex(p: &[P], hub: &P) -> Result<()> {
    for (j, a) in p.iter().enumerate() {
        let k = (j + 1) % p.len();
        let inside = |v: &P| orient(a, &p[k], v) > Q::zero();
        if !inside(hub)
            || p.iter()
                .enumerate()
                .any(|(t, v)| t != j && t != k && !inside(v))
        {
            return Err("sector_not_interior");
        }
    }
    Ok(())
}

fn layout(p: &[P], ops: &[(usize, EdgeOperation)], legacy: bool) -> Result<(P, Vec<Span>)> {
    let n = p.len();
    if n < 3 || ops.is_empty() {
        return Err("sector_vertex");
    }
    let mut selected = BTreeMap::new();
    for &(i, op) in ops {
        if i >= n {
            return Err("sector_vertex");
        }
        if selected.insert(i, op).is_some() {
            return Err("sector_duplicate");
        }
    }
    let mut used = vec![Q::zero(); n];
    let mut spans = Vec::with_capacity(n + ops.len());
    let mut old_hub = None;
    let first = if legacy { ops[0].0 } else { 0 };
    for offset in 0..n {
        let i = (first + offset) % n;
        let mut start = p[i].clone();
        if let Some(&operation) = selected.get(&i) {
            let j = (i + n - 1) % n;
            let prev = sub(&p[j], &p[i]);
            let next = sub(&p[(i + 1) % n], &p[i]);
            let round = matches!(operation, EdgeOperation::Fillet { .. });
            if (legacy || round) && !(&prev[0] * &next[0] + &prev[1] * &next[1]).is_zero() {
                return Err("sector_angle");
            }
            let (incoming, outgoing) = match operation {
                EdgeOperation::Fillet { radius_mm: r } => (r, r),
                EdgeOperation::Chamfer {
                    setback_first_mm: a,
                    setback_second_mm: b,
                } => (a, b),
            };
            let (a, t) = contact(&p[i], &prev, incoming)?;
            let (b, s) = contact(&p[i], &next, outgoing)?;
            used[j] += t;
            used[i] += s;
            let centre = std::array::from_fn(|k| &a[k] + &b[k] - &p[i][k]);
            if legacy {
                old_hub = Some(centre.clone());
            }
            spans.push(Span {
                start: a,
                source: RimSource::Treatment {
                    vertex: i,
                    operation,
                },
                circle: round.then_some(centre),
            });
            start = b;
        }
        spans.push(Span {
            start,
            source: RimSource::Side(i),
            circle: None,
        });
    }
    if used.iter().any(|t| t >= &Q::one()) {
        return Err("sector_overlap");
    }
    let rim: Vec<_> = spans.iter().map(|s| s.start.clone()).collect();
    let hub = old_hub.unwrap_or_else(|| {
        std::array::from_fn(|k| {
            rim.iter().map(|p| &p[k]).sum::<Q>() / Q::from_integer(rim.len().into())
        })
    });
    convex(p, &hub)?;
    convex(&rim, &hub)?;
    Ok((hub, spans))
}

// Homogeneous triangle coefficients in total degree three, u=s-r, v=r.
// On a round, add 2uv(H-O) to the numerator to decouple the fan hub H
// from the local centre O. This vanishes on both radial edges.
fn coefficient(hub: &P, spans: &[Span], k: usize, a: usize, b: usize) -> [Q; 3] {
    let n = spans.len();
    let start = &spans[k].start;
    let end = &spans[(k + 1) % n].start;
    let lin = |i: usize| Q::new(i.into(), 3.into());
    let square = |i: usize| Q::new((i * i - i).into(), 6.into());
    let (u, v) = (lin(a), lin(b));
    let one = Q::one();
    let (x, y, w, correction) = if let Some(o) = &spans[k].circle {
        let uv = Q::new((a * b).into(), 6.into());
        let delta = sub(hub, o).map(|d| d * (&uv + &uv));
        (u + &uv, v + uv + square(b), one + square(b), delta)
    } else if spans[(k + n - 1) % n].circle.is_some() {
        (u + square(a), v, one + square(a), [Q::zero(), Q::zero()])
    } else {
        (u, v, one, [Q::zero(), Q::zero()])
    };
    let xy = |i: usize| {
        &hub[i] * &w + &x * (&start[i] - &hub[i]) + &y * (&end[i] - &hub[i]) + &correction[i]
    };
    [xy(0), xy(1), w]
}

fn construct(
    p: &[P],
    ops: &[(usize, EdgeOperation)],
    frame: &PocketFrame,
    depth: &Q,
    budget: usize,
    legacy: bool,
) -> Result<CornerFan> {
    validate_pocket_frame(frame)?;
    if depth <= &Q::zero() {
        return Err("sector_depth");
    }
    if p.len().checked_add(ops.len()).is_none_or(|n| n > budget) {
        return Err("post_cell_budget");
    }
    let (hub, spans) = layout(p, ops, legacy)?;
    let mut m = Mesh {
        elements: vec![],
        faces: vec![],
        points: vec![],
    };
    for k in 0..spans.len() {
        m.elements.push(Element {
            parent: k,
            kind: Kind::Prism { right: false },
            window: std::array::from_fn(|_| [Q::zero(), Q::one()]),
            first: m.points.len(),
        });
        m.faces.push(Face::new(k, (k + 1) % spans.len(), 1));
        for i in 0..4 {
            for j in 0..=i {
                let [x, y, w] = coefficient(&hub, &spans, k, i - j, j);
                for z in 0..4 {
                    let point = [&x / &w, &y / &w, depth * Q::new(z.into(), 3.into())];
                    let [u, v, r] = super::super::world_point(frame, &point);
                    m.points.push([u * &w, v * &w, r * &w, w.clone()]);
                }
            }
        }
    }
    Ok(CornerFan {
        spline: m.extract()?,
        rim: spans.into_iter().map(|s| s.source).collect(),
    })
}

/// Extrude one convex CCW sketch with at most one treatment per vertex.
/// Both setbacks are measured along the original sides (incoming first).
pub fn extrude_corners(
    p: &[P],
    ops: &[(usize, EdgeOperation)],
    frame: &PocketFrame,
    depth: &Q,
    budget: usize,
) -> Result<CornerFan> {
    construct(p, ops, frame, depth, budget, false)
}

/// Single right corner, preserving the original fan centre and numbering.
pub fn extrude_corner(
    p: &[P],
    vertex: usize,
    frame: &PocketFrame,
    depth: &Q,
    op: EdgeOperation,
    budget: usize,
) -> Result<Spline> {
    Ok(construct(p, &[(vertex, op)], frame, depth, budget, true)?.spline)
}
