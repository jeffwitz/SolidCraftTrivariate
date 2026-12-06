//! Treatments of a complete cap contour (the horizontal edges where a cap
//! meets the walls of one contour) on ring bodies.
//!
//! The treatment occupies one extra layer of thickness `b` (the vertical
//! size) next to the cap. In that layer the section is the contour offset
//! into the material by `delta(t)`: `a t` for a chamfer (`a` horizontal,
//! `b` vertical), the exact rational quarter circle for a fillet of radius
//! `r`. The offset section keeps the plan's layout and knots: straight
//! pieces move by their exact unit normals (mitered at contour vertices,
//! which is where the treatment surfaces of two edges meet), circular arcs
//! by their exact radius (concentric arcs: the toroidal blend around a
//! rounded vertical edge), cut ends on the contour with the contour.
//! Coons interpolation is linear in the side data, so the layer's map is
//! `N0 + delta(t) D` with `D` the exact net displacement per unit offset.
//! Refusals: a curve that is neither straight nor a circular arc (its offset
//! is not rational), a straight edge without a rational unit normal, an
//! offset reaching an arc centre.

use super::coons::{self, CoonsPatch, Part};
use super::faces::Origin;
use super::geometry::{affine, H, P};
use super::Planned;
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::{evaluate, Q};
use num_traits::{One, Signed, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// A treated cap contour: recipe contour id, upper (`end`) or lower
/// (`start`) cap, operation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CapTreatment {
    pub contour: String,
    pub upper: bool,
    pub operation: EdgeOperation,
}

/// Certified approximation envelope (`tolerance::APPROX`).
pub(crate) fn approx() -> Q {
    let a = crate::tolerance::APPROX;
    Q::new(a.numerator.into(), a.denominator.into())
}

fn measure(m: crate::edge_ops::RationalMeasure) -> Result<Q> {
    if m.numerator <= 0 || m.denominator <= 0 {
        return Err("cap_treatment_nonpositive_size");
    }
    Ok(Q::new(m.numerator.into(), m.denominator.into()))
}

/// Horizontal offset and vertical extent of the treatment.
pub(crate) fn sizes(operation: EdgeOperation) -> Result<[Q; 2]> {
    match operation {
        EdgeOperation::Fillet { radius_mm } => {
            let r = measure(radius_mm)?;
            Ok([r.clone(), r])
        }
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => Ok([measure(setback_first_mm)?, measure(setback_second_mm)?]),
    }
}

/// Index of a recipe contour (0: outline, `k + 1`: operation `k`).
pub(crate) fn contour_index(sketch: &crate::curved_skeleton::Sketch, id: &str) -> Result<usize> {
    if sketch.outer.recipe_id == id {
        return Ok(0);
    }
    sketch
        .operations
        .iter()
        .position(|op| op.contour.recipe_id == id)
        .map(|k| k + 1)
        .ok_or("cap_treatment_unknown_contour")
}

/// The treated layer `[z0, z1]` of a cap treatment.
pub(crate) fn layer(sketch: &crate::curved_skeleton::Sketch, cap: &CapTreatment) -> Result<[Q; 2]> {
    let [_, b] = sizes(cap.operation)?;
    let height = &sketch.height;
    if &b >= height {
        return Err("cap_treatment_exceeds_height");
    }
    let c = contour_index(sketch, &cap.contour)?;
    if c > 0 {
        let op = &sketch.operations[c - 1];
        let reaches = if cap.upper {
            &op.z[1] == height
        } else {
            op.z[0].is_zero()
        };
        if op.add || !reaches {
            return Err("cap_treatment_contour_not_through_the_cap");
        }
    }
    Ok(if cap.upper {
        [height - &b, height.clone()]
    } else {
        [Q::zero(), b]
    })
}

fn cross(a: &P, b: &P) -> Q {
    &a[0] * &b[1] - &a[1] * &b[0]
}

fn dot(a: &P, b: &P) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1]
}

fn sub(a: &P, b: &P) -> P {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn sqrt(q: &Q) -> Option<Q> {
    if q.is_negative() {
        return None;
    }
    let (n, d) = (q.numer().clone(), q.denom().clone());
    let (rn, rd) = (n.sqrt(), d.sqrt());
    (&rn * &rn == n && &rd * &rd == d).then(|| Q::new(rn, rd))
}

/// One span of the treated contour with its exact offset data.
enum Span {
    /// Unit normal into the material.
    Line { a: P, b: P, n: P },
    /// Centre, radius, and `s = +1` when the material lies away from the
    /// centre (displacement `s (p - c) / rho`).
    Arc { a: P, b: P, c: P, rho: Q, s: Q },
    /// Any other curve: rounded unit normals at nodes, certified fitted
    /// directions inside parts (`offset_fit`).
    Curve { a: P, b: P, start: P, end: P },
}

impl Span {
    fn ends(&self) -> (&P, &P) {
        match self {
            Span::Line { a, b, .. } | Span::Arc { a, b, .. } | Span::Curve { a, b, .. } => (a, b),
        }
    }

    /// Unit normal at a point of the span (curves: at their ends only).
    fn normal_at(&self, p: &P) -> Option<P> {
        Some(match self {
            Span::Line { n, .. } => n.clone(),
            Span::Curve { a, b, start, end } => {
                if p == a {
                    start.clone()
                } else if p == b {
                    end.clone()
                } else {
                    return None;
                }
            }
            Span::Arc { c, rho, s, .. } => {
                let d = sub(p, c);
                [&d[0] * s / rho, &d[1] * s / rho]
            }
        })
    }

    fn contains(&self, p: &P) -> bool {
        match self {
            Span::Line { a, b, .. } => {
                let d = sub(b, a);
                let v = sub(p, a);
                cross(&d, &v).is_zero() && !dot(&d, &v).is_negative() && dot(&d, &v) <= dot(&d, &d)
            }
            Span::Arc { a, b, c, rho, .. } => {
                let v = sub(p, c);
                if dot(&v, &v) != rho * rho {
                    return false;
                }
                // Within the arc (less than a half turn): on the same side of
                // the chord as the arc's points.
                let chord = sub(b, a);
                let mid = sub(c, a);
                let side = cross(&chord, &sub(p, a));
                side.is_zero() || (side.is_positive() != cross(&chord, &mid).is_positive())
            }
            Span::Curve { a, b, .. } => p == a || p == b,
        }
    }
}

/// The exact offset field of one contour.
pub(crate) struct Field {
    spans: Vec<Span>,
    material_left: bool,
    /// Rounded unit normals at interior nodes of curve spans.
    nodes: std::collections::BTreeMap<P, P>,
    /// Certified bound on the fitted unit directions of curve parts.
    eps: Q,
}

impl Field {
    pub(crate) fn new(contour: &crate::curved_skeleton::Loop, outline: bool) -> Result<Self> {
        let pieces: Vec<Vec<H>> = contour.spans.iter().map(|s| s.controls.clone()).collect();
        // Orientation from the polygon of span ends.
        let ends: Vec<P> = pieces.iter().map(|p| affine(&p[0])).collect();
        let area = (0..ends.len())
            .map(|i| cross(&ends[i], &ends[(i + 1) % ends.len()]))
            .fold(Q::zero(), |a, v| a + v);
        let material_left = area.is_positive() == outline;
        let left = |d: &P| -> P {
            if material_left {
                [-d[1].clone(), d[0].clone()]
            } else {
                [d[1].clone(), -d[0].clone()]
            }
        };
        let spans = pieces
            .iter()
            .map(|controls| {
                let points: Vec<P> = controls.iter().map(affine).collect();
                let (a, b) = (points[0].clone(), points.last().unwrap().clone());
                let d = sub(&b, &a);
                let straight = points.iter().all(|p| cross(&d, &sub(p, &a)).is_zero());
                if straight {
                    let len = sqrt(&dot(&d, &d)).ok_or("cap_treatment_irrational_edge_normal")?;
                    let l = left(&d);
                    return Ok(Span::Line {
                        n: [&l[0] / &len, &l[1] / &len],
                        a,
                        b,
                    });
                }
                let curve = || -> Result<Span> {
                    let [(_, t0), (_, t1)] = super::offset_fit::end_tangents(controls);
                    Ok(Span::Curve {
                        a: a.clone(),
                        b: b.clone(),
                        start: super::offset_fit::unit_normal(&t0, material_left)?,
                        end: super::offset_fit::unit_normal(&t1, material_left)?,
                    })
                };
                if controls.len() != 3 {
                    return curve();
                }
                // Centre: intersection of the normals at both ends.
                let (p0, p1, p2) = (&points[0], &points[1], &points[2]);
                let t0 = sub(p1, p0);
                let t2 = sub(p1, p2);
                let denom = cross(&t0, &t2);
                if denom.is_zero() {
                    return curve();
                }
                // c = p0 + alpha rot(t0), with (c - p2) . t2 = 0.
                let rot0: P = [-t0[1].clone(), t0[0].clone()];
                let alpha = dot(&sub(p2, p0), &t2) / dot(&rot0, &t2);
                let c: P = [&p0[0] + &alpha * &rot0[0], &p0[1] + &alpha * &rot0[1]];
                let r2 = dot(&sub(p0, &c), &sub(p0, &c));
                let half = affine(&evaluate(controls, &Q::new(1.into(), 2.into())));
                if dot(&sub(p2, &c), &sub(p2, &c)) != r2
                    || dot(&sub(&half, &c), &sub(&half, &c)) != r2
                {
                    return curve();
                }
                let Some(rho) = sqrt(&r2) else {
                    return curve();
                };
                let inward = left(&t0);
                let s = if dot(&inward, &sub(p0, &c)).is_positive() {
                    Q::one()
                } else {
                    -Q::one()
                };
                Ok(Span::Arc { a, b, c, rho, s })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Field {
            spans,
            material_left,
            nodes: Default::default(),
            eps: approx(),
        })
    }

    /// Displacement per unit offset of a contour point (mitered at span
    /// joints), or `None` when the point is not on the contour.
    fn displacement(&self, p: &P) -> Option<P> {
        let n = self.spans.len();
        for i in 0..n {
            let (next, current) = (&self.spans[(i + 1) % n], &self.spans[i]);
            if current.ends().1 == p && next.ends().0 == p {
                let (n1, n2) = (current.normal_at(p)?, next.normal_at(p)?);
                // Smooth joint: the common normal (no miter factor).
                if n1 == n2 {
                    return Some(n1);
                }
                if matches!(current, Span::Curve { .. }) || matches!(next, Span::Curve { .. }) {
                    return super::offset_fit::rounded_miter(&n1, &n2);
                }
                let k = Q::one() + dot(&n1, &n2);
                if k.is_zero() {
                    return None;
                }
                return Some([(&n1[0] + &n2[0]) / &k, (&n1[1] + &n2[1]) / &k]);
            }
        }
        if let Some(n) = self.nodes.get(p) {
            return Some(n.clone());
        }
        self.spans
            .iter()
            .find(|s| s.contains(p))
            .and_then(|s| s.normal_at(p))
    }

    /// Record the rounded unit normals at the end nodes of the curve parts
    /// of contour `c` in the plan, and the certified direction bound for an
    /// offset of at most `a`.
    pub(crate) fn with_plan(mut self, plan: &Planned, c: usize, a: &Q) -> Result<Self> {
        self.eps = approx() / a;
        if !self.approximates() {
            return Ok(self);
        }
        for (item, (parts, _, _)) in plan.items.iter().zip(&plan.inputs) {
            let left = face_left(parts);
            for (controls, origin, _) in parts {
                let on = matches!(&item.face.sides[*origin].1, Origin::Contour { contour, .. } if *contour == c);
                if !on || controls.len() < 3 || self.arc_of(controls).is_some() {
                    continue;
                }
                for (p, t) in super::offset_fit::end_tangents(controls) {
                    let n = super::offset_fit::unit_normal(&t, left)?;
                    self.nodes.entry(p).or_insert(n);
                }
            }
        }
        Ok(self)
    }

    /// The certified direction field of a curve part (end values from the
    /// node normals).
    fn fitted(&self, controls: &[H], left: bool) -> Result<Vec<P>> {
        let [(a, ta), (b, tb)] = super::offset_fit::end_tangents(controls);
        // Nodes inside a span (knot splits) take the rounded normal of
        // their tangent, identical on both sides.
        let end = |p: &P, t: &P| match self.displacement(p) {
            Some(d) => Ok(d),
            None => super::offset_fit::unit_normal(t, left),
        };
        let (da, db) = (end(&a, &ta)?, end(&b, &tb)?);
        super::offset_fit::fit(controls, [&da, &db], left, &self.eps)
    }

    /// The contour has curve spans offset by certified approximation.
    pub(crate) fn approximates(&self) -> bool {
        self.spans.iter().any(|s| matches!(s, Span::Curve { .. }))
    }

    /// The arc span carrying a curved part (both ends on it), if any.
    fn arc_of(&self, controls: &[H]) -> Option<(&P, &Q, &Q)> {
        let (a, b) = (affine(&controls[0]), affine(controls.last()?));
        self.spans.iter().find_map(|span| match span {
            Span::Arc { c, rho, s, .. } if span.contains(&a) && span.contains(&b) => {
                Some((c, rho, s))
            }
            _ => None,
        })
    }

    /// The radius left by the full offset `delta` on the arcs. The full
    /// offset is reached only at the cap, so a zero radius collapses the arc
    /// to its centre on the cap boundary only (three equal fillets at a
    /// vertex: the torus of the cap treatment becomes a sphere); the map is
    /// then certified with that collapse on the declared contact rail. A
    /// negative radius (the offset crosses the centre) is refused.
    pub(crate) fn admits(&self, delta: &Q) -> bool {
        self.spans.iter().all(|s| match s {
            // Curves: a fold of the offset is caught by the 3D certificate.
            Span::Line { .. } | Span::Curve { .. } => true,
            Span::Arc { rho, s, .. } => !(rho + s * delta).is_negative(),
        })
    }
}

/// The face (material) lies on the left of its parts: their cycle turns
/// counterclockwise (signed area of the control polygon).
fn face_left(parts: &[Part]) -> bool {
    let points: Vec<[f64; 2]> = parts
        .iter()
        .flat_map(|(c, _, _)| c.iter().map(|h| super::geometry::float_point(&affine(h))))
        .collect();
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
        > 0.0
}

/// The parts of a face moved by the offset `delta` of the treated contours
/// (`(contour index, field)`).
fn moved_parts(
    plan: &Planned,
    item: usize,
    parts: &[Part],
    treated: &[(usize, Field)],
    delta: &Q,
) -> Result<Vec<Part>> {
    let face = &plan.items[item].face;
    let left = face_left(parts);
    let displacement = |p: &P| -> P {
        treated
            .iter()
            .find_map(|(_, f)| f.displacement(p))
            .unwrap_or_else(|| [Q::zero(), Q::zero()])
    };
    if delta.is_zero() {
        // Unit translation of the treated contours along x (weights kept):
        // the Coons patch of these parts minus the base patch is
        // `(W sigma, 0, 0)`, sigma being one on the treated contours and
        // zero on every other one.
        let on = |p: &P| treated.iter().any(|(_, f)| f.displacement(p).is_some());
        return parts
            .iter()
            .map(|(controls, origin, interval)| -> Result<Part> {
                let contour = matches!(&face.sides[*origin].1,
                    Origin::Contour { contour, .. } if treated.iter().any(|(c, _)| c == contour));
                if contour {
                    let moved = controls
                        .iter()
                        .map(|h| [&h[0] + &h[2], h[1].clone(), h[2].clone()])
                        .collect();
                    return Ok((moved, *origin, interval.clone()));
                }
                // Any other part: the value of each end (one on a treated
                // contour), zero on interior controls, so that sigma < 1
                // inside a patch whose cuts both end on the contour (a
                // straight part is degree-elevated first, exactly).
                let controls = if controls.len() == 2 {
                    crate::exact::bezier::elevate(controls, 2)?
                } else {
                    controls.clone()
                };
                let last = controls.len() - 1;
                let end = |h: &H| if on(&affine(h)) { Q::one() } else { Q::zero() };
                let (s0, s1) = (end(&controls[0]), end(&controls[last]));
                let moved = controls
                    .iter()
                    .enumerate()
                    .map(|(k, h)| {
                        let shift = if k == 0 {
                            s0.clone()
                        } else if k == last {
                            s1.clone()
                        } else {
                            Q::zero()
                        };
                        [&h[0] + shift * &h[2], h[1].clone(), h[2].clone()]
                    })
                    .collect();
                Ok((moved, *origin, interval.clone()))
            })
            .collect();
    }
    parts
        .iter()
        .map(|(controls, origin, interval)| {
            let field = match &face.sides[*origin].1 {
                Origin::Contour { contour, .. } => {
                    treated.iter().find(|(c, _)| c == contour).map(|(_, f)| f)
                }
                Origin::Cut => None,
            };
            let first = affine(&controls[0]);
            let chord = sub(&affine(controls.last().unwrap()), &first);
            let straight = controls
                .iter()
                .all(|h| cross(&chord, &sub(&affine(h), &first)).is_zero());
            let moved: Vec<H> = match (field, straight) {
                (Some(field), false) if field.arc_of(controls).is_none() => {
                    let d = field.fitted(controls, left)?;
                    let degree = (d.len() - 1).max(controls.len() - 1);
                    let base = crate::exact::bezier::elevate(controls, degree)?;
                    let dir = crate::exact::bezier::elevate(&d, degree)?;
                    base.iter()
                        .zip(&dir)
                        .map(|(h, m)| {
                            [
                                &h[0] + delta * &m[0] * &h[2],
                                &h[1] + delta * &m[1] * &h[2],
                                h[2].clone(),
                            ]
                        })
                        .collect()
                }
                (Some(field), false) => {
                    let (c, rho, s) = field
                        .arc_of(controls)
                        .ok_or("cap_treatment_curve_offset_unsupported")?;
                    let k = delta * s / rho;
                    controls
                        .iter()
                        .map(|h| {
                            [
                                &h[0] + &k * (&h[0] - &c[0] * &h[2]),
                                &h[1] + &k * (&h[1] - &c[1] * &h[2]),
                                h[2].clone(),
                            ]
                        })
                        .collect()
                }
                (_, true) if controls.len() == 2 => controls
                    .iter()
                    .map(|h| {
                        let m = displacement(&affine(h));
                        [
                            &h[0] + delta * &m[0] * &h[2],
                            &h[1] + delta * &m[1] * &h[2],
                            h[2].clone(),
                        ]
                    })
                    .collect(),
                (Some(_), true) => return Err("cap_treatment_curve_offset_unsupported"),
                (None, _) => controls.clone(),
            };
            Ok((moved, *origin, interval.clone()))
        })
        .collect()
}

/// The patch of an item with the treated contours translated by one along
/// x: minus the base patch it is `(W sigma, 0, 0)` with the localization
/// `sigma` (one on the treated contours, zero on the others).
pub(crate) fn unit_patch(
    plan: &Planned,
    item: usize,
    treated: &[(usize, Field)],
    z: &[Q; 2],
) -> Result<CoonsPatch> {
    moved_patch(plan, item, treated, &Q::zero(), z)
}

/// The patch of an item on the section offset by `delta`.
pub(crate) fn moved_patch(
    plan: &Planned,
    item: usize,
    treated: &[(usize, Field)],
    delta: &Q,
    z: &[Q; 2],
) -> Result<CoonsPatch> {
    let (parts, corners, forced) = split_curves_at_knots(plan, item, treated)?;
    let moved = moved_parts(plan, item, &parts, treated, delta)?;
    coons::nets_forced(&moved, corners, z, &forced)
}

/// Split the treated curve parts of a face at the patch knots inside them
/// (exact, at the source degree): each piece of the moved side is then one
/// cell long and is never restricted at a high degree.
fn split_curves_at_knots(
    plan: &Planned,
    item: usize,
    treated: &[(usize, Field)],
) -> Result<(Vec<Part>, [usize; 4], coons::Forced)> {
    let face = &plan.items[item].face;
    let (parts, corners, forced) = &plan.inputs[item];
    let n = parts.len();
    let mut forced = forced.clone();
    let mut cuts: Vec<Vec<Q>> = vec![Vec::new(); n];
    for k in 0..4 {
        let mut idx = Vec::new();
        let mut i = corners[k];
        while i != corners[(k + 1) % 4] {
            idx.push(i);
            i = (i + 1) % n;
        }
        let forward = k < 2;
        if !forward {
            idx.reverse();
        }
        let knots = if k % 2 == 0 {
            forced.u.clone()
        } else {
            forced.v.clone()
        };
        let breaks = forced.breaks[k].clone();
        for (pos, &j) in idx.iter().enumerate() {
            let curve = match &face.sides[parts[j].1].1 {
                Origin::Contour { contour, .. } => {
                    treated
                        .iter()
                        .any(|(c, f)| c == contour && f.approximates())
                        && parts[j].0.len() > 2
                }
                Origin::Cut => false,
            };
            if !curve {
                continue;
            }
            let (b0, b1) = (&breaks[pos], &breaks[pos + 1]);
            for kn in knots.iter().filter(|kn| *kn > b0 && *kn < b1) {
                let t = (kn - b0) / (b1 - b0);
                cuts[j].push(if forward { t } else { Q::one() - t });
                if !forced.breaks[k].contains(kn) {
                    forced.breaks[k].push(kn.clone());
                }
            }
        }
        forced.breaks[k].sort();
    }
    let mut out = Vec::new();
    let mut index = vec![0usize; n];
    for (j, (controls, origin, interval)) in parts.iter().enumerate() {
        index[j] = out.len();
        let mut ts = cuts[j].clone();
        ts.sort();
        let (mut rest, mut start) = (controls.clone(), Q::zero());
        let mut lo = interval[0].clone();
        let span = &interval[1] - &interval[0];
        for t in ts {
            let local = (&t - &start) / (Q::one() - &start);
            let (left, right) = crate::exact::bezier::split(&rest, &local);
            let hi = &interval[0] + &span * &t;
            out.push((left, *origin, [lo.clone(), hi.clone()]));
            lo = hi;
            rest = right;
            start = t;
        }
        out.push((rest, *origin, [lo, interval[1].clone()]));
    }
    let corners = corners.map(|c| index[c]);
    Ok((out, corners, forced))
}

pub(crate) use super::cap_parent::parent;
