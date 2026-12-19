//! Parallel boundaries of a filled planar loop, expanding outwards (e.g. into
//! stock around an isolated hole). See docs/capabilities/concentric-fronts.md.
//! No corresponding-parameter normal, solid, bead or analysis certification.

mod envelope;
use super::{
    curves::RationalBezierSpan,
    offset::{offset_planar_bezier, OffsetRefusal, OffsetRequest, OffsetSide},
    offset_clearance::{certify_band_clearance, ClearanceBudget},
    RationalMeasure,
};
use crate::exact::{
    bezier::Q,
    planar::{cross2, signed_area, sub, Point},
    polynomial::rational_sqrt,
};
use crate::tolerance::APPROX;
use num_traits::{One, Signed, ToPrimitive, Zero};

/// One positive-weight rational Bezier arc `(x*w, y*w, w)`, parameter `[0, 1]`.
pub type Arc = Vec<[Q; 3]>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    InvalidSource,
    NotClosed,
    NotRadiallyOrdered,
    UnboundedDeviation,
    SubdivisionLimit,
    IndeterminatePolygon,
    InvalidDistances,
    ExactConstruction(OffsetRefusal),
    UnresolvedClearance { source: usize, obstacle: usize },
}

type Result<T> = std::result::Result<T, Refusal>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Front {
    pub distance_mm: RationalMeasure,
    /// A closed, counterclockwise, geometrically tangent chain.
    pub arcs: Vec<Arc>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Family {
    pub fronts: Vec<Front>,
    /// Symmetric Hausdorff bound to each exterior distance level, in mm.
    pub error_mm: Q,
    pub method: &'static str,
    pub obstacle_spans_checked: usize,
}

fn measure(m: RationalMeasure) -> Q {
    Q::new(m.numerator.into(), m.denominator.into())
}
fn point(h: &[Q; 3]) -> Point {
    [&h[0] / &h[2], &h[1] / &h[2]]
}
fn dot(a: &Point, b: &Point) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1]
}
fn shift(a: &Point, n: &Point, d: &Q) -> Point {
    std::array::from_fn(|i| &a[i] + d * &n[i])
}
fn weighted(p: &Point, w: &Q) -> [Q; 3] {
    [&p[0] * w, &p[1] * w, w.clone()]
}
fn right(v: &Point) -> Point {
    [v[1].clone(), -&v[0]]
}
fn unit(v: &Point) -> Option<Point> {
    let h = rational_sqrt(&dot(v, v))?;
    Some([&v[0] / &h, &v[1] / h])
}
fn pairs<T>(a: &[T]) -> impl Iterator<Item = (&T, &T)> {
    a.iter().zip(a.iter().cycle().skip(1))
}

/// Increasing directions through exactly one revolution. Consecutive
/// equal rays are allowed only on the control polygon of the exact arm.
fn ordered(a: &[Point], strict: bool) -> bool {
    let mut wraps = 0;
    for (p, q) in pairs(a) {
        let c = cross2(p, q);
        if c.is_negative() || (c.is_zero() && (strict || !dot(p, q).is_positive())) {
            return false;
        }
        if !p[1].is_positive() && q[1].is_positive() {
            wraps += 1;
        }
    }
    wraps == 1
}

// The caller supplies the section frame. This is the homogeneous signed
// height in that frame, never a comparison with a world-space location.
fn in_section(span: &RationalBezierSpan) -> bool {
    span.controls
        .iter()
        .all(|[_, _, height, _]| height.is_zero())
}

fn prepare(source: &[RationalBezierSpan]) -> Result<(Vec<RationalBezierSpan>, Vec<Arc>)> {
    let mut spans = source.to_vec();
    if !(3..=4096).contains(&spans.len())
        || spans.iter().any(|s| {
            !(1..=12).contains(&s.degree)
                || s.degree + 1 != s.controls.len()
                || !in_section(s)
                || s.controls
                    .iter()
                    .any(|[_, _, _, weight]| !weight.is_positive())
        })
    {
        return Err(Refusal::InvalidSource);
    }
    let mut arcs: Vec<Arc> = spans
        .iter()
        .map(|s| {
            s.controls
                .iter()
                .map(|h| [h[0], h[1], h[3]].map(|x| Q::from_integer(x.into())))
                .collect()
        })
        .collect();
    if pairs(&arcs).any(|(a, b)| point(a.last().unwrap()) != point(&b[0])) {
        return Err(Refusal::NotClosed);
    }
    let starts: Vec<_> = arcs.iter().map(|a| point(&a[0])).collect();
    if signed_area(&starts).is_negative() {
        spans.reverse();
        arcs.reverse();
        for s in &mut spans {
            s.controls.reverse();
        }
        for a in &mut arcs {
            a.reverse();
        }
    }
    // Strict polar order of controls within every span implies positive
    // angular velocity (all paired terms in the Bernstein Wronskian).
    let center = std::array::from_fn(|i| {
        starts.iter().map(|p| &p[i]).sum::<Q>() / Q::from_integer(starts.len().into())
    });
    let mut directions = Vec::new();
    for a in &arcs {
        let rays: Vec<_> = a.iter().map(|h| sub(&point(h), &center)).collect();
        for (i, p) in rays.iter().enumerate() {
            if rays[i + 1..].iter().any(|q| !cross2(p, q).is_positive()) {
                return Err(Refusal::NotRadiallyOrdered);
            }
        }
        directions.push(rays[0].clone());
    }
    if !ordered(&directions, true) {
        return Err(Refusal::NotRadiallyOrdered);
    }
    Ok((spans, arcs))
}

// Unit end directions and the middle homogeneous control specify a
// circular quadratic without requiring a rational half-angle cosine.
fn corner(c: &Point, n: &Point, m: &Point, d: &Q) -> Result<Option<Arc>> {
    if n == m {
        return Ok(None);
    }
    if !cross2(n, m).is_positive() {
        return Err(Refusal::IndeterminatePolygon);
    }
    let w = (Q::one() + dot(n, m)) / Q::from_integer(2.into());
    let mid = std::array::from_fn(|k| (&n[k] + &m[k]) / (Q::one() + dot(n, m)));
    Ok(Some(vec![
        weighted(&shift(c, n, d), &Q::one()),
        weighted(&shift(c, &mid, d), &w),
        weighted(&shift(c, m, d), &w),
    ]))
}

fn exact_front(
    spans: &[RationalBezierSpan],
    arcs: &[Arc],
    distance_mm: RationalMeasure,
) -> Result<Option<Front>> {
    let edges: Vec<_> = arcs
        .iter()
        .flat_map(|a| a.windows(2).map(|p| sub(&point(&p[1]), &point(&p[0]))))
        .collect();
    if !ordered(&edges, false) {
        return Ok(None);
    }
    let mut out = Vec::new();
    for (s, (a, b)) in spans.iter().zip(pairs(arcs)) {
        let req = OffsetRequest {
            source: s.clone(),
            interval: [0, 1].map(|numerator| RationalMeasure {
                numerator,
                denominator: 1,
            }),
            side: OffsetSide::Right,
            distance_mm,
        };
        let built = match offset_planar_bezier(req) {
            Ok(v) => v,
            Err(OffsetRefusal::NormalLengthNotPolynomialSquare) => return Ok(None),
            Err(e) => return Err(Refusal::ExactConstruction(e)),
        };
        for span in built.spans {
            out.push(
                span.controls
                    .iter()
                    .map(|h| [h[0], h[1], h[3]].map(|x| Q::from_integer(x.into())))
                    .collect(),
            );
        }
        let c = point(&b[0]);
        let Some(n) = unit(&right(&sub(&c, &point(&a[a.len() - 2])))) else {
            return Ok(None);
        };
        let Some(m) = unit(&right(&sub(&point(&b[1]), &c))) else {
            return Ok(None);
        };
        out.extend(corner(&c, &n, &m, &measure(distance_mm))?);
    }
    Ok(Some(Front {
        distance_mm,
        arcs: out,
    }))
}

fn clearance(
    source: &[RationalBezierSpan],
    obstacles: &[RationalBezierSpan],
    margin: Q,
) -> Result<()> {
    let m = RationalMeasure {
        numerator: margin.numer().to_i128().ok_or(Refusal::InvalidDistances)?,
        denominator: margin.denom().to_i128().ok_or(Refusal::InvalidDistances)?,
    };
    for (i, a) in source.iter().enumerate() {
        for (j, b) in obstacles.iter().enumerate() {
            certify_band_clearance(a, a, b, m, ClearanceBudget::default()).map_err(|_| {
                Refusal::UnresolvedClearance {
                    source: i,
                    obstacle: j,
                }
            })?;
        }
    }
    Ok(())
}

/// Strictly increasing distances in mm. Each supplied planar obstacle may
/// also advance, by up to the largest distance plus the same error bound.
/// Empty obstacles qualify the isolated loop only. No partial family on error.
pub fn concentric_fronts(
    source: &[RationalBezierSpan],
    distances: &[RationalMeasure],
    obstacles: &[RationalBezierSpan],
) -> Result<Family> {
    if distances.is_empty()
        || distances.iter().any(|d| !d.is_positive())
        || distances.windows(2).any(|p| measure(p[0]) >= measure(p[1]))
    {
        return Err(Refusal::InvalidDistances);
    }
    if obstacles.iter().any(|s| !in_section(s)) {
        return Err(Refusal::InvalidSource);
    }
    let (spans, arcs) = prepare(source)?;
    let (fronts, error_mm, method) = if let Some(first) = exact_front(&spans, &arcs, distances[0])?
    {
        let mut fronts = vec![first];
        for &d in &distances[1..] {
            fronts.push(exact_front(&spans, &arcs, d)?.ok_or(Refusal::IndeterminatePolygon)?);
        }
        (
            fronts,
            Q::zero(),
            "exact convex rational normals and circular joins",
        )
    } else {
        let eps = measure(APPROX);
        if measure(distances[0]) <= eps {
            return Err(Refusal::InvalidDistances);
        }
        let base = envelope::polygon(&arcs, &eps)?;
        let fronts = distances
            .iter()
            .map(|&d| envelope::front(&base, d))
            .collect::<Result<_>>()?;
        (
            fronts,
            eps,
            "closed Bernstein capsules and exact convex parallel boundaries",
        )
    };
    let radius = measure(*distances.last().unwrap()) + &error_mm;
    clearance(source, obstacles, &radius + &radius)?;
    Ok(Family {
        fronts,
        error_mm,
        method,
        obstacle_spans_checked: obstacles.len(),
    })
}
