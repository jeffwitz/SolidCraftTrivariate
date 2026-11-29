//! Conservative whole-domain separation of a ruled offset band from a curve.
//! Positive-weight rational curves lie in their Euclidean control hulls. The
//! segment between paired source/offset points lies in the union hull; exact
//! subdivision therefore proves clearance of the whole band, not just its rims.
//! This is not a self-injectivity or winding certificate for a complete solid.
use super::{curves::RationalBezierSpan, RationalMeasure, RefusalCode};
use crate::exact::polynomial::split_bernstein_half;
use num_rational::BigRational as Q;
use num_traits::{One, Zero};

type Net = Vec<[Q; 4]>;
type Bounds = [[Q; 2]; 3];

#[derive(Debug, Clone, Copy)]
pub struct ClearanceBudget {
    pub max_nodes: usize,
    pub max_depth: usize,
}
impl Default for ClearanceBudget {
    fn default() -> Self {
        Self {
            max_nodes: 8191,
            max_depth: 32,
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BandClearanceCertificate {
    pub method: &'static str,
    pub visited_nodes: usize,
    pub separated_leaves: usize,
    pub max_depth: usize,
    pub requested_clearance_mm: RationalMeasure,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClearanceRefusal {
    pub code: RefusalCode,
    pub reason: &'static str,
    /// An unresolved parameter rectangle, not a claim of intersection.
    pub band_interval: [Q; 2],
    pub obstacle_interval: [Q; 2],
    pub visited_nodes: usize,
}

#[derive(Clone)]
struct Node {
    source: Net,
    offset: Net,
    obstacle: Net,
    band_interval: [Q; 2],
    obstacle_interval: [Q; 2],
    depth: usize,
}
fn refusal(
    code: RefusalCode,
    reason: &'static str,
    node: &Node,
    visited: usize,
) -> ClearanceRefusal {
    ClearanceRefusal {
        code,
        reason,
        band_interval: node.band_interval.clone(),
        obstacle_interval: node.obstacle_interval.clone(),
        visited_nodes: visited,
    }
}
fn net(span: &RationalBezierSpan) -> Option<Net> {
    if span.degree == 0
        || span.degree > 35
        || span.controls.len() != span.degree + 1
        || span.controls.iter().any(|h| h[3] <= 0)
    {
        return None;
    }
    Some(
        span.controls
            .iter()
            .map(|h| std::array::from_fn(|a| Q::from_integer(h[a].into())))
            .collect(),
    )
}
fn bounds(nets: &[&Net]) -> Bounds {
    let point = &nets[0][0];
    let mut result: Bounds =
        std::array::from_fn(|a| [&point[a] / &point[3], &point[a] / &point[3]]);
    for net in nets {
        for h in net.iter() {
            for a in 0..3 {
                let coordinate = &h[a] / &h[3];
                result[a][0] = result[a][0].clone().min(coordinate.clone());
                result[a][1] = result[a][1].clone().max(coordinate);
            }
        }
    }
    result
}
fn diameter_squared(b: &Bounds) -> Q {
    b.iter()
        .map(|axis| {
            let d = &axis[1] - &axis[0];
            &d * &d
        })
        .sum()
}
fn gap_squared(a: &Bounds, b: &Bounds) -> Q {
    (0..3)
        .map(|i| {
            let d = (&a[i][0] - &b[i][1])
                .max(&b[i][0] - &a[i][1])
                .max(Q::zero());
            &d * &d
        })
        .sum()
}
fn split(net: &Net) -> Result<(Net, Net), &'static str> {
    let mut left = vec![std::array::from_fn(|_| Q::zero()); net.len()];
    let mut right = left.clone();
    for axis in 0..4 {
        let row: Vec<_> = net.iter().map(|h| h[axis].clone()).collect();
        let (l, r) = split_bernstein_half(&row)?;
        for i in 0..net.len() {
            left[i][axis] = l[i].clone();
            right[i][axis] = r[i].clone();
        }
    }
    Ok((left, right))
}
fn children(node: Node, split_band: bool) -> Result<[Node; 2], &'static str> {
    let mut a = node.clone();
    let mut b = node;
    a.depth += 1;
    b.depth += 1;
    if split_band {
        let (l, r) = split(&a.source)?;
        a.source = l;
        b.source = r;
        let (l, r) = split(&a.offset)?;
        a.offset = l;
        b.offset = r;
        let mid = (&a.band_interval[0] + &a.band_interval[1]) / Q::from_integer(2.into());
        a.band_interval[1] = mid.clone();
        b.band_interval[0] = mid;
    } else {
        let (l, r) = split(&a.obstacle)?;
        a.obstacle = l;
        b.obstacle = r;
        let mid = (&a.obstacle_interval[0] + &a.obstacle_interval[1]) / Q::from_integer(2.into());
        a.obstacle_interval[1] = mid.clone();
        b.obstacle_interval[0] = mid;
    }
    Ok([a, b])
}

/// The source and offset must use the same increasing normalized parameter.
/// Any pair of points with matching t is covered, even with different weights
/// or degrees. Margin can include both construction error envelopes. Certified
/// separation proves no obstacle boundary lies in the swept band. A refusal
/// indicates unresolved clearance and does not assert a collision.
pub fn certify_band_clearance(
    source: &RationalBezierSpan,
    offset: &RationalBezierSpan,
    obstacle: &RationalBezierSpan,
    margin: RationalMeasure,
    budget: ClearanceBudget,
) -> Result<BandClearanceCertificate, ClearanceRefusal> {
    let mut root = Node {
        source: Vec::new(),
        offset: Vec::new(),
        obstacle: Vec::new(),
        band_interval: [Q::zero(), Q::one()],
        obstacle_interval: [Q::zero(), Q::one()],
        depth: 0,
    };
    let parsed = net(source).zip(net(offset)).zip(net(obstacle));
    let Some(((source, offset), obstacle)) = parsed else {
        return Err(refusal(
            RefusalCode::OffsetNotCertifiable,
            "invalid positive-weight control net",
            &root,
            0,
        ));
    };
    root.source = source;
    root.offset = offset;
    root.obstacle = obstacle;
    if margin.denominator <= 0 || margin.numerator < 0 {
        return Err(refusal(
            RefusalCode::OffsetNotCertifiable,
            "clearance margin must be nonnegative",
            &root,
            0,
        ));
    }
    let requested_clearance_mm = margin;
    let margin = Q::new(margin.numerator.into(), margin.denominator.into());
    let threshold = &margin * &margin;
    let mut stack = vec![root];
    let mut report = BandClearanceCertificate {
        method: "exact positive-weight control hulls and dyadic subdivision",
        visited_nodes: 0,
        separated_leaves: 0,
        max_depth: 0,
        requested_clearance_mm,
    };
    while let Some(node) = stack.pop() {
        if report.visited_nodes >= budget.max_nodes {
            return Err(refusal(
                RefusalCode::InteractionWithFeature,
                "clearance node budget exhausted; intersection unresolved",
                &node,
                report.visited_nodes,
            ));
        }
        report.visited_nodes += 1;
        report.max_depth = report.max_depth.max(node.depth);
        let band = bounds(&[&node.source, &node.offset]);
        let other = bounds(&[&node.obstacle]);
        if gap_squared(&band, &other) > threshold {
            report.separated_leaves += 1;
            continue;
        }
        if node.depth >= budget.max_depth {
            return Err(refusal(
                RefusalCode::InteractionWithFeature,
                "clearance depth budget exhausted; intersection unresolved",
                &node,
                report.visited_nodes,
            ));
        }
        // Alternate to avoid starving the other parameter when a broad band
        // remains wider than an obstacle, even after arbitrarily many splits.
        let split_band = if node.depth % 2 == 0 {
            diameter_squared(&band) >= diameter_squared(&other)
        } else {
            false
        };
        stack.extend(children(node.clone(), split_band).map_err(|_| {
            refusal(
                RefusalCode::OffsetNotCertifiable,
                "invalid subdivision",
                &node,
                report.visited_nodes,
            )
        })?);
    }
    Ok(report)
}
