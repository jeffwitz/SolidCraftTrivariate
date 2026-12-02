//! Conservative exact separation of added material from every other parent.

#[cfg(test)]
mod tests;

use super::*;
use crate::exact::{
    bezier::Q,
    frame::difference,
    planar::{orient, signed_area, Point},
    vector::dot3_q,
};
use num_traits::Zero;

fn convex_hull(mut points: Vec<Point>) -> Vec<Point> {
    points.sort();
    points.dedup();
    if points.len() < 3 {
        return points;
    }
    let mut lower: Vec<Point> = Vec::new();
    for point in &points {
        while lower.len() > 1
            && orient(&lower[lower.len() - 2], &lower[lower.len() - 1], point) <= Q::zero()
        {
            lower.pop();
        }
        lower.push(point.clone());
    }
    let mut upper: Vec<Point> = Vec::new();
    for point in points.iter().rev() {
        while upper.len() > 1
            && orient(&upper[upper.len() - 2], &upper[upper.len() - 1], point) <= Q::zero()
        {
            upper.pop();
        }
        upper.push(point.clone());
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

fn separated(a: &[Point], b: &[Point]) -> bool {
    [(a, b), (b, a)].into_iter().any(|(polygon, other)| {
        (0..polygon.len()).any(|i| {
            other
                .iter()
                .all(|p| orient(&polygon[i], &polygon[(i + 1) % polygon.len()], p) < Q::zero())
        })
    })
}

#[cfg(test)]
pub(super) fn check(body: &NurbsBody, edited: &EditedFold) -> Result<()> {
    check_excluding(body, edited, &BTreeSet::new())
}

pub(super) fn check_excluding(
    body: &NurbsBody,
    edited: &EditedFold,
    coupled: &BTreeSet<String>,
) -> Result<()> {
    if !edited.material_added {
        return Ok(());
    }
    let normal = edited.sweep.each_ref().map(|x| x / &edited.edge_height);
    let project = |p: &crate::exact::frame::Point3| {
        let relative = difference(p, &edited.corner);
        (
            edited
                .metric_basis
                .each_ref()
                .map(|axis| dot3_q(&relative, axis)),
            dot3_q(&relative, &normal),
        )
    };
    let mut triangle = edited
        .contact_triangle
        .iter()
        .map(|p| project(p).0)
        .collect::<Vec<_>>();
    if signed_area(&triangle) < Q::zero() {
        triangle.reverse();
    }
    for parent in body
        .parents
        .iter()
        .filter(|p| p.id != edited.parent.id && !coupled.contains(&p.id))
    {
        let projected = parent
            .controls
            .iter()
            .map(|h| {
                let point = std::array::from_fn(|a| Q::new(h[a].into(), h[3].into()));
                project(&point)
            })
            .collect::<Vec<_>>();
        let low = projected
            .iter()
            .map(|p| &p.1)
            .min()
            .ok_or_else(|| error(RefusalCode::OperandNotNative, "empty neighboring parent"))?;
        let high = projected.iter().map(|p| &p.1).max().unwrap();
        // Equality may create a new physical cap contact without an N2
        // interface. Only a strictly disjoint axial interval proves clearance.
        if high < &Q::zero() || low > &edited.edge_height {
            continue;
        }
        let hull = convex_hull(projected.into_iter().map(|p| p.0).collect());
        if !separated(&triangle, &hull) {
            return Err(error(
                RefusalCode::InteractionWithFeature,
                format!(
                    "added-material prism has no strict convex-hull separation from parent {}",
                    parent.id
                ),
            ));
        }
    }
    Ok(())
}
