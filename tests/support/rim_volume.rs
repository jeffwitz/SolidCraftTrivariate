//! Independent volume check for generated, simple spline openings in planar caps.
use solidcraft_trivariate::{edge_ops::ConstructionReport, json::Json, nurbs_body::NurbsBody};
#[allow(dead_code)]
#[path = "../references/curved_rim_cases.rs"]
mod reference;

type Point = [f64; 4];

fn chord(a: Point, b: Point) -> f64 {
    (0..3)
        .map(|k| (a[k] / a[3] - b[k] / b[3]).powi(2))
        .sum::<f64>()
        .sqrt()
}

// Under orthogonal projection every scalar level has at most as many
// crossings on a positive-weight Bezier as on its control polygon (Descartes'
// sign rule). Integration over lines gives the control-polygon length upper
// bound. The endpoint chord is a lower bound. Bisect in homogeneous space.
fn length_bounds(poly: &[Point], depth: usize) -> [f64; 2] {
    if depth == 0 {
        return [
            chord(poly[0], poly[poly.len() - 1]),
            poly.windows(2).map(|p| chord(p[0], p[1])).sum(),
        ];
    }
    let mut row = poly.to_vec();
    let (mut left, mut right) = (Vec::new(), Vec::new());
    while !row.is_empty() {
        left.push(row[0]);
        right.push(row[row.len() - 1]);
        row = row
            .windows(2)
            .map(|p| std::array::from_fn(|a| (p[0][a] + p[1][a]) * 0.5))
            .collect();
    }
    right.reverse();
    let (a, b) = (
        length_bounds(&left, depth - 1),
        length_bounds(&right, depth - 1),
    );
    [a[0] + b[0], a[1] + b[1]]
}

pub fn aperture_length(source: &Json) -> [f64; 2] {
    let b = NurbsBody::from_legacy(source).unwrap();
    let mut sum = [0.; 2];
    let role = |r: &solidcraft_trivariate::nurbs_body::DesignBoundaryRegion, key| {
        r.lineage.field("role").and_then(Json::text) == Ok(key)
    };
    for wall in b
        .boundary_regions
        .iter()
        .filter(|r| role(r, "through_wall"))
    {
        let w = &wall.region;
        let Some(cap) = b
            .boundary_regions
            .iter()
            .find(|r| r.region.parent_id == w.parent_id && role(r, "cap_end"))
        else {
            continue;
        };
        let c = &cap.region;
        let p = b.parent(&w.parent_id).unwrap();
        let run = 3 - w.axis - c.axis;
        assert_eq!(p.shape[run], p.degrees[run] + 1);
        let curve = (0..p.shape[run])
            .map(|s| {
                let mut at = [0; 3];
                at[run] = s;
                for r in [w, c] {
                    if r.upper {
                        at[r.axis] = p.shape[r.axis] - 1;
                    }
                }
                p.controls[(at[0] * p.shape[1] + at[1]) * p.shape[2] + at[2]].map(|x| x as f64)
            })
            .collect::<Vec<_>>();
        let range = length_bounds(&curve, 7);
        sum[0] += range[0];
        sum[1] += range[1];
    }
    assert!(sum[0] > 0.);
    sum
}

pub fn check(report: &ConstructionReport, length: [f64; 2], size: f64, fillet: bool) {
    let c = &report.chains[0];
    let val = |m: solidcraft_trivariate::edge_ops::RationalMeasure| {
        m.numerator as f64 / m.denominator as f64
    };
    let deviation = c.approximation_bound_mm.map(val).unwrap_or(0.);
    let loss = -val(c.signed_volume_change_mm3);
    let range = length.map(|l| reference::removed_closed_curve_volume(fillet, l, size, true));
    // At every axial height the certified contact interpolation lies within
    // deviation of the ideal section. For these convex generated loops its
    // uncertain band is contained in the two-sided tube of the ideal boundary.
    let margin = 2. * size * deviation * (length[1] + std::f64::consts::TAU * (size + deviation))
        + c.signed_volume_error_bound_mm3.map(val).unwrap_or(0.)
        + 1e-9;
    assert!(
        (range[0] - margin..=range[1] + margin).contains(&loss),
        "reported {loss}, ideal {range:?}, envelope {margin}"
    );
}
