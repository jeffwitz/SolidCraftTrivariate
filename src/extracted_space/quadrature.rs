//! Positive volume quadrature rules in the cell-local unit cube.
use crate::elasticity::Vector;

/// Two *fixed* transverse parameters of a rail; true denotes the upper side.
pub type Rail = [(usize, bool); 2];
pub type WeightedPoint = (Vector, f64);

/// Integrate along the tangent with Gauss and partition the transverse square
/// into two Duffy triangles at each certified corner. If opposite corners
/// require a split, subrectangles without a singular corner retain Gauss.
/// All weights include the change of variables to the local unit cube.
/// The physical map supplies the remaining Jacobian, including span scaling.
pub fn cell_points(
    gauss: &[(f64, f64)],
    rails: &[Rail],
) -> Result<Vec<WeightedPoint>, &'static str> {
    if gauss.is_empty()
        || gauss
            .iter()
            .any(|&(x, w)| !(x > 0. && x < 1. && w.is_finite() && w > 0.))
    {
        return Err("invalid unit interval quadrature");
    }
    let mut tensor = Vec::with_capacity(gauss.len().pow(3));
    for &(u, a) in gauss {
        for &(v, b) in gauss {
            for &(w, c) in gauss {
                tensor.push(([u, v, w], a * b * c));
            }
        }
    }
    if rails.is_empty() {
        return Ok(tensor);
    }
    let (axes, corners) = parallel_corners(rails)?;
    let mut points = Vec::new();
    let occupied = [
        [corners[0].contains(&true), corners[1].contains(&true)],
        [
            corners[0][0] || corners[1][0],
            corners[0][1] || corners[1][1],
        ],
    ];
    let count = occupied.map(|sides| if sides == [true, true] { 2 } else { 1 });
    let widths = count.map(|n| 1. / n as f64);
    let tangent = 3 - axes[0] - axes[1];
    for i in 0..count[0] {
        for j in 0..count[1] {
            let tile = [i, j];
            let upper: [bool; 2] = std::array::from_fn(|k| {
                if count[k] == 2 {
                    tile[k] == 1
                } else {
                    occupied[k][1]
                }
            });
            let singular = corners[usize::from(upper[0])][usize::from(upper[1])];
            for &([r, s, z], weight) in &tensor {
                let mut emit = |transverse: [f64; 2], jac: f64| {
                    let mut xyz = [0.; 3];
                    xyz[tangent] = z;
                    for k in 0..2 {
                        let d = if upper[k] {
                            1. - transverse[k]
                        } else {
                            transverse[k]
                        };
                        xyz[axes[k]] = (tile[k] as f64 + d) * widths[k];
                    }
                    points.push((xyz, weight * widths[0] * widths[1] * jac));
                };
                if singular {
                    emit([r, r * s], r);
                    emit([r * s, r], r);
                } else {
                    emit([r, s], 1.);
                }
            }
        }
    }
    Ok(points)
}

/// Partition by largest inward coordinate. Each pyramid has Jacobian r².
pub(crate) fn vertex_points(
    gauss: &[(f64, f64)],
    high: [bool; 3],
) -> Result<Vec<WeightedPoint>, &'static str> {
    let mut out = Vec::new();
    for ([r, s, t], weight) in cell_points(gauss, &[])? {
        for mut pos in [[r, r * s, r * t], [r * t, r, r * s], [r * s, r * t, r]] {
            for i in 0..3 {
                if high[i] {
                    pos[i] = 1. - pos[i];
                }
            }
            out.push((pos, weight * r * r));
        }
    }
    Ok(out)
}

fn parallel_corners(rails: &[Rail]) -> Result<([usize; 2], [[bool; 2]; 2]), &'static str> {
    let mut corners = [[false; 2]; 2];
    let mut axes = rails[0].map(|(axis, _)| axis);
    axes.sort_unstable();
    if axes[0] == axes[1] || axes[1] >= 3 {
        return Err("invalid singular rail axes");
    }
    for &rail in rails {
        let mut ordered = rail;
        ordered.sort_unstable_by_key(|&(axis, _)| axis);
        if ordered.map(|(axis, _)| axis) != axes {
            return Err("intersecting or nonparallel singular rails are unsupported");
        }
        let corner = &mut corners[usize::from(ordered[0].1)][usize::from(ordered[1].1)];
        if *corner {
            return Err("duplicate singular rail");
        }
        *corner = true;
    }
    Ok((axes, corners))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elasticity::gauss;

    #[test]
    fn graded_prisms_preserve_oriented_moments() {
        let mut seed = 173u64;
        for i in 0..60 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let axis = i % 3;
            let rail = [
                ((axis + 1) % 3, seed & 4 != 0),
                ((axis + 2) % 3, seed & 8 != 0),
            ];
            let base = cell_points(&gauss(5).unwrap(), &[rail]).unwrap();
            let pts = graded_axis(&base, axis, i % 2 == 0, 1 + (seed % 12) as usize).unwrap();
            assert!(pts
                .iter()
                .all(|(p, w)| *w > 0. && p.iter().all(|&x| x > 0. && x < 1.)));
            let moment: f64 = pts.iter().map(|(p, w)| w * p[0] * p[1] * p[2]).sum();
            assert!((moment - 0.125).abs() < 1e-13);
        }
        assert!(graded_axis(&[([0.; 3], 1.)], 0, false, 1).is_err());
    }

    #[test]
    fn oriented_partial_and_full_corner_layouts_integrate_analytic_moments() {
        // Every nonempty subset of the four corners, along every tangent axis.
        // Mirroring and swapping transverse directions must preserve the rule.
        for tangent in 0..3 {
            let a = (tangent + 1) % 3;
            let b = (tangent + 2) % 3;
            for mask in 1..16 {
                for reverse in [false, true] {
                    let rails: Vec<_> = (0..4)
                        .filter(|i| mask & (1 << i) != 0)
                        .map(|i| {
                            let mut r = [(a, i & 1 != 0), (b, i & 2 != 0)];
                            if reverse {
                                r.reverse();
                            }
                            r
                        })
                        .collect();
                    let weighted = cell_points(&gauss(5).unwrap(), &rails).unwrap();
                    assert!(weighted
                        .iter()
                        .all(|(p, w)| *w > 0. && p.iter().all(|x| *x > 0. && *x < 1.)));
                    let sum = weighted.iter().map(|(_, w)| w).sum::<f64>();
                    let moment = weighted
                        .iter()
                        .map(|([x, y, z], w)| w * x * y * y * z * z * z)
                        .sum::<f64>();
                    assert!((sum - 1.).abs() < 1e-13);
                    assert!((moment - 1. / 24.).abs() < 1e-14);
                }
            }
        }
    }

    #[test]
    fn first_order_singular_rail_integrates_to_twice_log_two() {
        let q = gauss(12).unwrap();
        for a in 0..3 {
            let b = (a + 1) % 3;
            for upper_a in [false, true] {
                for upper_b in [false, true] {
                    let weighted = cell_points(&q, &[[(a, upper_a), (b, upper_b)]]).unwrap();
                    let integral = weighted
                        .iter()
                        .map(|(p, w)| {
                            let s = if upper_a { 1. - p[a] } else { p[a] };
                            let t = if upper_b { 1. - p[b] } else { p[b] };
                            w / (s + t)
                        })
                        .sum::<f64>();
                    assert!((integral - 2. * std::f64::consts::LN_2).abs() < 2e-13);
                }
            }
        }
    }

    #[test]
    fn invalid_rail_sets_and_interval_rules_are_refused() {
        let q = gauss(3).unwrap();
        let rail = [(1, false), (2, false)];
        for bad in [
            vec![rail, rail],
            vec![rail, [(2, false), (0, true)]],
            vec![[(0, true), (0, false)]],
            vec![[(0, true), (3, false)]],
        ] {
            assert!(cell_points(&q, &bad).is_err());
        }
        for bad in [
            vec![],
            vec![(0., 1.)],
            vec![(1., 1.)],
            vec![(0.5, -1.)],
            vec![(f64::NAN, 1.)],
        ] {
            assert!(cell_points(&bad, &[]).is_err());
        }
    }
}

#[test]
fn vertex_pyramids_cover_unit_cube_in_each_orientation() {
    let g = crate::elasticity::gauss(4).unwrap();
    for mask in 0..8 {
        let high = std::array::from_fn(|i| mask & (1 << i) != 0);
        let points = vertex_points(&g, high).unwrap();
        assert_eq!(points.len(), 3 * 4usize.pow(3));
        for degree in 0..=3 {
            for axis in 0..3 {
                let integral = points
                    .iter()
                    .map(|(p, w)| w * p[axis].powi(degree))
                    .sum::<f64>();
                assert!((integral - 1. / f64::from(degree + 1)).abs() < 1e-12);
            }
        }
    }
}

/// Integrate in exactly the sectors used for the Bernstein lower bounds.
/// Each octant has volume 1/8. A positive corner needs no Duffy transform.
pub(crate) fn sector_points(
    gauss: &[(f64, f64)],
    corners: &[crate::nurbs_body::map_class::SectorCorner],
) -> Result<Vec<WeightedPoint>, &'static str> {
    let tensor = cell_points(gauss, &[])?;
    let mut out = Vec::with_capacity((8 + 5 * corners.len()) * tensor.len());
    for mask in 0..8 {
        let upper = [0, 1, 2].map(|a| mask & (1 << a) != 0);
        let emit = |v: Vector| [0, 1, 2].map(|a| if upper[a] { 1. - v[a] / 2. } else { v[a] / 2. });
        let Some(corner) = corners.iter().find(|c| c.upper == upper) else {
            out.extend(tensor.iter().map(|&(v, w)| (emit(v), w / 8.)));
            continue;
        };
        for axes in crate::nurbs_body::map_class::ORDERS {
            for &([r, s, t], weight) in &tensor {
                let mut x = [0.; 3];
                let mut jac = r * r * s / 8.;
                for (a, y) in axes.into_iter().zip([r, r * s, r * s * t]) {
                    x[a] = match corner.powers[a] {
                        1 => y,
                        2 => {
                            jac *= 2. * y;
                            y * y
                        }
                        _ => return Err("invalid sector power"),
                    };
                }
                let p = emit(x);
                if p.iter().any(|&v| v <= 0. || v >= 1.) {
                    return Err("sector point rounded to boundary");
                }
                out.push((p, weight * jac));
            }
        }
    }
    Ok(out)
}

#[test]
fn powered_octants_preserve_cube_moments() {
    use crate::nurbs_body::map_class::SectorCorner;
    let g = crate::elasticity::gauss(8).unwrap();
    for mask in 0..8 {
        let upper = [0, 1, 2].map(|a| mask & (1 << a) != 0);
        let points = sector_points(
            &g,
            &[SectorCorner {
                upper,
                powers: [2, 1, 2],
            }],
        )
        .unwrap();
        let sum: f64 = points.iter().map(|([x, y, z], w)| x * y * z * w).sum();
        assert!((sum - 0.125).abs() < 1e-12);
        assert!(points.iter().all(|(_, w)| *w > 0.));
    }
}

/// Only split an independent tensor axis, never either Duffy coordinate.
pub(crate) fn graded_axis(
    points: &[WeightedPoint],
    axis: usize,
    upper: bool,
    depth: usize,
) -> Result<Vec<WeightedPoint>, &'static str> {
    let mut out = Vec::with_capacity(points.len() * (depth + 1));
    let mut hi = 1.;
    for layer in 0..=depth {
        let lo = if layer == depth { 0. } else { hi / 4. };
        for &(mut p, w) in points {
            let d = lo + (hi - lo) * p[axis];
            p[axis] = if upper { 1. - d } else { d };
            if !(p[axis] > 0. && p[axis] < 1.) {
                return Err("graded point rounded to boundary");
            }
            out.push((p, w * (hi - lo)));
        }
        hi = lo;
    }
    Ok(out)
}
