//! Cap treatments as spans of the existing layer parent, with a localized
//! height map per treatment (embedded cap contract, S2).
//!
//! In height the parent uses the linear parameter of its layer, broken at
//! every treatment height (rational knots). Each treatment `g` keeps its own
//! exact profile `(q_g, p_g, h_g)` (weight, offset numerator, height
//! numerator) on its own interval, restricted exactly to each span. With the
//! common weight `Q = prod q_g`, a planar control `(X, Y, W)`, the offset
//! direction `W D_g` and the localization `S_g = W sigma_g` (one on the
//! treated contours of `g`, zero on every other contour):
//!
//! `X Q + sum_g W Dx_g p_g prod_{h != g} q_h`,
//! `Z = W Q z_l + sum_g S_g (h_g prod_{h != g} q_h - Q z_l)`, `W Q`.
//!
//! On a contour of `g` this is the profile of `g` (height `h_g / q_g`); on
//! every other contour, and on protected sides, the height stays linear, so
//! treatments of different contours are independent. The treated spans are
//! certified on their real 3D cells (`jacobian3`).

use super::caps::{sizes, CapTreatment};
use super::coons::CoonsPatch;
use super::geometry::H;
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::exact::polynomial::{self as poly, Polynomial};
use crate::nurbs_volume::NurbsVolume;
use num_traits::{One, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// One treatment as seen by a parent: the patch moved by the full offset,
/// the unit-translation patch (localization), the treatment, and the patch
/// sides lying on its contours (`(axis, upper, interval along the side)`).
pub(crate) struct CapInput<'a> {
    pub moved: CoonsPatch,
    pub unit: CoonsPatch,
    pub cap: &'a CapTreatment,
    pub walls: Vec<(usize, bool, [Q; 2])>,
}
type Elevate = dyn Fn([usize; 2], &[H], [usize; 2]) -> Result<Vec<H>>;
type Knots = dyn Fn(&[Q], usize) -> Result<Vec<crate::constraint_system::Ratio>>;

/// A cap interval is measured in physical height, independently of the
/// pre-existing layer containing it.
pub(super) fn interval(z: &[Q; 2], cap: &CapTreatment) -> Result<[Q; 2]> {
    let b = sizes(cap.operation)?[1].clone();
    if &z[1] - &z[0] < b {
        return Err("cap_treatment_crosses_layer");
    }
    Ok(if cap.upper {
        [&z[1] - b, z[1].clone()]
    } else {
        [z[0].clone(), &z[0] + b]
    })
}

/// Exact profile of a treatment over its own height interval `[z0, z1]`, as
/// Bernstein rows `(q, p, h)` in the interval's linear parameter.
pub(super) fn profile(cap: &CapTreatment, range: &[Q; 2]) -> Result<[Vec<Q>; 3]> {
    let a = sizes(cap.operation)?[0].clone();
    let (one, zero, two) = (Q::one(), Q::zero(), Q::from_integer(2.into()));
    let [z0, z1] = range.clone();
    Ok(match (cap.operation, cap.upper) {
        (EdgeOperation::Fillet { .. }, true) => [
            vec![one.clone(), one, two.clone()],
            vec![zero.clone(), zero, &two * a],
            vec![z0, z1.clone(), &two * &z1],
        ],
        (EdgeOperation::Fillet { .. }, false) => [
            vec![two.clone(), one.clone(), one],
            vec![&two * a, zero.clone(), zero],
            vec![&two * &z0, z0, z1],
        ],
        (EdgeOperation::Chamfer { .. }, upper) => [
            vec![one.clone(), one],
            if upper { vec![zero, a] } else { vec![a, zero] },
            vec![z0, z1],
        ],
    })
}

/// One span in height: the weight `Q`, the base height term `Q z_l`, and per
/// treatment the offset term and the localized height term (power basis in
/// the span parameter).
struct Span {
    range: [Q; 2],
    treated: bool,
    weight: Polynomial,
    base: Polynomial,
    offsets: Vec<Polynomial>,
    heights: Vec<Polynomial>,
}

fn product(polys: impl Iterator<Item = Polynomial>) -> Polynomial {
    polys.fold(vec![Q::one()], |a, b| poly::mul(&a, &b))
}

fn span(range: [Q; 2], treatments: &[CapInput<'_>], z: &[Q; 2]) -> Result<Span> {
    let line: Polynomial = vec![range[0].clone(), &range[1] - &range[0]];
    let mut rows = Vec::with_capacity(treatments.len());
    for t in treatments {
        let own = interval(z, t.cap)?;
        if own[0] <= range[0] && range[1] <= own[1] {
            let length = &own[1] - &own[0];
            let (ta, tb) = (
                (&range[0] - &own[0]) / &length,
                (&range[1] - &own[0]) / &length,
            );
            let restrict = |c: &[Q]| -> Result<Polynomial> {
                Ok(poly::bernstein_to_power(&poly::restrict_bernstein(
                    c, &ta, &tb,
                )?))
            };
            let [q, p, h] = profile(t.cap, &own)?;
            rows.push((true, restrict(&q)?, restrict(&p)?, restrict(&h)?));
        } else {
            rows.push((false, vec![Q::one()], vec![Q::zero()], line.clone()));
        }
    }
    let weight = product(rows.iter().map(|r| r.1.clone()));
    let others = |g: usize| {
        product(
            rows.iter()
                .enumerate()
                .filter(|(h, _)| *h != g)
                .map(|(_, r)| r.1.clone()),
        )
    };
    let base = poly::mul(&weight, &line);
    let offsets = (0..rows.len())
        .map(|g| poly::mul(&rows[g].2, &others(g)))
        .collect();
    let heights = (0..rows.len())
        .map(|g| poly::sub(&poly::mul(&rows[g].3, &others(g)), &base))
        .collect();
    Ok(Span {
        range,
        treated: rows.iter().any(|r| r.0),
        weight,
        base,
        offsets,
        heights,
    })
}

/// Ordered spans of a parent: the layer broken at every treatment height.
fn spans(z: &[Q; 2], treatments: &[CapInput<'_>]) -> Result<Vec<Span>> {
    let mut breaks = vec![z[0].clone(), z[1].clone()];
    for t in treatments {
        breaks.extend(interval(z, t.cap)?);
    }
    let (lower, upper): (Vec<_>, Vec<_>) = treatments.iter().partition(|t| !t.cap.upper);
    let top = lower
        .iter()
        .map(|t| interval(z, t.cap).map(|i| i[1].clone()))
        .collect::<Result<Vec<_>>>()?;
    let bottom = upper
        .iter()
        .map(|t| interval(z, t.cap).map(|i| i[0].clone()))
        .collect::<Result<Vec<_>>>()?;
    if top.iter().any(|a| bottom.iter().any(|b| a > b)) {
        return Err("cap_treatment_layers_overlap");
    }
    breaks.sort();
    breaks.dedup();
    breaks
        .windows(2)
        .map(|w| span([w[0].clone(), w[1].clone()], treatments, z))
        .collect()
}

fn grids(
    base: &CoonsPatch,
    treatments: &[CapInput<'_>],
    target: [usize; 2],
    elevate: &Elevate,
) -> Result<Vec<(H, Vec<H>)>> {
    let [pu, pv] = target;
    let (nu, nv) = (base.u_breaks.len() - 1, base.v_breaks.len() - 1);
    let sv = pv * nv + 1;
    let mut grid = vec![None; (pu * nu + 1) * sv];
    for (c, (degree, net)) in base.nets.iter().enumerate() {
        let e0 = elevate(*degree, net, target)?;
        let moved = treatments
            .iter()
            .map(|t| {
                let ((d, n), (du, nu)) = (&t.moved.nets[c], &t.unit.nets[c]);
                Ok((
                    elevate(*d, n, target)?,
                    elevate(*du, nu, target)?,
                    sizes(t.cap.operation)?[0].clone(),
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        for i in 0..=pu {
            for j in 0..=pv {
                let k = i * (pv + 1) + j;
                let mut directions = Vec::new();
                for (e1, e2, a) in &moved {
                    if e0[k][2] != e1[k][2] || e0[k][2] != e2[k][2] || e0[k][1] != e2[k][1] {
                        return Err("cap_treatment_weights_changed");
                    }
                    // (W Dx, W Dy, W sigma).
                    directions.push([
                        (&e1[k][0] - &e0[k][0]) / a,
                        (&e1[k][1] - &e0[k][1]) / a,
                        &e2[k][0] - &e0[k][0],
                    ]);
                }
                let value = (e0[k].clone(), directions);
                let slot = &mut grid[((c / nv) * pu + i) * sv + (c % nv) * pv + j];
                if slot.as_ref().is_some_and(|old| old != &value) {
                    return Err("section_patches_cells_not_conforming");
                }
                *slot = Some(value);
            }
        }
    }
    grid.into_iter()
        .map(|v| v.ok_or("section_patches_incomplete_net"))
        .collect()
}

/// One parent with its cap treatments (both sides, any contours).
pub(crate) fn parent(
    id: String,
    base: &CoonsPatch,
    treatments: &[CapInput<'_>],
    z: &[Q; 2],
    at_least: [usize; 2],
    elevate: &Elevate,
    knots: &Knots,
    certified: bool,
) -> Result<NurbsVolume> {
    for t in treatments {
        for patch in [&t.moved, &t.unit] {
            if base.nets.len() != patch.nets.len()
                || base.u_breaks != patch.u_breaks
                || base.v_breaks != patch.v_breaks
            {
                return Err("cap_treatment_layout_changed");
            }
        }
    }
    let degree_of = |k: usize| {
        std::iter::once(base)
            .chain(treatments.iter().flat_map(|t| [&t.moved, &t.unit]))
            .flat_map(|p| &p.nets)
            .map(|(d, _)| d[k])
            .max()
            .unwrap_or(1)
            .max(at_least[k])
    };
    // A fillet's localization needs interior controls (bubble below).
    let fillet = treatments
        .iter()
        .any(|t| matches!(t.cap.operation, EdgeOperation::Fillet { .. }));
    let least = if fillet { 2 } else { 1 };
    let (pu, pv) = (degree_of(0).max(least), degree_of(1).max(least));
    let mut grid = grids(base, treatments, [pu, pv], elevate)?;
    if fillet {
        // sigma' = sigma - (sum of interior w_k B_k) / (2 W): unchanged on
        // every side of the parent (interfaces and neighbours untouched),
        // strictly below one inside, so that a patch between two treated
        // walls is not localized everywhere (no singular cap face).
        let (nu, nv) = (
            pu * (base.u_breaks.len() - 1) + 1,
            pv * (base.v_breaks.len() - 1) + 1,
        );
        let half = Q::new(1.into(), 2.into());
        for (k, (h, directions)) in grid.iter_mut().enumerate() {
            let (i, j) = (k / nv, k % nv);
            if i == 0 || j == 0 || i + 1 == nu || j + 1 == nv {
                continue;
            }
            for d in directions.iter_mut() {
                d[2] = &d[2] - &half * &h[2];
            }
        }
    }
    let spans = spans(z, treatments)?;
    let pw = spans
        .iter()
        .flat_map(|s| {
            std::iter::once(&s.weight)
                .chain(std::iter::once(&s.base))
                .chain(&s.offsets)
                .chain(&s.heights)
        })
        .map(poly::degree)
        .max()
        .unwrap_or(1)
        .max(1);
    let bern = |p: &Polynomial| poly::power_to_bernstein(p, pw);
    let mut rows = Vec::with_capacity(spans.len());
    for s in &spans {
        rows.push((
            bern(&s.weight)?,
            bern(&s.base)?,
            s.offsets.iter().map(bern).collect::<Result<Vec<_>>>()?,
            s.heights.iter().map(bern).collect::<Result<Vec<_>>>()?,
        ));
    }
    let nw = pw * spans.len() + 1;
    let mut controls = Vec::with_capacity(grid.len() * nw);
    for (h, directions) in &grid {
        let mut previous: Option<[Q; 4]> = None;
        for (weight, height, offsets, heights) in &rows {
            for k in 0..=pw {
                let (mut x, mut y) = (&h[0] * &weight[k], &h[1] * &weight[k]);
                let mut zz = &h[2] * &height[k];
                for (g, d) in directions.iter().enumerate() {
                    x += &d[0] * &offsets[g][k];
                    y += &d[1] * &offsets[g][k];
                    zz += &d[2] * &heights[g][k];
                }
                let row = [x, y, zz, &h[2] * &weight[k]];
                if k == 0 {
                    if let Some(p) = previous.take() {
                        // Consecutive spans share their joint row exactly.
                        if p != row {
                            return Err("cap_treatment_span_joint");
                        }
                        continue;
                    }
                }
                if k == pw {
                    previous = Some(row.clone());
                }
                controls.push(row);
            }
        }
    }
    let mut breaks = vec![Q::zero()];
    for s in &spans {
        breaks.push((&s.range[1] - &z[0]) / (&z[1] - &z[0]));
    }
    let volume = NurbsVolume {
        id,
        degrees: [pu, pv, pw],
        knots: [
            knots(&base.u_breaks, pu)?,
            knots(&base.v_breaks, pv)?,
            knots(&breaks, pw)?,
        ],
        shape: [
            pu * (base.u_breaks.len() - 1) + 1,
            pv * (base.v_breaks.len() - 1) + 1,
            nw,
        ],
        controls: crate::curved_skeleton::integral_controls(&controls)
            .map_err(|_| "cap_treatment_offset_exceeds_native_integers")?,
    };
    volume
        .validate()
        .map_err(|_| "section_patches_invalid_parent")?;
    let treated: Vec<[Q; 2]> = spans
        .iter()
        .zip(breaks.windows(2))
        .filter(|(s, _)| s.treated)
        .map(|(_, w)| [w[0].clone(), w[1].clone()])
        .collect();
    // A trusted replay of an accepted history skips the certificate (the
    // host comparison of the rebuilt boundary still applies).
    if certified {
        certify(&volume, base, &grid, [pu, pv], treatments, z, &treated)?;
    }
    Ok(volume)
}

/// Certify the 3D cells of the treated spans. Zeros are admitted on the
/// contact rail of each fillet (its treated walls at its cap) and on the
/// vertical rails over flat corners of the planar section (D4). The other
/// spans are the original linear extrusion of a certified section.
fn certify(
    volume: &NurbsVolume,
    base: &CoonsPatch,
    grid: &[(H, Vec<H>)],
    degrees: [usize; 2],
    treatments: &[CapInput<'_>],
    z: &[Q; 2],
    treated: &[[Q; 2]],
) -> Result<()> {
    use super::jacobian3::Rail;
    use crate::nurbs_volume::rational;
    let cells = volume
        .extract_bezier()
        .map_err(|_| "cap_treatment_cell_extraction")?;
    let [pu, pv] = degrees;
    let sv = pv * (base.v_breaks.len() - 1) + 1;
    let point = |i: usize, j: usize| {
        let h = &grid[i * sv + j].0;
        [&h[0] / &h[2], &h[1] / &h[2]]
    };
    let w_of = |v: &Q| (v - &z[0]) / (&z[1] - &z[0]);
    for cell in &cells {
        let dom: [[Q; 2]; 3] = cell.domain.clone().map(|[a, b]| [rational(a), rational(b)]);
        if !treated
            .iter()
            .any(|t| t[0] <= dom[2][0] && dom[2][1] <= t[1])
        {
            continue;
        }
        let mut rails: Vec<Rail> = Vec::new();
        let cu = base
            .u_breaks
            .iter()
            .position(|b| *b == dom[0][0])
            .ok_or("cap_treatment_cell_breaks")?;
        let cv = base
            .v_breaks
            .iter()
            .position(|b| *b == dom[1][0])
            .ok_or("cap_treatment_cell_breaks")?;
        for (g, t) in treatments.iter().enumerate() {
            if !matches!(t.cap.operation, EdgeOperation::Fillet { .. }) {
                continue;
            }
            let own = interval(z, t.cap)?;
            let at_cap = if t.cap.upper {
                dom[2][1] == w_of(&own[1])
            } else {
                dom[2][0] == w_of(&own[0])
            };
            if !at_cap {
                continue;
            }
            // Cell corners on the treated contour at the cap (sigma = 1):
            // points of the contact curve (ends of a neighbour's rail).
            for hu in [false, true] {
                for hv in [false, true] {
                    let i = cu * pu + if hu { pu } else { 0 };
                    let j = cv * pv + if hv { pv } else { 0 };
                    let (h, d) = &grid[i * sv + j];
                    if d[g][2] == h[2] {
                        rails.push([Some(hu), Some(hv), Some(t.cap.upper)]);
                    }
                }
            }
            for (axis, upper, along) in &t.walls {
                let side = if *upper {
                    dom[*axis][1].is_one()
                } else {
                    dom[*axis][0].is_zero()
                };
                let free = &dom[1 - axis];
                if side && along[0] <= free[0] && free[1] <= along[1] {
                    let mut rail: Rail = [None; 3];
                    rail[*axis] = Some(*upper);
                    rail[2] = Some(t.cap.upper);
                    rails.push(rail);
                }
            }
        }
        // Flat corners of the planar section under this cell.
        for hu in [false, true] {
            for hv in [false, true] {
                let i = cu * pu + if hu { pu } else { 0 };
                let j = cv * pv + if hv { pv } else { 0 };
                let ni = if hu { i - 1 } else { i + 1 };
                let nj = if hv { j - 1 } else { j + 1 };
                let c = point(i, j);
                let (a, b) = (point(ni, j), point(i, nj));
                let cross = (&a[0] - &c[0]) * (&b[1] - &c[1]) - (&a[1] - &c[1]) * (&b[0] - &c[0]);
                if cross.is_zero() {
                    rails.push([Some(hu), Some(hv), None]);
                }
            }
        }
        match super::jacobian3::cap_verdict(cell.block.degrees, &cell.block.controls, &rails) {
            super::jacobian3::Verdict::Certified => {}
            super::jacobian3::Verdict::Negative(_) => return Err("cap_treatment_cell_folds"),
            super::jacobian3::Verdict::Inconclusive => {
                return Err("cap_treatment_cell_inconclusive")
            }
        }
    }
    Ok(())
}
