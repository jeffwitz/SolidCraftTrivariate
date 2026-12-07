//! Embedded cap treatment of a native body (no recipe, no planner).
//!
//! Input: an existing `NurbsBody`, the design feature of one contour's wall
//! and the cap side, an operation. Output: a candidate body in which only
//! the parents of the treatment support are edited; every other parent is
//! returned unchanged (same data, not rebuilt).
//!
//! Construction, on each support parent (a vertical extrusion of a planar
//! polynomial section, read from its own controls):
//!
//! - the homogeneous displacement field `W D` (per unit offset) and the
//!   localization `S = W sigma` are fixed on the parent's four sides from
//!   the treated contour and extended inside by Coons interpolation of the
//!   control nets. On a treated piece they are exact: a straight piece moves
//!   by its rational unit normal (node miters at corners, interpolated
//!   linearly), a circular arc concentrically, `W D = s (X - c W) / rho`
//!   (same degree and weights; centre and radius detected exactly from the
//!   piece's own controls). Elsewhere they interpolate the node values
//!   linearly (zero at nodes off the contour);
//! - in the treatment span `t` of height `b` next to the cap the map is
//!   `(X q + W Dx p, Y q + W Dy p, W q z_l + S (h - q z_l), W q)` with the
//!   profile `delta = p / q`, `z_f = h / q` and the linear height `z_l`: on
//!   protected sides (`D = sigma = 0`) it is the original linear map up to
//!   the gauge `q`, so neighbours are untouched;
//! - every Bézier cell of the edited parents is certified exactly
//!   (`jacobian3`), with zeros admitted only on declared rails: the fillet
//!   contact rail (treated wall at the cap, and cell corners on the contour
//!   at the cap), and vertical rails above section corners where the planar
//!   Jacobian already vanishes (D4).
//!
//! Qualified class (refused otherwise, explicitly): straight pieces with
//! rational unit normals and circular arcs with rational centre and radius
//! (a corner between an arc and another piece must be tangent); support
//! parents whose free span next to the cap is a linear extrusion (each
//! vertical column with its own planar weight) with C0 Bézier knots. Other
//! curves (splines) are the next class (certified approximation).

mod contour;

use super::caps::sizes;
use super::jacobian3::{self, Rail};
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::json::{object, Json};
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_volume::{rational, NurbsVolume};
use contour::{cross, fit_curves, node_field, q, side_row, sub, treated_pieces, Extrusion, P};
use num_traits::{One, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;

/// The walls of one contour (by their design feature) and the cap side.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NativeCapSelection {
    pub wall_feature: String,
    pub upper: bool,
}

/// An accepted embedded edit.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCapEdit {
    pub body: NurbsBody,
    /// Edited parents (the treatment support), in body order.
    pub changed: Vec<String>,
    /// Interfaces between an edited parent and an unchanged one.
    pub protected_interfaces: usize,
    /// Bézier cells certified exactly.
    pub certified_cells: usize,
}

pub(super) const WALLS: [&str; 3] = ["lateral", "through_wall", "pocket_wall"];

/// The treatment profile in `t` at degree `r`: (q, p, h, q z_l), Bernstein.
fn profile(cap_upper: bool, op: EdgeOperation, zt: &[Q; 2], target: usize) -> Result<[Vec<Q>; 4]> {
    let [a, b] = sizes(op)?;
    let elevate = |c: &[Q], r: usize| -> Vec<Q> {
        let rows: Vec<[Q; 1]> = c.iter().map(|v| [v.clone()]).collect();
        crate::exact::bezier::elevate(&rows, r)
            .expect("elevation")
            .into_iter()
            .map(|[v]| v)
            .collect()
    };
    let two = q(2);
    let zl = [zt[0].clone(), &zt[0] + &b];
    let (r, qq, pp, hh) = match (op, cap_upper) {
        (EdgeOperation::Chamfer { .. }, upper) => (
            1,
            vec![Q::one(), Q::one()],
            if upper {
                vec![Q::zero(), a.clone()]
            } else {
                vec![a.clone(), Q::zero()]
            },
            zl.to_vec(),
        ),
        (EdgeOperation::Fillet { .. }, true) => (
            3,
            vec![Q::one(), Q::one(), two.clone()],
            vec![Q::zero(), Q::zero(), &two * &a],
            vec![zt[0].clone(), &zt[0] + &b, &two * (&zt[0] + &b)],
        ),
        (EdgeOperation::Fillet { .. }, false) => (
            3,
            vec![two.clone(), Q::one(), Q::one()],
            vec![&two * &a, Q::zero(), Q::zero()],
            vec![&two * &zt[0], zt[0].clone(), &zt[0] + &b],
        ),
    };
    // q z_l: product of Bernstein polynomials of degrees deg(q) and 1 (a
    // chamfer has q = 1, so q z_l = z_l).
    let qz = if matches!(op, EdgeOperation::Chamfer { .. }) {
        zl.to_vec()
    } else {
        let n = qq.len() - 1;
        let mut qz = vec![Q::zero(); n + 2];
        for i in 0..=n {
            for j in 0..=1 {
                let c = binomial(n, i) * binomial(1, j) / binomial(n + 1, i + j);
                qz[i + j] += &qq[i] * &zl[j] * c;
            }
        }
        qz
    };
    let t = target.max(r);
    Ok([
        elevate(&qq, t),
        elevate(&pp, t),
        elevate(&hh, t),
        elevate(&qz, t),
    ])
}

fn binomial(n: usize, k: usize) -> Q {
    let mut r = Q::one();
    for i in 0..k {
        r = r * q((n - i) as i64) / q((i + 1) as i64);
    }
    r
}

/// Edit the support parents of a cap treatment of one contour.
pub fn edit_cap(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
) -> Result<NativeCapEdit> {
    let upper = selection.upper;
    let [a, b] = sizes(operation)?;
    // Certified direction bound of curve pieces for an offset of `a`.
    let eps = super::caps::approx() / &a;
    let pieces = treated_pieces(body, &selection.wall_feature, upper)?;
    let nodes = node_field(&pieces)?;
    let fits = fit_curves(&pieces, &nodes, &eps)?;
    let treated: BTreeMap<String, Vec<(usize, bool)>> =
        pieces.iter().fold(BTreeMap::new(), |mut m, piece| {
            let e: &mut Vec<(usize, bool)> = m.entry(piece.parent.clone()).or_default();
            if !e.contains(&(piece.axis, piece.upper)) {
                e.push((piece.axis, piece.upper));
            }
            m
        });
    // Support: parents at the cap with a boundary node on the treated
    // contour.
    let cap_z = pieces[0].cap.clone();
    let mut support = Vec::new();
    for parent in &body.parents {
        let Ok(e) = Extrusion::read(parent, upper) else {
            // Not qualified: refused if it touches the contour at the cap (a
            // control on a node), never skipped silently.
            let touches = parent.controls.iter().any(|c| {
                c[3] != 0
                    && Q::new(c[2].into(), c[3].into()) == cap_z
                    && nodes.contains_key(&[
                        Q::new(c[0].into(), c[3].into()),
                        Q::new(c[1].into(), c[3].into()),
                    ])
            });
            if touches || treated.contains_key(&parent.id) {
                return Err("native_cap_support_parent_unsupported");
            }
            continue;
        };
        if e.z[usize::from(upper)] != cap_z {
            continue;
        }
        let touches = (0..2).any(|fixed| {
            [false, true].iter().any(|&side| {
                let free = 1 - fixed;
                (0..e.breaks[free].len())
                    .any(|m| nodes.contains_key(&e.side_point(fixed, side, e.node_index(free, m))))
            })
        });
        if touches || treated.contains_key(&parent.id) {
            support.push(e);
        }
    }
    let mut edited: BTreeMap<String, NurbsVolume> = BTreeMap::new();
    let mut splits: BTreeMap<String, Split> = BTreeMap::new();
    let mut certified_cells = 0;
    for e in support {
        let r = match operation {
            EdgeOperation::Fillet { .. } => 3,
            EdgeOperation::Chamfer { .. } => 1,
        };
        let rr = r.max(e.parent.degrees[2]);
        // Exact degree elevation: along a side carrying fitted directions
        // to their degree, along w to the profile's degree (interfaces with
        // unchanged neighbours are compared on common elevations).
        let mut target = [e.parent.degrees[0], e.parent.degrees[1], rr];
        for ((parent, axis, _, _), d) in &fits {
            if parent == &e.parent.id {
                target[1 - axis] = target[1 - axis].max(d.len() - 1);
            }
        }
        let e = if target != e.parent.degrees {
            let mut elevated = e.parent.clone();
            for (axis, &degree) in target.iter().enumerate() {
                if elevated.degrees[axis] < degree {
                    elevated = elevated
                        .elevate_degree(axis, degree)
                        .map_err(|_| "native_cap_elevation")?;
                }
            }
            Extrusion::read(&elevated, upper)?
        } else {
            e
        };
        let (za, zb) = (&e.z[0], &e.z[1]);
        if zb - za < b {
            return Err("native_cap_treatment_exceeds_free_span");
        }
        let zt: [Q; 2] = if upper {
            [zb - &b, zb.clone()]
        } else {
            [za.clone(), za + &b]
        };
        let (wa, wb) = (e.w_breaks[e.span].clone(), e.w_breaks[e.span + 1].clone());
        let z_split = if upper { &zt[0] } else { &zt[1] };
        let w_split = &wa + (&wb - &wa) * ((z_split - za) / (zb - za));
        let full = w_split == wa || w_split == wb;
        let [qq, pp, hh, qz] = profile(upper, operation, &zt, rr)?;
        let rows = [
            side_row(&e, &nodes, &pieces, 1, false, &fits)?,
            side_row(&e, &nodes, &pieces, 1, true, &fits)?,
            side_row(&e, &nodes, &pieces, 0, false, &fits)?,
            side_row(&e, &nodes, &pieces, 0, true, &fits)?,
        ];
        let (us, vs) = (e.params(0), e.params(1));
        let (k0, sw) = (e.k0(), e.sw());
        let ni = us.len() - 1;
        let (c00, c10, c01, c11) = (&rows[0][0], &rows[0][ni], &rows[1][0], &rows[1][ni]);
        let mut controls: Vec<[Q; 4]> = Vec::new();
        let hq = |c: [i64; 4]| c.map(q);
        for (i, u) in us.iter().enumerate() {
            for (j, v) in vs.iter().enumerate() {
                // Bilinearly blended Coons extension of the homogeneous side
                // data (exact on control nets at the Greville parameters).
                let (b0, b1, l0, l1) = (&rows[0][i], &rows[1][i], &rows[2][j], &rows[3][j]);
                let (iu, iv) = (Q::one() - u, Q::one() - v);
                let coons = |k: usize| -> Q {
                    &iv * &b0[k] + v * &b1[k] + &iu * &l0[k] + u * &l1[k]
                        - (&iu * &iv * &c00[k]
                            + u * &iv * &c10[k]
                            + &iu * v * &c01[k]
                            + u * v * &c11[k])
                };
                let (hx, hy, s) = (coons(0), coons(1), coons(2));
                let c = e.control(i, j, k0);
                let (x, y, w2) = (q(c[0]), q(c[1]), q(c[3]));
                let extrusion = |z: Q| [x.clone(), y.clone(), z * &w2, w2.clone()];
                let line = |from: &Q, to: &Q, k: usize| -> Q {
                    from + (to - from) * Q::new((k as i64).into(), (rr as i64).into())
                };
                let treated_row = |k: usize| -> [Q; 4] {
                    [
                        &x * &qq[k] + &hx * &pp[k],
                        &y * &qq[k] + &hy * &pp[k],
                        &w2 * &qz[k] + &s * (&hh[k] - &qz[k]),
                        &w2 * &qq[k],
                    ]
                };
                let mut free: Vec<[Q; 4]> = Vec::new();
                if upper {
                    if !full {
                        for k in 0..rr {
                            free.push(extrusion(line(za, &zt[0], k)));
                        }
                    }
                    for k in 0..=rr {
                        free.push(treated_row(k));
                    }
                } else {
                    for k in 0..=rr {
                        free.push(treated_row(k));
                    }
                    if !full {
                        for k in 1..=rr {
                            free.push(extrusion(line(&zt[1], zb, k)));
                        }
                    }
                }
                // Earlier spans kept exactly, the free span replaced.
                for k in 0..k0 {
                    controls.push(hq(e.control(i, j, k)));
                }
                controls.extend(free);
                for k in k0 + rr + 1..sw {
                    controls.push(hq(e.control(i, j, k)));
                }
            }
        }
        let mut w_breaks = e.w_breaks.clone();
        if !full {
            w_breaks.insert(e.span + 1, w_split.clone());
        }
        let mut w_knots = Vec::new();
        for (n, kn) in w_breaks.iter().enumerate() {
            let times = if n == 0 || n + 1 == w_breaks.len() {
                rr + 1
            } else {
                rr
            };
            let k = crate::nurbs_body::geometry::stored(kn)?;
            w_knots.extend(std::iter::repeat_n(k, times));
        }
        let nw = rr * (w_breaks.len() - 1) + 1;
        let volume = NurbsVolume {
            id: e.parent.id.clone(),
            degrees: [e.parent.degrees[0], e.parent.degrees[1], rr],
            knots: [
                e.parent.knots[0].clone(),
                e.parent.knots[1].clone(),
                w_knots,
            ],
            shape: [e.parent.shape[0], e.parent.shape[1], nw],
            controls: crate::curved_skeleton::integral_controls(&controls)
                .map_err(|_| "native_cap_exceeds_native_integers")?,
        };
        volume.validate().map_err(|_| "native_cap_invalid_parent")?;
        certified_cells +=
            certify_parent(&e, &volume, &treated, &nodes, upper, operation, [&wa, &wb])?;
        splits.insert(
            e.parent.id.clone(),
            Split {
                w: (!full).then_some(w_split),
                range: [wa, wb],
            },
        );
        edited.insert(e.parent.id.clone(), volume);
    }
    // The candidate body: edited parents replaced in place.
    let mut out = body.clone();
    for parent in &mut out.parents {
        if let Some(v) = edited.remove(&parent.id) {
            *parent = v;
        }
    }
    let approximated: BTreeSet<(String, usize, bool)> = pieces
        .iter()
        .filter(|p| matches!(p.kind, contour::Kind::Curve { .. }))
        .map(|p| (p.parent.clone(), p.axis, p.upper))
        .collect();
    out.boundary_regions = regions(
        body,
        &selection.wall_feature,
        &splits,
        &approximated,
        upper,
        operation,
    )?;
    out.validate_structure()?;
    let changed: Vec<String> = out
        .parents
        .iter()
        .zip(&body.parents)
        .filter(|(a, b)| a != b)
        .map(|(a, _)| a.id.clone())
        .collect();
    let changed_set: BTreeSet<&String> = changed.iter().collect();
    let protected_interfaces = out
        .interfaces
        .iter()
        .filter(|i| {
            changed_set.contains(&i.first.parent_id) != changed_set.contains(&i.second.parent_id)
        })
        .count();
    Ok(NativeCapEdit {
        body: out,
        changed,
        protected_interfaces,
        certified_cells,
    })
}

/// Where a treatment cut the free span of a parent.
struct Split {
    /// The new w knot (None: the treatment fills the free span).
    w: Option<Q>,
    /// The free span's w range.
    range: [Q; 2],
}

/// Certify the Bézier cells of the new free span range of an edited parent
/// (earlier spans are copied exactly and keep their certificates).
fn certify_parent(
    e: &Extrusion,
    volume: &NurbsVolume,
    treated: &BTreeMap<String, Vec<(usize, bool)>>,
    nodes: &BTreeMap<P, P>,
    upper: bool,
    operation: EdgeOperation,
    range: [&Q; 2],
) -> Result<usize> {
    let cells = volume
        .extract_bezier()
        .map_err(|_| "native_cap_cell_extraction")?;
    let sides = treated.get(&volume.id).cloned().unwrap_or_default();
    let fillet = matches!(operation, EdgeOperation::Fillet { .. });
    let last = [e.parent.shape[0] - 1, e.parent.shape[1] - 1];
    let mut count = 0;
    for cell in &cells {
        let dom: [[Q; 2]; 3] = cell.domain.clone().map(|[a, b]| [rational(a), rational(b)]);
        if &dom[2][0] < range[0] || &dom[2][1] > range[1] {
            continue;
        }
        let mut rails: Vec<Rail> = Vec::new();
        // Fillet contact rail: a treated wall at the cap.
        let cap_end = if upper {
            &dom[2][1] == range[1]
        } else {
            &dom[2][0] == range[0]
        };
        if fillet && cap_end {
            // Cell corners on the treated contour (sigma = 1): points of the
            // contact curve, ends of a neighbour's rail.
            for hu in [false, true] {
                for hv in [false, true] {
                    let (su, sv) = (&dom[0][usize::from(hu)], &dom[1][usize::from(hv)]);
                    let (Some(i), Some(j)) = (
                        e.params(0).iter().position(|x| x == su),
                        e.params(1).iter().position(|x| x == sv),
                    ) else {
                        continue;
                    };
                    if nodes.contains_key(&e.point(i, j)) {
                        rails.push([Some(hu), Some(hv), Some(upper)]);
                    }
                }
            }
            for &(axis, side_upper) in &sides {
                let at = if side_upper {
                    dom[axis][1].is_one()
                } else {
                    dom[axis][0].is_zero()
                };
                if at {
                    let mut rail: Rail = [None; 3];
                    rail[axis] = Some(side_upper);
                    rail[2] = Some(upper);
                    rails.push(rail);
                }
            }
        }
        // Vertical rails above flat section corners (planar Jacobian zero).
        let iu = |s: &Q| e.params(0).iter().position(|x| x == s);
        let iv = |s: &Q| e.params(1).iter().position(|x| x == s);
        for hu in [false, true] {
            for hv in [false, true] {
                let (su, sv) = (&dom[0][usize::from(hu)], &dom[1][usize::from(hv)]);
                let (Some(i), Some(j)) = (iu(su), iv(sv)) else {
                    continue;
                };
                let ni = if hu {
                    i.checked_sub(1)
                } else {
                    (i < last[0]).then_some(i + 1)
                };
                let nj = if hv {
                    j.checked_sub(1)
                } else {
                    (j < last[1]).then_some(j + 1)
                };
                let (Some(ni), Some(nj)) = (ni, nj) else {
                    continue;
                };
                let c = e.point(i, j);
                if cross(&sub(&e.point(ni, j), &c), &sub(&e.point(i, nj), &c)).is_zero() {
                    rails.push([Some(hu), Some(hv), None]);
                }
            }
        }
        if !jacobian3::certify(cell.block.degrees, &cell.block.controls, &rails) {
            return Err("native_cap_uncertified_cell");
        }
        count += 1;
    }
    Ok(count)
}

/// Treated wall regions split at the treatment height inside the free span:
/// wall and treatment surface (with its contact rails recorded).
fn regions(
    body: &NurbsBody,
    feature: &str,
    splits: &BTreeMap<String, Split>,
    approximated: &BTreeSet<(String, usize, bool)>,
    upper: bool,
    operation: EdgeOperation,
) -> Result<Vec<DesignBoundaryRegion>> {
    let role = match operation {
        EdgeOperation::Fillet { .. } => "cap_fillet",
        EdgeOperation::Chamfer { .. } => "cap_chamfer",
    };
    let mut out = Vec::new();
    for region in &body.boundary_regions {
        let wall = region
            .lineage
            .field("role")
            .and_then(Json::text)
            .ok()
            .is_some_and(|r| WALLS.contains(&r));
        let split = splits.get(&region.region.parent_id);
        let (Some(split), true) = (split, region.feature == feature && wall) else {
            out.push(region.clone());
            continue;
        };
        let [a, b] = region.region.domain[1].clone().map(rational);
        // Only the part of the region inside the free span is treated.
        if b <= split.range[0] || a >= split.range[1] {
            out.push(region.clone());
            continue;
        }
        let mut treatment = region.clone();
        if let Json::Object(f) = &mut treatment.lineage {
            f.insert("role".into(), Json::String(role.into()));
        }
        let rails = object([
            (
                "cap",
                Json::String(if upper { "end" } else { "start" }.into()),
            ),
            (
                "wall",
                Json::String(if upper { "below" } else { "above" }.into()),
            ),
        ]);
        if let Json::Object(f) = &mut treatment.metadata {
            f.insert("contact_rails".into(), rails);
            // A curve's treatment surface is a certified approximation:
            // method and bound (AGENTS 4), as in the history path.
            let r = &region.region;
            if approximated.contains(&(r.parent_id.clone(), r.axis, r.upper)) {
                let bound = crate::tolerance::APPROX;
                f.insert(
                    "offset_approximation".into(),
                    object([
                        ("method", Json::String("certified_normal_fit".into())),
                        (
                            "bound_mm",
                            Json::Array(vec![
                                Json::Number(bound.numerator.to_string()),
                                Json::Number(bound.denominator.to_string()),
                            ]),
                        ),
                    ]),
                );
            }
        }
        match &split.w {
            Some(w) if &a < w && w < &b => {
                let w = crate::nurbs_body::geometry::stored(w)?;
                let mut plain = region.clone();
                if upper {
                    plain.region.domain[1][1] = w.clone();
                    treatment.region.domain[1][0] = w;
                    out.push(plain);
                    out.push(treatment);
                } else {
                    treatment.region.domain[1][1] = w.clone();
                    plain.region.domain[1][0] = w;
                    out.push(treatment);
                    out.push(plain);
                }
            }
            _ => out.push(treatment),
        }
    }
    Ok(out)
}
