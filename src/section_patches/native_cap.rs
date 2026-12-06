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
//! - the displacement field `D` (per unit offset) is fixed on the parent's
//!   four sides from the treated contour (exact rational unit normals of its
//!   straight pieces, mitered at corners; linear along every side between
//!   its knot nodes, zero at nodes off the contour) and extended inside by
//!   Coons interpolation; the same rule gives the height localization
//!   `sigma` (one on the contour, zero off it);
//! - in the treatment span `t` of height `b` next to the cap the map is
//!   `(X q + Dx p, Y q + Dy p, W q z_l + S (h - q z_l), W q)` with the
//!   profile `delta = p / q`, `z_f = h / q`, the linear height `z_l` and
//!   `S = W sigma`: on protected sides (`D = sigma = 0`) it is the original
//!   linear map up to the gauge `q`, so neighbours are untouched;
//! - every Bézier cell of the edited parents is certified exactly
//!   (`jacobian3`), with zeros admitted only on declared rails: the fillet
//!   contact rail (treated wall at the cap) and vertical rails above
//!   section corners where the planar Jacobian already vanishes (D4).
//!
//! First qualified class (refused otherwise, explicitly): straight treated
//! pieces with rational unit normals, support parents that are single-span
//! linear extrusions with constant planar weight and C0 Bézier knots.

use super::caps::sizes;
use super::jacobian3::{self, Rail};
use crate::constraint_system::Ratio;
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::json::{object, Json};
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_volume::{rational, NurbsVolume};
use num_traits::{One, Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;
type P = [Q; 2];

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

const WALLS: [&str; 3] = ["lateral", "through_wall", "pocket_wall"];

fn q(v: i64) -> Q {
    Q::from_integer(v.into())
}

fn sub(a: &P, b: &P) -> P {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn dot(a: &P, b: &P) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1]
}

fn cross(a: &P, b: &P) -> Q {
    &a[0] * &b[1] - &a[1] * &b[0]
}

fn sqrt(v: &Q) -> Option<Q> {
    let (n, d) = (v.numer().clone(), v.denom().clone());
    let (rn, rd) = (n.sqrt(), d.sqrt());
    (&rn * &rn == n && &rd * &rd == d).then(|| Q::new(rn, rd))
}

/// A support candidate read from its own controls.
struct Extrusion<'a> {
    parent: &'a NurbsVolume,
    /// Distinct knots of u and v (C0 Bézier joints).
    breaks: [Vec<Q>; 2],
    z: [Q; 2],
}

impl<'a> Extrusion<'a> {
    fn read(parent: &'a NurbsVolume) -> Result<Self> {
        let [pu, pv, pw] = parent.degrees;
        if pw != 1 || parent.shape[2] != 2 {
            return Err("native_cap_parent_not_a_single_span_extrusion");
        }
        let breaks = [0, 1].map(|axis| {
            let knots: Vec<Q> = parent.knots[axis]
                .iter()
                .map(|r| rational(r.clone()))
                .collect();
            let degree = [pu, pv][axis];
            let mut distinct: Vec<Q> = knots.clone();
            distinct.dedup();
            let ok = distinct.iter().enumerate().all(|(n, k)| {
                let count = knots.iter().filter(|x| *x == k).count();
                if n == 0 || n + 1 == distinct.len() {
                    count == degree + 1
                } else {
                    count == degree
                }
            });
            (ok, distinct)
        });
        if breaks.iter().any(|(ok, _)| !ok) {
            return Err("native_cap_parent_knots_not_bezier_joints");
        }
        let breaks = breaks.map(|(_, b)| b);
        let w0 = parent.controls[0][3];
        let (mut z0, mut z1) = (None, None);
        for pair in parent.controls.chunks(2) {
            let (a, b) = (pair[0], pair[1]);
            if a[0] != b[0] || a[1] != b[1] || a[3] != b[3] || a[3] != w0 {
                return Err("native_cap_parent_not_a_polynomial_extrusion");
            }
            let (za, zb) = (
                Q::new(a[2].into(), a[3].into()),
                Q::new(b[2].into(), b[3].into()),
            );
            if *z0.get_or_insert(za.clone()) != za || *z1.get_or_insert(zb.clone()) != zb {
                return Err("native_cap_parent_not_a_polynomial_extrusion");
            }
        }
        let z = [
            z0.ok_or("native_cap_empty_parent")?,
            z1.ok_or("native_cap_empty_parent")?,
        ];
        if z[0] >= z[1] {
            return Err("native_cap_parent_not_upright");
        }
        Ok(Self { parent, breaks, z })
    }

    fn sv(&self) -> usize {
        self.parent.shape[1]
    }

    /// Planar affine point of control (i, j).
    fn point(&self, i: usize, j: usize) -> P {
        let c = self.parent.controls[(i * self.sv() + j) * 2];
        [
            Q::new(c[0].into(), c[3].into()),
            Q::new(c[1].into(), c[3].into()),
        ]
    }

    /// Global parameters of the controls along an axis (C0 Bézier joints).
    fn params(&self, axis: usize) -> Vec<Q> {
        let degree = self.parent.degrees[axis];
        let b = &self.breaks[axis];
        let mut out = Vec::new();
        for c in 0..b.len() - 1 {
            for l in 0..degree {
                out.push(
                    &b[c] + (&b[c + 1] - &b[c]) * Q::new((l as i64).into(), (degree as i64).into()),
                );
            }
        }
        out.push(b[b.len() - 1].clone());
        out
    }

    /// Control index of the node at break `m` along `axis`.
    fn node_index(&self, axis: usize, m: usize) -> usize {
        m * self.parent.degrees[axis]
    }

    /// The four sides as (fixed axis, upper): the free axis is the other.
    fn side_point(&self, fixed: usize, upper: bool, free_index: usize) -> P {
        let last = [self.parent.shape[0] - 1, self.parent.shape[1] - 1];
        let f = if upper { last[fixed] } else { 0 };
        if fixed == 0 {
            self.point(f, free_index)
        } else {
            self.point(free_index, f)
        }
    }
}

/// Treated straight pieces: endpoints and the unit normal into the material.
fn treated_pieces(
    body: &NurbsBody,
    feature: &str,
) -> Result<Vec<(String, usize, bool, [Q; 2], P, P, P)>> {
    let mut out = Vec::new();
    for region in &body.boundary_regions {
        let role = region.lineage.field("role").and_then(Json::text).ok();
        if region.feature != feature || !role.is_some_and(|r| WALLS.contains(&r)) {
            continue;
        }
        let r = &region.region;
        if r.axis > 1 {
            return Err("native_cap_wall_not_vertical");
        }
        let parent = body
            .parents
            .iter()
            .find(|p| p.id == r.parent_id)
            .ok_or("native_cap_unknown_parent")?;
        let e = Extrusion::read(parent)?;
        let free = 1 - r.axis;
        let degree = parent.degrees[free];
        let [s0, s1] = [
            rational(r.domain[0][0].clone()),
            rational(r.domain[0][1].clone()),
        ];
        for m in 0..e.breaks[free].len() - 1 {
            let (b0, b1) = (&e.breaks[free][m], &e.breaks[free][m + 1]);
            if b0 < &s0 || b1 > &s1 {
                continue;
            }
            let idx: Vec<usize> = (0..=degree).map(|l| m * degree + l).collect();
            let points: Vec<P> = idx
                .iter()
                .map(|&i| e.side_point(r.axis, r.upper, i))
                .collect();
            let (a, b) = (points[0].clone(), points[degree].clone());
            let d = sub(&b, &a);
            if !points.iter().all(|p| cross(&d, &sub(p, &a)).is_zero()) {
                return Err("native_cap_curved_contour_unsupported");
            }
            let len = sqrt(&dot(&d, &d)).ok_or("native_cap_irrational_edge_normal")?;
            let mut n: P = [-&d[1] / &len, &d[0] / &len];
            // Into the material: towards the parent's next control row.
            let mid = idx[degree / 2];
            let on = e.side_point(r.axis, r.upper, mid);
            let row = if r.upper { parent.shape[r.axis] - 2 } else { 1 };
            let inner = if r.axis == 0 {
                e.point(row, mid)
            } else {
                e.point(mid, row)
            };
            let inward = sub(&inner, &on);
            match dot(&n, &inward) {
                v if v.is_positive() => {}
                v if v.is_negative() => n = [-n[0].clone(), -n[1].clone()],
                _ => return Err("native_cap_material_side"),
            }
            out.push((
                parent.id.clone(),
                r.axis,
                r.upper,
                [b0.clone(), b1.clone()],
                a,
                b,
                n,
            ));
        }
    }
    if out.is_empty() {
        return Err("native_cap_unknown_wall");
    }
    Ok(out)
}

/// Displacement per unit offset at the nodes of the treated contour.
fn node_field(pieces: &[(String, usize, bool, [Q; 2], P, P, P)]) -> Result<BTreeMap<P, P>> {
    let mut normals: BTreeMap<P, BTreeSet<P>> = BTreeMap::new();
    for (_, _, _, _, a, b, n) in pieces {
        normals.entry(a.clone()).or_default().insert(n.clone());
        normals.entry(b.clone()).or_default().insert(n.clone());
    }
    normals
        .into_iter()
        .map(|(p, ns)| {
            let ns: Vec<P> = ns.into_iter().collect();
            let m = match ns.as_slice() {
                [n] => n.clone(),
                [n1, n2] => {
                    let k = Q::one() + dot(n1, n2);
                    if k.is_zero() {
                        return Err("native_cap_cusp");
                    }
                    [(&n1[0] + &n2[0]) / &k, (&n1[1] + &n2[1]) / &k]
                }
                _ => return Err("native_cap_contour_branches"),
            };
            Ok((p, m))
        })
        .collect()
}

/// Piecewise linear side data at parameter `s` from node values.
fn along(breaks: &[Q], values: &[(P, Q)], s: &Q) -> (P, Q) {
    let m = (0..breaks.len() - 1)
        .find(|&m| s >= &breaks[m] && s <= &breaks[m + 1])
        .unwrap_or(breaks.len() - 2);
    let t = (s - &breaks[m]) / (&breaks[m + 1] - &breaks[m]);
    let (a, b) = (&values[m], &values[m + 1]);
    let one_t = Q::one() - &t;
    (
        [
            &a.0[0] * &one_t + &b.0[0] * &t,
            &a.0[1] * &one_t + &b.0[1] * &t,
        ],
        &a.1 * &one_t + &b.1 * &t,
    )
}

/// The treatment profile in `t` at degree `r`: (q, p, h, q z_l), Bernstein.
fn profile(cap_upper: bool, op: EdgeOperation, zt: &[Q; 2]) -> Result<(usize, [Vec<Q>; 4])> {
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
    Ok((
        r,
        [
            elevate(&qq, r),
            elevate(&pp, r),
            elevate(&hh, r),
            elevate(&qz, r),
        ],
    ))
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
    let [_, b] = sizes(operation)?;
    let pieces = treated_pieces(body, &selection.wall_feature)?;
    let nodes = node_field(&pieces)?;
    let treated: BTreeMap<String, Vec<(usize, bool)>> =
        pieces
            .iter()
            .fold(BTreeMap::new(), |mut m, (id, axis, upper, ..)| {
                let e: &mut Vec<(usize, bool)> = m.entry(id.clone()).or_default();
                if !e.contains(&(*axis, *upper)) {
                    e.push((*axis, *upper));
                }
                m
            });
    // Support: parents with a boundary node on the treated contour.
    let mut support = Vec::new();
    for parent in &body.parents {
        let Ok(e) = Extrusion::read(parent) else {
            // Not a qualified extrusion: refused if it touches the contour
            // (any control on a node), never skipped silently.
            let touches = parent.controls.iter().any(|c| {
                c[3] != 0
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
        let touches = (0..2).any(|fixed| {
            [false, true].iter().any(|&upper| {
                let free = 1 - fixed;
                (0..e.breaks[free].len())
                    .any(|m| nodes.contains_key(&e.side_point(fixed, upper, e.node_index(free, m))))
            })
        });
        if touches || treated.contains_key(&parent.id) {
            support.push(e);
        }
    }
    let mut edited: BTreeMap<String, NurbsVolume> = BTreeMap::new();
    let mut splits: BTreeMap<String, Q> = BTreeMap::new();
    let mut certified_cells = 0;
    for e in &support {
        let (z0, z1) = (&e.z[0], &e.z[1]);
        if z1 - z0 < b {
            return Err("native_cap_treatment_exceeds_parent");
        }
        // The treated span and its place in w.
        let zt: [Q; 2] = if selection.upper {
            [z1 - &b, z1.clone()]
        } else {
            [z0.clone(), z0 + &b]
        };
        let w_split = if selection.upper {
            (&zt[0] - z0) / (z1 - z0)
        } else {
            (&zt[1] - z0) / (z1 - z0)
        };
        let (r, [qq, pp, hh, qz]) = profile(selection.upper, operation, &zt)?;
        // Side data: node values along each side.
        let side_values = |fixed: usize, upper: bool| -> Vec<(P, Q)> {
            let free = 1 - fixed;
            (0..e.breaks[free].len())
                .map(|m| {
                    let p = e.side_point(fixed, upper, e.node_index(free, m));
                    match nodes.get(&p) {
                        Some(d) => (d.clone(), Q::one()),
                        None => ([Q::zero(), Q::zero()], Q::zero()),
                    }
                })
                .collect()
        };
        let sides = [
            side_values(1, false), // v = 0, along u
            side_values(1, true),  // v = 1
            side_values(0, false), // u = 0, along v
            side_values(0, true),  // u = 1
        ];
        let (us, vs) = (e.params(0), e.params(1));
        let (bu, bv) = (&e.breaks[0], &e.breaks[1]);
        let corner =
            |side: &[(P, Q)], end: bool| side[if end { side.len() - 1 } else { 0 }].clone();
        let sv = e.sv();
        let w2 = q(e.parent.controls[0][3]);
        let mut controls: Vec<[Q; 4]> = Vec::new();
        for (i, u) in us.iter().enumerate() {
            for (j, v) in vs.iter().enumerate() {
                let (b0, b1) = (along(bu, &sides[0], u), along(bu, &sides[1], u));
                let (l0, l1) = (along(bv, &sides[2], v), along(bv, &sides[3], v));
                let (c00, c10, c01, c11) = (
                    corner(&sides[0], false),
                    corner(&sides[0], true),
                    corner(&sides[1], false),
                    corner(&sides[1], true),
                );
                let (iu, iv) = (Q::one() - u, Q::one() - v);
                let coons = |f: &dyn Fn(&(P, Q)) -> Q| -> Q {
                    &iv * f(&b0) + v * f(&b1) + &iu * f(&l0) + u * f(&l1)
                        - (&iu * &iv * f(&c00)
                            + u * &iv * f(&c10)
                            + &iu * v * f(&c01)
                            + u * v * f(&c11))
                };
                let dx = coons(&|x| x.0[0].clone());
                let dy = coons(&|x| x.0[1].clone());
                let sigma = coons(&|x| x.1.clone());
                let c = e.parent.controls[(i * sv + j) * 2];
                let (x, y) = (q(c[0]), q(c[1]));
                let (hx, hy, s) = (&dx * &w2, &dy * &w2, &sigma * &w2);
                let extrusion = |zk: &Q| [x.clone(), y.clone(), zk * &w2, w2.clone()];
                let line = |from: &Q, to: &Q, k: usize| -> Q {
                    from + (to - from) * Q::new((k as i64).into(), (r as i64).into())
                };
                let treated_row = |k: usize| -> [Q; 4] {
                    [
                        &x * &qq[k] + &hx * &pp[k],
                        &y * &qq[k] + &hy * &pp[k],
                        &w2 * &qz[k] + &s * (&hh[k] - &qz[k]),
                        &w2 * &qq[k],
                    ]
                };
                let full = w_split.is_zero() || w_split.is_one();
                if selection.upper {
                    if !full {
                        for k in 0..r {
                            controls.push(extrusion(&line(z0, &zt[0], k)));
                        }
                    }
                    for k in 0..=r {
                        controls.push(treated_row(k));
                    }
                } else {
                    for k in 0..=r {
                        controls.push(treated_row(k));
                    }
                    if !full {
                        for k in 1..=r {
                            controls.push(extrusion(&line(&zt[1], z1, k)));
                        }
                    }
                }
            }
        }
        let full = w_split.is_zero() || w_split.is_one();
        let mut w_knots = vec![Ratio::zero(); r + 1];
        if !full {
            let w = crate::nurbs_body::geometry::stored(&w_split)?;
            w_knots.extend(std::iter::repeat_n(w, r));
            splits.insert(e.parent.id.clone(), w_split.clone());
        }
        w_knots.extend(vec![Ratio::one(); r + 1]);
        let nw = if full { r + 1 } else { 2 * r + 1 };
        let volume = NurbsVolume {
            id: e.parent.id.clone(),
            degrees: [e.parent.degrees[0], e.parent.degrees[1], r],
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
        certified_cells += certify_parent(e, &volume, &treated, selection.upper, operation)?;
        edited.insert(e.parent.id.clone(), volume);
    }
    // The candidate body: edited parents replaced in place.
    let mut out = body.clone();
    for parent in &mut out.parents {
        if let Some(v) = edited.remove(&parent.id) {
            *parent = v;
        }
    }
    out.boundary_regions = regions(
        body,
        &selection.wall_feature,
        &splits,
        selection.upper,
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

/// Certify every Bézier cell of an edited parent.
fn certify_parent(
    e: &Extrusion,
    volume: &NurbsVolume,
    treated: &BTreeMap<String, Vec<(usize, bool)>>,
    upper: bool,
    operation: EdgeOperation,
) -> Result<usize> {
    let cells = volume
        .extract_bezier()
        .map_err(|_| "native_cap_cell_extraction")?;
    let sides = treated.get(&volume.id).cloned().unwrap_or_default();
    let fillet = matches!(operation, EdgeOperation::Fillet { .. });
    let last = [e.parent.shape[0] - 1, e.parent.shape[1] - 1];
    for cell in &cells {
        let dom: [[Q; 2]; 3] = cell.domain.clone().map(|[a, b]| [rational(a), rational(b)]);
        let mut rails: Vec<Rail> = Vec::new();
        // Fillet contact rail: a treated wall at the cap.
        let cap_end = if upper {
            dom[2][1].is_one()
        } else {
            dom[2][0].is_zero()
        };
        if fillet && cap_end {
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
    }
    Ok(cells.len())
}

/// Treated wall regions split at the treatment height: wall and treatment
/// surface (with its contact rails recorded).
fn regions(
    body: &NurbsBody,
    feature: &str,
    splits: &BTreeMap<String, Q>,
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
        if region.feature != feature || !wall {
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
        }
        match splits.get(&region.region.parent_id) {
            Some(w) => {
                let w = crate::nurbs_body::geometry::stored(w)?;
                let mut plain = region.clone();
                if upper {
                    plain.region.domain[1] = [Ratio::zero(), w.clone()];
                    treatment.region.domain[1] = [w, Ratio::one()];
                    out.push(plain);
                    out.push(treatment);
                } else {
                    treatment.region.domain[1] = [Ratio::zero(), w.clone()];
                    plain.region.domain[1] = [w, Ratio::one()];
                    out.push(treatment);
                    out.push(plain);
                }
            }
            None => out.push(treatment),
        }
    }
    Ok(out)
}
