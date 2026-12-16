//! The treated contour as read from a native body: support parents (free
//! spans that are linear extrusions), the treated pieces classified exactly
//! (straight, circular arc), node displacements, and the homogeneous side
//! data of each parent.

use super::WALLS;
use crate::constraint_system::Ratio;
use crate::exact::bezier::Q;
use crate::exact::polynomial::rational_sqrt;
use crate::json::Json;
use crate::nurbs_body::NurbsBody;
use crate::nurbs_interface::BoundaryRegion;
use crate::nurbs_volume::{rational, NurbsVolume};
use crate::section_patches::geometry::{affine, exact_circle, H};
use crate::section_patches::offset_fit;
use num_traits::{One, Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;
pub(super) type P = [Q; 2];

pub(super) fn q(v: i64) -> Q {
    Q::from_integer(v.into())
}

pub(super) fn sub(a: &P, b: &P) -> P {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

pub(super) fn dot(a: &P, b: &P) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1]
}

pub(super) fn cross(a: &P, b: &P) -> Q {
    &a[0] * &b[1] - &a[1] * &b[0]
}

/// A support candidate read from its own controls: a layer parent whose
/// plain spans (linear extrusions of one planar section, each vertical
/// column with its own weight) give the section and the affine height map
/// `z(w)`; the other spans are earlier cap treatments.
pub(super) struct Extrusion {
    pub(super) parent: NurbsVolume,
    /// Distinct knots of u, v and w (C0 Bézier joints).
    pub(super) breaks: [Vec<Q>; 2],
    pub(super) w_breaks: Vec<Q>,
    /// A plain span (the section's controls are read there).
    pub(super) plain: usize,
    /// Which spans are plain.
    pub(super) plain_spans: Vec<bool>,
    /// Heights of the layer at its two ends.
    pub(super) z: [Q; 2],
    /// `z(w) = origin + slope w`.
    slope: Q,
    origin: Q,
}

fn bezier_breaks(knots: &[Ratio], degree: usize) -> Option<Vec<Q>> {
    let knots: Vec<Q> = knots.iter().map(|r| rational(r.clone())).collect();
    let mut distinct = knots.clone();
    distinct.dedup();
    let ok = distinct.iter().enumerate().all(|(n, k)| {
        let count = knots.iter().filter(|x| *x == k).count();
        if n == 0 || n + 1 == distinct.len() {
            count == degree + 1
        } else {
            count == degree
        }
    });
    ok.then_some(distinct)
}

/// Heights `[z_a, z_b]` of span `s` when it is a linear extrusion of a
/// section (every column constant in x, y, W, linear in z, same heights).
fn plain_heights(parent: &NurbsVolume, s: usize) -> Option<[Q; 2]> {
    let (sw, pw) = (parent.shape[2], parent.degrees[2]);
    let k0 = s * pw;
    let mut heights: Option<[Q; 2]> = None;
    for c in parent.controls.chunks(sw) {
        let row = &c[k0..=k0 + pw];
        let first = row[0];
        if first[3] <= 0 {
            return None;
        }
        let z = |h: [i64; 4]| Q::new(h[2].into(), h[3].into());
        let (a, b) = (z(row[0]), z(row[pw]));
        for (k, h) in row.iter().enumerate() {
            let expected = &a + (&b - &a) * Q::new((k as i64).into(), (pw as i64).into());
            if h[0] != first[0] || h[1] != first[1] || h[3] != first[3] || z(*h) != expected {
                return None;
            }
        }
        if heights.get_or_insert([a.clone(), b.clone()]) != &[a, b] {
            return None;
        }
    }
    heights
}

impl Extrusion {
    pub(super) fn read(parent: &NurbsVolume) -> Result<Self> {
        let [pu, pv, pw] = parent.degrees;
        let (Some(bu), Some(bv), Some(bw)) = (
            bezier_breaks(&parent.knots[0], pu),
            bezier_breaks(&parent.knots[1], pv),
            bezier_breaks(&parent.knots[2], pw),
        ) else {
            return Err("native_cap_parent_knots_not_bezier_joints");
        };
        let spans = bw.len() - 1;
        let heights: Vec<Option<[Q; 2]>> = (0..spans).map(|s| plain_heights(parent, s)).collect();
        let plain = heights
            .iter()
            .position(Option::is_some)
            .ok_or("native_cap_no_plain_span")?;
        let [za, zb] = heights[plain].clone().expect("plain span");
        let slope = (&zb - &za) / (&bw[plain + 1] - &bw[plain]);
        if !slope.is_positive() {
            return Err("native_cap_parent_not_upright");
        }
        let origin = &za - &slope * &bw[plain];
        let sw = parent.shape[2];
        for (s, h) in heights.iter().enumerate() {
            let Some([a, b]) = h else { continue };
            // One section and one height map on every plain span.
            let consistent = a == &(&origin + &slope * &bw[s])
                && b == &(&origin + &slope * &bw[s + 1])
                && parent.controls.chunks(sw).all(|c| {
                    let (x, y) = (c[s * pw], c[plain * pw]);
                    x[0] == y[0] && x[1] == y[1] && x[3] == y[3]
                });
            if !consistent {
                return Err("native_cap_plain_spans_disagree");
            }
        }
        let z = [&origin + &slope * &bw[0], &origin + &slope * &bw[spans]];
        Ok(Self {
            parent: parent.clone(),
            breaks: [bu, bv],
            w_breaks: bw,
            plain,
            plain_spans: heights.iter().map(Option::is_some).collect(),
            z,
            slope,
            origin,
        })
    }

    /// Linear height of parameter `w`.
    pub(super) fn z_of(&self, w: &Q) -> Q {
        &self.origin + &self.slope * w
    }

    /// Parameter of height `z`.
    pub(super) fn w_of(&self, z: &Q) -> Q {
        (z - &self.origin) / &self.slope
    }

    pub(super) fn sv(&self) -> usize {
        self.parent.shape[1]
    }

    pub(super) fn sw(&self) -> usize {
        self.parent.shape[2]
    }

    /// First control index of the plain span along w.
    pub(super) fn k0(&self) -> usize {
        self.plain * self.parent.degrees[2]
    }

    /// Integer control (i, j, k).
    pub(super) fn control(&self, i: usize, j: usize, k: usize) -> [i64; 4] {
        self.parent.controls[(i * self.sv() + j) * self.sw() + k]
    }

    /// Planar affine point of control (i, j) of the free span.
    pub(super) fn point(&self, i: usize, j: usize) -> P {
        let c = self.control(i, j, self.k0());
        [
            Q::new(c[0].into(), c[3].into()),
            Q::new(c[1].into(), c[3].into()),
        ]
    }

    /// Global parameters of the controls along an axis (C0 Bézier joints).
    pub(super) fn params(&self, axis: usize) -> Vec<Q> {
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
    pub(super) fn node_index(&self, axis: usize, m: usize) -> usize {
        m * self.parent.degrees[axis]
    }

    /// The four sides as (fixed axis, upper): the free axis is the other.
    pub(super) fn side_point(&self, fixed: usize, upper: bool, free_index: usize) -> P {
        let last = [self.parent.shape[0] - 1, self.parent.shape[1] - 1];
        let f = if upper { last[fixed] } else { 0 };
        if fixed == 0 {
            self.point(f, free_index)
        } else {
            self.point(free_index, f)
        }
    }
}

/// The exact offset of one treated piece of the contour.
#[derive(Clone)]
pub(super) enum Kind {
    /// Straight piece: unit normal into the material.
    Line(P),
    /// Straight piece with irrational length. Scale its inward normal by
    /// its largest component so subdivisions use the same rational vector.
    ScaledLine(P),
    /// Circular arc: centre, radius, and `s = +1` when the material lies
    /// away from the centre (displacement `s (p - c) / rho`, concentric).
    Arc { c: P, rho: Q, s: Q },
    /// Any other polynomial curve: offset along a fitted direction curve
    /// certified within `APPROX / a` of the unit normal (`offset_fit`);
    /// `left`: the material lies on the left of the piece's direction.
    Curve { controls: Vec<H>, left: bool },
}

/// One Bézier piece of a parent side lying on the treated contour.
#[derive(Clone)]
pub(super) struct Piece {
    pub(super) entity: Option<String>,
    /// Uniform section motion of an earlier longitudinal profile.
    pub(super) translation: Option<P>,
    pub(super) parent: String,
    pub(super) axis: usize,
    pub(super) upper: bool,
    /// Break interval along the side.
    pub(super) range: [Q; 2],
    /// Height of the parent's free span at the treated cap.
    pub(super) cap: Q,
    /// Physical wall depth available before a blind-pocket floor. Present
    /// only when this piece is a blind wall whose design region reaches the
    /// selected opening cap.
    pub(super) available_height: Option<Q>,
    pub(super) a: P,
    pub(super) b: P,
    pub(super) kind: Kind,
}

impl Piece {
    /// Unit normal into the material at an end of the piece.
    /// Curves: the rounded unit normal of the end tangent.
    pub(super) fn normal_at(&self, p: &P) -> Result<P> {
        Ok(match &self.kind {
            Kind::Line(n) => n.clone(),
            Kind::ScaledLine(_) => return Err("native_cap_irrational_edge_normal"),
            Kind::Arc { c, rho, s } => {
                let d = sub(p, c);
                [&d[0] * s / rho, &d[1] * s / rho]
            }
            Kind::Curve { controls, left } => {
                let [(a, ta), (_, tb)] = offset_fit::end_tangents(controls);
                offset_fit::unit_normal(if p == &a { &ta } else { &tb }, *left)?
            }
        })
    }
}

/// Homogeneous planar controls `(X, Y, W)` of side controls `idx`.
pub(super) fn side_controls(e: &Extrusion, fixed: usize, upper: bool, idx: &[usize]) -> Vec<H> {
    let last = [e.parent.shape[0] - 1, e.parent.shape[1] - 1];
    let f = if upper { last[fixed] } else { 0 };
    idx.iter()
        .map(|&m| {
            let (i, j) = if fixed == 0 { (f, m) } else { (m, f) };
            let c = e.control(i, j, e.k0());
            [q(c[0]), q(c[1]), q(c[3])]
        })
        .collect()
}

/// The treated pieces of a contour's walls, classified exactly: straight
/// (rational unit normal), circular arc (rational centre and radius), or
/// any other curve (certified approximation).
pub(super) fn treated_pieces(
    body: &NurbsBody,
    feature: &str,
    cap_upper: bool,
) -> Result<Vec<Piece>> {
    let mut out = Vec::new();
    let mut blind_wall_seen = false;
    let mut blind_wall_at_cap = false;
    let mut blind_wall_missed_cap = false;
    for region in &body.boundary_regions {
        let role = region.lineage.field("role").and_then(Json::text).ok();
        if region.feature != feature || !role.is_some_and(|r| WALLS.contains(&r)) {
            continue;
        }
        let is_blind_wall = role == Some("blind_wall");
        blind_wall_seen |= is_blind_wall;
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
        let available_height = if is_blind_wall {
            let Some(height) = blind_wall_height(&e, r, cap_upper)? else {
                blind_wall_missed_cap = true;
                continue;
            };
            blind_wall_at_cap = true;
            Some(height)
        } else {
            None
        };
        let mut classified =
            classify_region_pieces(parent, &e, r, cap_upper, available_height.as_ref())?;
        for piece in &mut classified {
            piece.entity = region
                .lineage
                .field("sketch_entity_id")
                .and_then(Json::text)
                .ok()
                .map(str::to_owned);
        }
        out.extend(classified);
    }
    if blind_wall_seen && (!blind_wall_at_cap || blind_wall_missed_cap) {
        return Err("native_cap_blind_wall_not_at_selected_cap");
    }
    // Layered bodies: only the wall pieces at the body's cap are treated.
    let cap = if cap_upper {
        out.iter().map(|p| &p.cap).max()
    } else {
        out.iter().map(|p| &p.cap).min()
    }
    .ok_or("native_cap_unknown_wall")?
    .clone();
    out.retain(|p| p.cap == cap);
    Ok(out)
}

fn blind_wall_height(e: &Extrusion, region: &BoundaryRegion, cap_upper: bool) -> Result<Option<Q>> {
    let z0 = rational(region.domain[1][0].clone());
    let z1 = rational(region.domain[1][1].clone());
    let cap_w = &e.w_breaks[if cap_upper { e.w_breaks.len() - 1 } else { 0 }];
    let reaches_cap = if cap_upper {
        &z1 == cap_w
    } else {
        &z0 == cap_w
    };
    if !reaches_cap {
        return Ok(None);
    }
    let available = if cap_upper {
        &e.z[1] - e.z_of(&z0)
    } else {
        e.z_of(&z1) - &e.z[0]
    };
    if !available.is_positive() {
        return Err("native_cap_blind_wall_domain_invalid");
    }
    Ok(Some(available))
}

fn classify_region_pieces(
    parent: &NurbsVolume,
    e: &Extrusion,
    region: &BoundaryRegion,
    cap_upper: bool,
    available_height: Option<&Q>,
) -> Result<Vec<Piece>> {
    let mut out = Vec::new();
    let free = 1 - region.axis;
    let degree = parent.degrees[free];
    let [s0, s1] = [
        rational(region.domain[0][0].clone()),
        rational(region.domain[0][1].clone()),
    ];
    for m in 0..e.breaks[free].len() - 1 {
        let (b0, b1) = (&e.breaks[free][m], &e.breaks[free][m + 1]);
        if b0 < &s0 || b1 > &s1 {
            continue;
        }
        let idx: Vec<usize> = (0..=degree).map(|l| m * degree + l).collect();
        let controls = side_controls(e, region.axis, region.upper, &idx);
        let points: Vec<P> = controls.iter().map(affine).collect();
        let (a, b) = (points[0].clone(), points[degree].clone());
        let kind = classify_piece_kind(parent, e, region, &idx, &points, &controls)?;
        out.push(Piece {
            entity: None,
            translation: None,
            parent: parent.id.clone(),
            axis: region.axis,
            upper: region.upper,
            range: [b0.clone(), b1.clone()],
            cap: e.z[usize::from(cap_upper)].clone(),
            available_height: available_height.cloned(),
            a,
            b,
            kind,
        });
    }
    Ok(out)
}

fn classify_piece_kind(
    parent: &NurbsVolume,
    e: &Extrusion,
    region: &BoundaryRegion,
    idx: &[usize],
    points: &[P],
    controls: &[H],
) -> Result<Kind> {
    let degree = points.len() - 1;
    let (a, b) = (points[0].clone(), points[degree].clone());
    let row = if region.upper {
        parent.shape[region.axis] - 2
    } else {
        1
    };
    let inward: Vec<(P, P)> = [(idx[0], &a), (idx[degree], &b)]
        .into_iter()
        .map(|(m, end)| {
            let inner = if region.axis == 0 {
                e.point(row, m)
            } else {
                e.point(m, row)
            };
            (end.clone(), sub(&inner, end))
        })
        .collect();
    let side = |normal: &dyn Fn(&P) -> P| -> Result<bool> {
        inward
            .iter()
            .map(|(end, v)| dot(&normal(end), v))
            .find(|v| !v.is_zero())
            .map(|v| v.is_positive())
            .ok_or("native_cap_material_side")
    };
    let d = sub(&b, &a);
    if points.iter().all(|p| cross(&d, &sub(p, &a)).is_zero()) {
        let len = rational_sqrt(&dot(&d, &d));
        let scale = len.clone().unwrap_or_else(|| d[0].abs().max(d[1].abs()));
        if scale.is_zero() {
            return Err("native_cap_material_side");
        }
        let mut n = [-&d[1] / &scale, &d[0] / &scale];
        if !side(&|_| n.clone())? {
            n = n.map(|v| -v);
        }
        return Ok(if len.is_some() {
            Kind::Line(n)
        } else {
            Kind::ScaledLine(n)
        });
    }
    if let Some((c, rho)) = exact_circle(controls) {
        let s = if side(&|p| sub(p, &c))? {
            Q::one()
        } else {
            -Q::one()
        };
        return Ok(Kind::Arc { c, rho, s });
    }
    let [(pa, ta), (_, tb)] = offset_fit::end_tangents(controls);
    let left = side(&|p| {
        let t = if p == &pa { &ta } else { &tb };
        [-t[1].clone(), t[0].clone()]
    })?;
    Ok(Kind::Curve {
        controls: controls.to_vec(),
        left,
    })
}

/// Displacement per unit offset at the nodes of the treated contour: the
/// common normal at smooth joints, the exact miter at corners between
/// straight pieces, the rounded miter when a curve is involved (as in the
/// history path). A corner involving an arc is refused (its concentric
/// offset would not meet the miter).
pub(super) fn node_field(pieces: &[Piece]) -> Result<BTreeMap<P, P>> {
    let mut normals: BTreeMap<P, (BTreeSet<P>, bool, bool)> = BTreeMap::new();
    for piece in pieces {
        let arc = matches!(piece.kind, Kind::Arc { .. });
        let curve = matches!(piece.kind, Kind::Curve { .. });
        for p in [&piece.a, &piece.b] {
            let entry = normals.entry(p.clone()).or_default();
            entry.0.insert(piece.normal_at(p)?);
            entry.1 |= arc;
            entry.2 |= curve;
        }
    }
    normals
        .into_iter()
        .map(|(p, (ns, arc, curve))| {
            let ns: Vec<P> = ns.into_iter().collect();
            let m = match ns.as_slice() {
                [n] => n.clone(),
                [_, _] if arc => return Err("native_cap_arc_corner_not_tangent"),
                [n1, n2] if curve => offset_fit::rounded_miter(n1, n2).ok_or("native_cap_cusp")?,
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

/// Side data of a straight treated piece or of a side off the contour,
/// defined intrinsically on the shared parametrization `t` of the segment
/// (two parents may represent the same segment with different homogeneous
/// weights, e.g. with a common factor): `D(t)` linear between the node
/// values, `sigma(t)` equal to one on a treated piece and to
/// `s0 (1-t)^2 + s1 t^2` off the contour (only its end values, as in S2, so
/// that two treatments meeting across a cut never sum to one along it),
/// both multiplied by the segment's weight `W(t)`.
fn intrinsic_row(
    controls: &[H],
    start: &(P, Q),
    end: &(P, Q),
    treated: bool,
    degree: usize,
) -> Result<Vec<H>> {
    use crate::exact::polynomial as poly;
    let w = poly::bernstein_to_power(&controls.iter().map(|h| h[2].clone()).collect::<Vec<_>>());
    let linear = |a: &Q, b: &Q| -> poly::Polynomial { vec![a.clone(), b - a] };
    let sigma = if treated {
        vec![Q::one()]
    } else {
        // s0 (1 - t)^2 + s1 t^2.
        let (s0, s1) = (&start.1, &end.1);
        vec![s0.clone(), -(s0 * Q::from_integer(2.into())), s0 + s1]
    };
    let rows = [
        poly::mul(&linear(&start.0[0], &end.0[0]), &w),
        poly::mul(&linear(&start.0[1], &end.0[1]), &w),
        poly::mul(&sigma, &w),
    ]
    .map(|p| poly::power_to_bernstein(&p, degree).map_err(|_| "native_cap_side_degree"));
    let [x, y, z] = rows;
    let (x, y, z) = (x?, y?, z?);
    Ok((0..=degree)
        .map(|k| [x[k].clone(), y[k].clone(), z[k].clone()])
        .collect())
}

/// Degree needed along the free axis of a side for intrinsic side data:
/// the degree of its weight function plus two.
pub(super) fn side_degree_needed(e: &Extrusion, fixed: usize, upper: bool) -> usize {
    use crate::exact::polynomial as poly;
    let free = 1 - fixed;
    let degree = e.parent.degrees[free];
    (0..e.breaks[free].len() - 1)
        .map(|m| {
            let idx: Vec<usize> = (0..=degree).map(|l| m * degree + l).collect();
            let w: Vec<Q> = side_controls(e, fixed, upper, &idx)
                .into_iter()
                .map(|h| h[2].clone())
                .collect();
            poly::degree(&poly::bernstein_to_power(&w)) + 2
        })
        .max()
        .unwrap_or(2)
}

/// Fitted direction controls of each curve piece, by (parent, side axis,
/// side, break interval).
pub(super) type Fits = BTreeMap<(String, usize, bool, [Q; 2]), Vec<P>>;

/// The certified direction curve of every curve piece (within `eps` of the
/// unit normal, the node values at its ends).
pub(super) fn fit_curves(
    pieces: &[Piece],
    nodes: &BTreeMap<P, P>,
    eps: &Q,
    turns: bool,
) -> Result<Fits> {
    let mut out = Fits::new();
    for piece in pieces {
        if let Kind::Curve { controls, left } = &piece.kind {
            let ends = [&nodes[&piece.a], &nodes[&piece.b]];
            let d = if turns {
                offset_fit::fit_uncached(controls, ends, *left, eps, true)?
            } else {
                offset_fit::fit(controls, ends, *left, eps)?
            };
            out.insert(
                (
                    piece.parent.clone(),
                    piece.axis,
                    piece.upper,
                    piece.range.clone(),
                ),
                d,
            );
        }
    }
    Ok(out)
}

/// Work in the final elevated gauge of this parent. Nothing may change
/// on an exact line, arc, shared endpoint or generated connector.
pub(super) fn compact_fits(
    e: &Extrusion,
    pieces: &[Piece],
    fits: &Fits,
    eps: &Q,
    grid: Option<&Q>,
) -> Result<Fits> {
    let mut out = fits.clone();
    let mut changed = false;
    for p in pieces.iter().filter(|p| p.parent == e.parent.id) {
        let Kind::Curve { left, .. } = p.kind else {
            continue;
        };
        let free = 1 - p.axis;
        let degree = e.parent.degrees[free];
        let span = e.breaks[free]
            .windows(2)
            .position(|w| w == p.range)
            .ok_or("native_cap_interval")?;
        let indices = (span * degree..=(span + 1) * degree).collect::<Vec<_>>();
        let row = side_controls(e, p.axis, p.upper, &indices);
        let d = out
            .get_mut(&(p.parent.clone(), p.axis, p.upper, p.range.clone()))
            .ok_or("native_cap_curve_offset_degree")?;
        let elevated = crate::exact::bezier::elevate(d, degree)?;
        *d = elevated.clone();
        offset_fit::compact_directions(&row, left, d, eps, grid)?;
        changed |= *d != elevated;
    }
    if !changed {
        return Err("native_cap_exceeds_native_integers");
    }
    Ok(out)
}

/// Homogeneous side data `(W Dx, W Dy, W sigma)` at every control of one
/// side of a parent. On a treated piece: the exact offset direction of its
/// controls (straight: the node miters interpolated linearly, which keeps
/// their normal component equal to one; arc: `s (X - c W) / rho`, the
/// concentric offset; other curves: the certified fitted directions within
/// `eps` of the unit normal, with the node values at their ends).
/// Elsewhere: the node values interpolated linearly between the nodes (zero
/// at nodes off the contour).
pub(super) fn side_row(
    e: &Extrusion,
    nodes: &BTreeMap<P, P>,
    pieces: &[Piece],
    fixed: usize,
    upper: bool,
    fits: &Fits,
) -> Result<Vec<H>> {
    let free = 1 - fixed;
    let degree = e.parent.degrees[free];
    let breaks = &e.breaks[free];
    let mut row: Vec<H> = Vec::new();
    for m in 0..breaks.len() - 1 {
        let idx: Vec<usize> = (0..=degree).map(|l| m * degree + l).collect();
        let controls = side_controls(e, fixed, upper, &idx);
        let node = |h: &H| match nodes.get(&affine(h)) {
            Some(d) => {
                // A knot sliding on an untouched line needs only the
                // tangential displacement. Giving it the full contact
                // height creates another zero of dz/dw on that wall.
                let point = affine(h);
                let passive = pieces.iter().any(|p| p.translation.is_some())
                    && !pieces.iter().any(|p| p.a == point || p.b == point);
                (d.clone(), if passive { Q::zero() } else { Q::one() })
            }
            None => ([Q::zero(), Q::zero()], Q::zero()),
        };
        let (start, end) = (node(&controls[0]), node(&controls[degree]));
        let range = [breaks[m].clone(), breaks[m + 1].clone()];
        let piece = pieces.iter().find(|p| {
            p.parent == e.parent.id && p.axis == fixed && p.upper == upper && p.range == range
        });
        let values: Vec<H> = match piece.map(|p| &p.kind) {
            _ if piece.is_some_and(|p| p.translation.is_some()) => {
                let d = piece.and_then(|p| p.translation.as_ref()).unwrap();
                controls
                    .iter()
                    .map(|h| [&d[0] * &h[2], &d[1] * &h[2], h[2].clone()])
                    .collect()
            }
            // Node values at an arc's ends are its normals (node_field
            // refuses arc corners), so the concentric row meets them.
            Some(Kind::Arc { c, rho, s }) => {
                let k = s / rho;
                controls
                    .iter()
                    .map(|h| {
                        [
                            &k * (&h[0] - &c[0] * &h[2]),
                            &k * (&h[1] - &c[1] * &h[2]),
                            h[2].clone(),
                        ]
                    })
                    .collect()
            }
            Some(Kind::Curve { .. }) => {
                let d = &fits[&(e.parent.id.clone(), fixed, upper, range.clone())];
                if d.len() > controls.len() {
                    return Err("native_cap_curve_offset_degree");
                }
                crate::exact::bezier::elevate(d, degree)?
                    .iter()
                    .zip(&controls)
                    .map(|(d, h)| [&d[0] * &h[2], &d[1] * &h[2], h[2].clone()])
                    .collect()
            }
            kind => intrinsic_row(&controls, &start, &end, kind.is_some(), degree)?,
        };
        row.extend(values.into_iter().skip(usize::from(m > 0)));
    }
    Ok(row)
}

// The separate three-edge corner net still requires perpendicular ends.
pub(super) fn select_orthogonal_junction(pieces: &mut Vec<Piece>, ids: &[String]) -> Result<()> {
    if ids.is_empty() {
        return Ok(());
    }
    let mut found = BTreeSet::new();
    let mut ends: BTreeMap<P, Vec<(bool, P)>> = BTreeMap::new();
    for piece in pieces.iter() {
        let id = piece.entity.as_ref().ok_or("partial_cap_missing_lineage")?;
        let selected = ids.contains(id);
        if selected {
            found.insert(id);
        }
        let Kind::Line(n) = &piece.kind else {
            return Err("partial_cap_requires_linear_outline");
        };
        for p in [&piece.a, &piece.b] {
            ends.entry(p.clone())
                .or_default()
                .push((selected, n.clone()));
        }
    }
    if !found.into_iter().eq(ids.iter()) {
        return Err("partial_cap_unknown_edge");
    }
    for adjacent in ends.values() {
        let [(a, n), (b, m)] = adjacent.as_slice() else {
            return Err("partial_cap_not_closed");
        };
        if a != b && !dot(n, m).is_zero() {
            return Err("partial_cap_requires_orthogonal_ends");
        }
    }
    pieces.retain(|p| p.entity.as_ref().is_some_and(|id| ids.contains(id)));
    Ok(())
}
