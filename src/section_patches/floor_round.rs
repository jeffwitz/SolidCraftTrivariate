//! Bottom finish on oriented chains of straight and circular walls.
//! Work only on verified upright columns. Move the end of each automatic
//! interface into the round. Certify the resulting one-sided maps.
use super::{
    geometry::{affine, exact_circle, H},
    jacobian3,
};
use crate::{
    constraint_system::Ratio,
    exact::{bezier::Q, polynomial::rational_sqrt, vector::lerp},
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, WideNurbsBody},
    nurbs_volume::{rational, stored_ratio, WideNurbsVolume as Parent},
};
use num_traits::{Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};

mod bounded;
mod frame;
mod junction;
mod pose;
pub(super) use junction::Finish;
mod rolling;
mod selection;
pub(crate) use selection::native;
mod varying;
pub(super) use selection::{connected, replay, Pick};
use varying::Profile;
pub use varying::{round_floor_eased, round_floor_eased_bounded, round_floor_varying, FloorRadius};
type Result<T> = std::result::Result<T, &'static str>;
type Point = [Q; 4];
fn q(n: i128) -> Q {
    Q::from_integer(n.into())
}
fn require(ok: bool, msg: &'static str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(msg)
    }
}

/// Right handed axis permutation, with increasing local height.
#[derive(Clone, Copy)]
struct Frame {
    axes: [usize; 3],
    sign: i128,
}
impl Frame {
    fn new(p: &Parent) -> Result<Self> {
        require(p.degrees[2] == 1, "expected linear height")?;
        let (a, b) = (p.controls[0], p.controls[1]);
        let k = (0..3).find(|&j| a[j] != b[j]).ok_or("no vertical extent")?;
        let mut axes = [(k + 1) % 3, (k + 2) % 3, k];
        let sign = if b[k] < a[k] {
            axes.swap(0, 1);
            -1
        } else {
            1
        };
        Ok(Self { axes, sign })
    }
    fn xy(self, p: [i128; 4]) -> H {
        [q(p[self.axes[0]]), q(p[self.axes[1]]), q(p[3])]
    }
    fn z(self, h: [i128; 4]) -> Q {
        q(h[self.axes[2]]) * q(self.sign) / q(h[3])
    }
    fn point(self, xy: &H, z: &Q) -> Point {
        let mut h = [Q::zero(), Q::zero(), Q::zero(), xy[2].clone()];
        h[self.axes[0]] = xy[0].clone();
        h[self.axes[1]] = xy[1].clone();
        h[self.axes[2]] = z * &xy[2] * q(self.sign);
        h
    }
    fn heights(self, p: &Parent) -> Result<[Q; 2]> {
        let m = p.shape[2];
        let z = [self.z(p.controls[0]), self.z(p.controls[m - 1])];
        require(
            p.degrees[2] == 1
                && z[1] > z[0]
                && p.controls.chunks_exact(m).all(|row| {
                    row.iter().enumerate().all(|(i, &c)| {
                        self.xy(row[0]) == self.xy(c)
                            && self.z(c) == &z[0] + (&z[1] - &z[0]) * rational(p.knots[2][i + 1])
                    })
                }),
            "nonparallel or nonprismatic column",
        )?;
        Ok(z)
    }
}

/// Homogeneous unit offset into the pocket. Each span must be an
/// oriented segment or a certified circular arc. Require a smooth chain.
fn normals(chain: &[H], degree: usize, r: &Q) -> Result<Vec<[Q; 2]>> {
    oriented_normals(chain, degree, r, false)
}
fn oriented_normals(chain: &[H], degree: usize, r: &Q, exterior: bool) -> Result<Vec<[Q; 2]>> {
    require(
        (1..=2).contains(&degree) && (chain.len() - 1) % degree == 0,
        "unsupported wall degree",
    )?;
    let mut result = Vec::new();
    for start in (0..chain.len() - 1).step_by(degree) {
        let span = &chain[start..=start + degree];
        let a = affine(&span[0]);
        let b = affine(&span[1]);
        let tangent = [&b[0] - &a[0], &b[1] - &a[1]];
        let last = affine(&span[degree]);
        // A straight side can share one quadratic parent with its corner arcs.
        let line =
            degree == 1 || &tangent[0] * (&last[1] - &a[1]) == &tangent[1] * (&last[0] - &a[0]);
        let offsets: Vec<[Q; 2]> = if line {
            let l = rational_sqrt(&(&tangent[0] * &tangent[0] + &tangent[1] * &tangent[1]))
                .filter(|v| v.is_positive())
                .ok_or("nonrational unit normal")?;
            span.iter()
                .map(|h| [-&tangent[1] * &h[2] / &l, &tangent[0] * &h[2] / &l])
                .collect()
        } else {
            let (c, rho) = exact_circle(span).ok_or("noncircular wall")?;
            let turn = &tangent[0] * (&c[1] - &a[1]) - &tangent[1] * (&c[0] - &a[0]);
            require(
                !turn.is_zero()
                    && ((turn.is_negative() && exterior) || (turn.is_positive() && &rho > r)),
                "exhausted or degenerate arc",
            )?;
            span.iter()
                .map(|h| std::array::from_fn(|i| turn.signum() * (&c[i] * &h[2] - &h[i]) / &rho))
                .collect()
        };
        if start > 0 {
            require(result.pop() == Some(offsets[0].clone()), "corner in wall")?;
        }
        result.extend(offsets);
    }
    Ok(result)
}

#[derive(Clone)]
struct Edit {
    frame: Frame,
    base: Q,
    floor: Q,
    top: Q,
    radius: Q,
    contact: Ratio,
    end: Ratio,
    half: Ratio,
    local_rise: bool,
    frames: frame::Rails,
}
fn blend(a: &Point, b: &Point) -> Point {
    lerp(a, b, &(q(1) / q(2)))
}
fn times(h: &Point, w: i128) -> Point {
    std::array::from_fn(|i| &h[i] * q(w))
}
impl Edit {
    // De Casteljau restriction at t = 1/3 of the meridian
    // (inset, rise, weight) = ((1-t)^2, 2 t^2, 1+t^2).
    // Both halves have integral controls after multiplication by 9.
    fn profile(&self, h: &H, n: &[Q; 2], s: i128, z: i128, w: i128) -> Point {
        let xy = [
            &h[0] * q(w) + &n[0] * &self.radius * q(s),
            &h[1] * q(w) + &n[1] * &self.radius * q(s),
            &h[2] * q(w),
        ];
        self.frame
            .point(&xy, &(&self.floor + &self.radius * q(z) / q(w)))
    }
    fn construct(
        &self,
        p: &Parent,
        side: Option<Side>,
        tall: bool,
        corners: &Corners,
        law: Option<&Profile>,
    ) -> Result<Parent> {
        let mut degrees = p.degrees;
        let mut knots = p.knots.clone();
        let mut shape = p.shape;
        let dir = if tall {
            2
        } else {
            side.ok_or("missing floor strip")?.axis
        };
        degrees[dir] = 2;
        let cuts = if tall {
            vec![self.contact, self.end]
        } else {
            vec![self.half]
        };
        shape[dir] = 3 + 2 * cuts.len();
        knots[dir] = vec![Ratio::zero(); 3];
        for t in cuts {
            knots[dir].extend([t, t]);
        }
        knots[dir].extend([Ratio::one(); 3]);
        let mut net = self.rows(p, side, tall, corners, law, self)?;
        if let (Some(face), Some(field)) = (side, law.filter(|_| !self.frames.contains_key(&p.id)))
        {
            let mut zero = self.clone();
            zero.radius = q(0);
            let origin = self.rows(p, side, tall, corners, law, &zero)?;
            let axis = 1 - face.axis;
            let d = degrees[axis];
            let (m, factors) = field.factors(self, p, face);
            let n = d + m;
            (shape, net) = varying::transport(shape, axis, [d, m], &origin, &net, &factors)?;
            let mut k = vec![Ratio::zero(); n + 1];
            for i in (d + 1..knots[axis].len() - d - 1).step_by(d) {
                k.extend(std::iter::repeat_n(knots[axis][i], n));
            }
            k.extend(std::iter::repeat_n(Ratio::one(), n + 1));
            knots[axis] = k;
            degrees[axis] = n;
        }
        Parent::from_exact(p.id.clone(), degrees, knots, shape, &net)
            .map_err(|_| "round storage overflow")
    }

    // Build both reference nets before any integer normalization. Only
    // the selected contour rows vary. Keep unrelated stations fixed.
    fn rows(
        &self,
        p: &Parent,
        side: Option<Side>,
        tall: bool,
        corners: &Corners,
        law: Option<&Profile>,
        boundary: &Edit,
    ) -> Result<Vec<Point>> {
        let mut net = vec![];
        if tall {
            let mut offsets = BTreeMap::new();
            if let Some(face) = side {
                for (i, n) in face.offsets(p, self)? {
                    offsets.insert(i, n);
                }
            }
            for (i, row) in p.controls.chunks_exact(p.shape[2]).enumerate() {
                let h = self.frame.xy(row[0]);
                // At a separate recess the vertical station must stay on the
                // original floor. Carry the rise as a third offset component.
                let mut local;
                let mut row_edit = self;
                let (d, lift) = if let Some(n) = offsets.get(&i) {
                    if let Some(rail) = self.frames.get(&p.id) {
                        local = boundary.clone();
                        local.radius = rail[&i][2].clone();
                        row_edit = &local;
                    } else {
                        row_edit = boundary;
                    }
                    (n.clone(), q(1))
                } else if let Some(n) = corners.get(&affine(&h)) {
                    if let Some(law) = law {
                        local = self.clone();
                        local.radius = law.at(self, &h);
                        row_edit = &local;
                    }
                    ([&n[0] * &h[2], &n[1] * &h[2]], n[2].clone())
                } else {
                    ([q(0), q(0)], q(0))
                };
                row_edit.wall_row(&h, &d, if self.local_rise { lift } else { q(1) }, &mut net);
            }
        } else {
            let face = side.ok_or("no strip")?;
            require(
                !face.upper && p.shape[face.axis] == 2,
                "unsupported radial floor",
            )?;
            let dir = face.axis;
            let mut shape = p.shape;
            shape[dir] = 5;
            let stride = if dir == 0 { p.shape[1] } else { 1 };
            let mut lines = BTreeMap::new();
            for (i, n) in face.offsets(p, self)? {
                let mut line = vec![];
                let mut local;
                let row_edit = if let Some(rail) = self.frames.get(&p.id) {
                    local = boundary.clone();
                    local.radius = rail[&i][2].clone();
                    &local
                } else {
                    boundary
                };
                row_edit.floor_rows(
                    &self.frame.xy(p.controls[p.shape[2] * i]),
                    &n,
                    &self.frame.xy(p.controls[p.shape[2] * (i + stride)]),
                    &mut line,
                );
                lines.insert(i, line);
            }
            for [u, v, w] in crate::exact::spline_tensor::coordinates(shape) {
                let (i, t) = if dir == 0 { (v, u) } else { (u * 2, v) };
                // Frame::heights proves the original height is affine
                // with constant weights. Reinsert every pre-existing
                // height station into the new two-rail homogeneous map.
                let ends = &lines[&i][2 * t..2 * t + 2];
                net.push(lerp(&ends[0], &ends[1], &rational(p.knots[2][w + 1])));
            }
        }
        Ok(net)
    }
    fn wall_row(&self, edge: &H, d: &[Q; 2], lift: Q, net: &mut Vec<Point>) {
        let start = times(&self.frame.point(edge, &self.base), 10);
        let mut split = self.profile(edge, d, 4, 2, 10);
        split[self.frame.axes[2]] -=
            q(self.frame.sign * 2) * &edge[2] * &self.radius * (q(1) - lift);
        let mid = self.profile(edge, d, 0, 6, 12);
        let contact = self.profile(edge, d, 0, 18, 18);
        let end = times(&self.frame.point(edge, &self.top), 18);
        net.extend([
            start.clone(),
            blend(&start, &split),
            split,
            mid,
            contact.clone(),
            blend(&contact, &end),
            end,
        ]);
    }
    fn floor_rows(&self, h: &H, n: &[Q; 2], inner: &H, net: &mut Vec<Point>) {
        let s = times(&self.frame.point(h, &self.base), 10);
        let q0 = self.profile(h, n, 9, 0, 9);
        let mut b = q0.clone();
        b[self.frame.axes[2]] = &b[3] * &self.base * q(self.frame.sign);
        let mut middle = blend(&s, &b);
        for x in &mut middle {
            *x *= q(18) / q(19);
        }
        let a = times(&self.frame.point(inner, &self.base), 9);
        let c = times(&self.frame.point(inner, &self.floor), 9);
        net.extend([
            s,
            self.profile(h, n, 4, 2, 10),
            middle,
            self.profile(h, n, 6, 0, 9),
            b.clone(),
            q0.clone(),
            blend(&b, &a),
            blend(&q0, &c),
            a,
            c,
        ]);
    }
}

impl Edit {
    fn divide(
        &self,
        face: &mut DesignBoundaryRegion,
        tall: bool,
        side: Side,
        op: &str,
    ) -> Result<Option<DesignBoundaryRegion>> {
        let r = &mut face.region;
        if (tall && (r.upper != side.upper || r.axis != side.axis))
            || (!tall && (!r.upper || r.axis != 2))
        {
            return Ok(None);
        }
        let gap = if tall { self.end } else { self.half };
        let lo = if tall { self.contact } else { Ratio::zero() };
        let k = if tall { 1 } else { side.axis };
        require(
            r.domain[k] == [lo, Ratio::one()],
            "unexpected split of treated face",
        )?;
        r.domain[k][0] = gap;
        let mut part = face.clone();
        part.region.domain[k] = [lo, gap];
        part.feature = format!("feature/{op}/floor-round");
        part.lineage = object([
            ("operation_id", Json::String(op.into())),
            ("role", Json::String("floor_round".into())),
        ]);
        part.metadata = object([("source_face", Json::String(face.feature.clone()))]);
        Ok(Some(part))
    }
}
/// One connected loop, complete low wall traces and matching upper strips.
/// IDs identify the seed floor and the new operation, never a shape.
pub fn round_floor(
    body: &WideNurbsBody,
    floor: &str,
    op: &str,
    radius: Ratio,
) -> Result<WideNurbsBody> {
    let law = FloorRadius {
        origin: [Ratio::zero(); 3],
        radius,
        gradient: [Ratio::zero(); 3],
    };
    pose::oriented(body, law, |local, law| {
        axial_floor(local, floor, op, law.radius)
    })
}

fn axial_floor(
    body: &WideNurbsBody,
    floor: &str,
    op: &str,
    radius: Ratio,
) -> Result<WideNurbsBody> {
    let (edit, heights) = context(body, floor, op, radius)?;
    let sides = supports(body, &edit, &heights, floor);
    if let Ok(ref sides) = sides {
        if frame::needed(body, sides) {
            return frame::sweep(body, floor, op, edit, &heights, sides, None);
        }
    }
    let (sides, corners) =
        match sides.and_then(|s| Ok((s.clone(), continuation(body, &edit, &s, &heights)?))) {
            Ok(pair) => pair,
            Err(_) => {
                let selected = junction::walls(body, &edit, floor)?
                    .into_iter()
                    .map(|id| {
                        (
                            id,
                            Finish {
                                operation: op.into(),
                                size: radius,
                                bevel: false,
                            },
                        )
                    })
                    .collect();
                return junction::build(body, &edit, &selected);
            }
        };
    paired(body, floor, op, &edit, &heights, &sides, &corners, None)
}

fn paired(
    body: &WideNurbsBody,
    floor: &str,
    op: &str,
    edit: &Edit,
    heights: &BTreeMap<String, [Q; 2]>,
    sides: &Sides,
    corners: &Corners,
    law: Option<&Profile>,
) -> Result<WideNurbsBody> {
    let mut out = body.clone();
    for p in &mut out.parents {
        let tall = heights[&p.id][1] == edit.top;
        let side = sides.get(&p.id).copied();
        if tall || side.is_some() {
            *p = edit.construct(p, side, tall, corners, law)?;
        }
    }
    let mut seen = BTreeSet::new();
    let mut extra = Vec::new();
    for f in &mut out.boundary_regions {
        require(
            f.feature != format!("feature/{op}/floor-round")
                && f.lineage.field("operation_id").and_then(Json::text) != Ok(op)
                && !f
                    .lineage
                    .field("operation_ids")
                    .and_then(Json::items)
                    .is_ok_and(|ids| ids.iter().any(|k| k.text() == Ok(op))),
            "duplicate operation",
        )?;
        let id = f.region.parent_id.clone();
        let Some(&side) = sides.get(&id) else {
            continue;
        };
        let tall = heights[&id][1] == edit.top;
        if let Some(piece) = edit.divide(f, tall, side, op)? {
            require(tall || f.feature == floor, "different floor lineage")?;
            extra.push(piece);
            seen.insert(id);
        }
    }
    require(seen.len() == sides.len(), "missing boundary support")?;
    out.boundary_regions.extend(extra);
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    jacobian3::certify_regular_spans(&out)?;
    Ok(out)
}

#[derive(Copy, Clone, PartialEq, Eq)]
struct Side {
    axis: usize,
    upper: bool,
}
type XY = [Q; 2];
type Corners = BTreeMap<XY, [Q; 3]>;
type Sides = BTreeMap<String, Side>;
impl Side {
    // Traverse the wall with the void on the left on both incident strips.
    fn indices(self, p: &Parent, tall: bool) -> Vec<usize> {
        let mut ids = Vec::new();
        for i in 0..p.shape[1 - self.axis] {
            let end = if self.upper {
                p.shape[self.axis] - 1
            } else {
                0
            };
            ids.push(if self.axis == 0 {
                end * p.shape[1] + i
            } else {
                i * p.shape[1] + end
            });
        }
        if (self.axis == 0) ^ self.upper ^ tall {
            ids.reverse()
        }
        ids
    }
    fn offsets(self, p: &Parent, e: &Edit) -> Result<Vec<(usize, XY)>> {
        if let Some(rail) = e.frames.get(&p.id) {
            return self
                .indices(p, e.frame.z(p.controls[p.shape[2] - 1]) == e.top)
                .into_iter()
                .map(|i| {
                    let v = rail.get(&i).ok_or("missing rational frame")?;
                    Ok((i, [v[0].clone(), v[1].clone()]))
                })
                .collect();
        }
        let a = 1 - self.axis;
        if p.degrees[a] == 2 {
            let t = &p.knots[a][3..p.knots[a].len() - 3];
            require(
                t.chunks(2)
                    .all(|pair| pair.len() == 2 && pair[0] == pair[1]),
                "wall arc requires Bezier spans",
            )?;
        }
        let ids = self.indices(p, e.frame.z(p.controls[p.shape[2] - 1]) == e.top);
        let wall: Vec<_> = ids
            .iter()
            .map(|&i| e.frame.xy(p.controls[i * p.shape[2]]))
            .collect();
        Ok(ids
            .into_iter()
            .zip(normals(&wall, p.degrees[a], &e.radius)?)
            .collect())
    }
}
fn supports(
    body: &WideNurbsBody,
    e: &Edit,
    h: &BTreeMap<String, [Q; 2]>,
    floor: &str,
) -> Result<Sides> {
    let selected: BTreeSet<_> = body
        .boundary_regions
        .iter()
        .filter(|w| w.feature == floor && w.region.axis == 2 && w.region.upper)
        .map(|w| &w.region.parent_id)
        .collect();
    let mut sides = Sides::new();
    for j in &body.interfaces {
        let (mut a, mut b) = (&j.first, &j.second);
        if h[&a.parent_id][1] > h[&b.parent_id][1] {
            std::mem::swap(&mut a, &mut b);
        }
        if !selected.contains(&a.parent_id) || h[&b.parent_id][1] != e.top {
            continue;
        }
        require(
            a.axis < 2
                && b.axis < 2
                && a.domain[1] == [Ratio::zero(), Ratio::one()]
                && b.domain[1] == [Ratio::zero(), e.contact]
                && !j.orientation.swap
                && !j.orientation.flip_second,
            "wall does not span the floor height",
        )?;
        for r in [a, b] {
            let s = Side {
                axis: r.axis,
                upper: r.upper,
            };
            require(
                sides
                    .insert(r.parent_id.clone(), s)
                    .is_none_or(|old| old == s),
                "two treated sides in one strip",
            )?;
        }
    }
    require(!sides.is_empty(), "no wall")?;
    Ok(sides)
}

// Carry the same displacement to the other parents of a vertex, including
// a hanging vertex in a linear cross section. Validate every resulting
// rational interface, including those outside the selected ring.
fn continuation(
    body: &WideNurbsBody,
    e: &Edit,
    sides: &Sides,
    h: &BTreeMap<String, [Q; 2]>,
) -> Result<Corners> {
    let mut shifts = Corners::new();
    for tall in [false, true] {
        let mut next = BTreeMap::new();
        for p in &body.parents {
            let Some(&face) = sides.get(&p.id) else {
                continue;
            };
            if (h[&p.id][1] == e.top) != tall {
                continue;
            }
            let offsets = face.offsets(p, e)?;
            let mut ends = vec![];
            for &(i, ref n) in [
                offsets.first().ok_or("empty rail")?,
                offsets.last().ok_or("empty rail")?,
            ] {
                let c = e.frame.xy(p.controls[i * p.shape[2]]);
                let x = affine(&c);
                let d = [&n[0] / &c[2], &n[1] / &c[2], q(1)];
                require(
                    shifts
                        .insert(x.clone(), d.clone())
                        .is_none_or(|old| old == d),
                    "sharp corner in wall",
                )?;
                ends.push(x);
            }
            require(
                next.insert(ends[0].clone(), ends[1].clone()).is_none(),
                "forked wall",
            )?;
        }
        let start = next.keys().next().cloned().ok_or("missing ring")?;
        let mut x = start.clone();
        while let Some(y) = next.remove(&x) {
            x = y;
        }
        require(x == start && next.is_empty(), "multiple or open loops")?;
    }
    let parents: BTreeMap<_, _> = body.parents.iter().map(|p| (&p.id, p)).collect();
    for j in &body.interfaces {
        for (a, b) in [(&j.first, &j.second), (&j.second, &j.first)] {
            if h[&a.parent_id][1] != e.top
                || h[&b.parent_id][1] != e.top
                || a.axis >= 2
                || b.axis >= 2
            {
                continue;
            }
            let p = parents[&a.parent_id];
            if p.shape[1 - a.axis] != 2 {
                continue;
            }
            let ends = |p: &Parent, axis: usize, upper: bool| {
                let mut s = Side { axis, upper }.indices(p, true);
                s.sort_unstable();
                [s[0], s[s.len() - 1]].map(|i| affine(&e.frame.xy(p.controls[i * p.shape[2]])))
            };
            let [x, y] = ends(p, a.axis, a.upper);
            let d = if x[0] == y[0] { 1 } else { 0 };
            require(x[d] != y[d], "collapsed cross section")?;
            for z in ends(parents[&b.parent_id], b.axis, b.upper) {
                let t = (&z[d] - &x[d]) / (&y[d] - &x[d]);
                if t <= q(0) || t >= q(1) || z[1 - d] != &x[1 - d] + &t * (&y[1 - d] - &x[1 - d]) {
                    continue;
                }
                let at = |x: &XY| shifts.get(x).cloned().unwrap_or_else(|| [q(0), q(0), q(0)]);
                let (u, v) = (at(&x), at(&y));
                let shift = std::array::from_fn(|i| &u[i] + &t * (&v[i] - &u[i]));
                if shift != [q(0), q(0), q(0)] {
                    require(
                        shifts
                            .insert(z, shift.clone())
                            .is_none_or(|old| old == shift),
                        "inconsistent continuation",
                    )?;
                }
            }
        }
    }
    Ok(shifts)
}

fn context(
    body: &WideNurbsBody,
    floor: &str,
    op: &str,
    radius: Ratio,
) -> Result<(Edit, BTreeMap<String, [Q; 2]>)> {
    level_context(body, floor, op, radius, None)
}

// The standard route has two levels. A connected terminal selection can
// also admit remote caps strictly above the entire treatment band.
fn level_context(
    body: &WideNurbsBody,
    floor: &str,
    op: &str,
    radius: Ratio,
    seed: Option<&str>,
) -> Result<(Edit, BTreeMap<String, [Q; 2]>)> {
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    require(
        body.embedded_edges.is_empty() && !op.is_empty() && radius.numerator() > 0,
        "expected sharp body, identity and positive radius",
    )?;
    let frame = Frame::new(body.parents.first().ok_or("empty body")?)?;
    let mut heights = BTreeMap::new();
    for p in &body.parents {
        heights.insert(p.id.clone(), frame.heights(p)?);
    }
    let [base, z] = body
        .boundary_regions
        .iter()
        .find(|f| {
            f.feature == floor
                && f.region.axis == 2
                && f.region.upper
                && seed.is_none_or(|id| id == f.region.parent_id)
        })
        .and_then(|f| heights.get(&f.region.parent_id))
        .ok_or("missing floor")?
        .clone();
    let top = heights
        .values()
        .map(|h| h[1].clone())
        .max()
        .ok_or("no stock")?;
    let r = rational(radius);
    require(
        &z + &r < top
            && heights.values().all(|v| {
                v[0] == base && (v[1] == z || v[1] == top || (seed.is_some() && v[1] > &z + &r))
            }),
        "incompatible levels or depth",
    )?;
    let frac = |t: Q| stored_ratio((t - &base) / (&top - &base)).map_err(|_| "knot overflow");
    let edit = Edit {
        frame,
        contact: frac(z.clone())?,
        end: frac(&z + &r)?,
        base,
        floor: z.clone(),
        top,
        radius: r,
        half: Ratio::new(1, 2)?,
        frames: frame::Rails::default(),
        local_rise: body.boundary_regions.iter().any(|w| {
            w.region.axis == 2
                && w.region.upper
                && w.feature != floor
                && heights[&w.region.parent_id][1] == z
        }),
    };
    if body.boundary_regions.iter().any(|f| {
        f.lineage.field("operation_id").and_then(Json::text) == Ok(op)
            || f.lineage
                .field("operation_ids")
                .and_then(Json::items)
                .is_ok_and(|ids| ids.iter().any(|k| k.text() == Ok(op)))
    }) {
        return Err("duplicate operation");
    }
    Ok((edit, heights))
}
