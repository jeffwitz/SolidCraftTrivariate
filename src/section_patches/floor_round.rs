//! Experimental bottom round on a closed convex chain of straight and circular walls.
//! Work only on verified upright columns. Move the end of each automatic
//! interface into the round. Both incident parents keep a regular corner.
use super::{
    geometry::{affine, exact_circle, H},
    jacobian3,
};
use crate::{
    constraint_system::Ratio,
    exact::{bezier::Q, polynomial::rational_sqrt},
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, WideNurbsBody},
    nurbs_volume::{rational, stored_ratio, WideNurbsVolume as Parent},
};
use num_traits::{Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};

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
        require(p.shape[2] == 2, "expected linear height")?;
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
        require(
            p.shape[1..] == [2, 2] && p.degrees[1..] == [1, 1],
            "expected ruled sharp columns",
        )?;
        let z = [self.z(p.controls[0]), self.z(p.controls[1])];
        require(
            z[1] > z[0]
                && p.controls.chunks_exact(2).all(|c| {
                    self.xy(c[0]) == self.xy(c[1]) && self.z(c[0]) == z[0] && self.z(c[1]) == z[1]
                }),
            "nonparallel or nonprismatic column",
        )?;
        Ok(z)
    }
}

/// Homogeneous unit offset into the pocket. Each span must be an
/// oriented segment or a certified circular arc. Require a smooth chain.
fn normals(chain: &[H], degree: usize, r: &Q) -> Result<Vec<[Q; 2]>> {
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
        let offsets: Vec<[Q; 2]> = if degree == 1 {
            let l = rational_sqrt(&(&tangent[0] * &tangent[0] + &tangent[1] * &tangent[1]))
                .filter(|v| v.is_positive())
                .ok_or("nonrational unit normal")?;
            span.iter()
                .map(|h| [-&tangent[1] * &h[2] / &l, &tangent[0] * &h[2] / &l])
                .collect()
        } else {
            let (c, rho) = exact_circle(span).ok_or("noncircular wall")?;
            require(
                &rho > r && &tangent[0] * (&c[1] - &a[1]) > &tangent[1] * (&c[0] - &a[0]),
                "nonconvex arc or exhausted radius",
            )?;
            span.iter()
                .map(|h| std::array::from_fn(|i| (&c[i] * &h[2] - &h[i]) / &rho))
                .collect()
        };
        if start > 0 {
            require(result.pop() == Some(offsets[0].clone()), "corner in wall")?;
        }
        result.extend(offsets);
    }
    Ok(result)
}

struct Edit {
    frame: Frame,
    base: Q,
    floor: Q,
    top: Q,
    radius: Q,
    contact: Ratio,
    end: Ratio,
    half: Ratio,
}
fn blend(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|i| (&a[i] + &b[i]) / q(2))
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
    fn construct(&self, p: &Parent, tall: bool) -> Result<Parent> {
        let mut degrees = p.degrees;
        let mut knots = p.knots.clone();
        let mut shape = p.shape;
        let dir = if tall { 2 } else { 1 };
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
        let f = self.frame;
        let wall: Vec<H> = p
            .controls
            .chunks_exact(4)
            .map(|row| f.xy(row[if tall { 2 } else { 0 }]))
            .collect();
        // A control triple describes its own circular arc only after
        // Bézier extraction. Require already separated quadratic spans.
        if p.degrees[0] == 2 {
            let internal = &p.knots[0][3..p.knots[0].len() - 3];
            require(
                internal
                    .chunks(2)
                    .all(|pair| pair.len() == 2 && pair[0] == pair[1]),
                "wall arc requires Bezier spans",
            )?;
        }
        let normals = normals(&wall, p.degrees[0], &self.radius)?;
        let mut net = Vec::new();
        for (i, (h, n)) in wall.iter().zip(normals.iter()).enumerate() {
            let other = f.xy(p.controls[4 * i + if tall { 0 } else { 2 }]);
            if tall {
                self.wall_rows(h, n, &other, &mut net);
            } else {
                self.floor_rows(h, n, &other, &mut net);
            }
        }
        Parent::from_exact(p.id.clone(), degrees, knots, shape, &net)
            .map_err(|_| "round storage overflow")
    }
    fn wall_rows(&self, h: &H, n: &[Q; 2], outer: &H, net: &mut Vec<Point>) {
        for (edge, d) in [(outer, &[Q::zero(), Q::zero()]), (h, n)] {
            let start = times(&self.frame.point(edge, &self.base), 10);
            let split = self.profile(edge, d, 4, 2, 10);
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
        op: &str,
    ) -> Result<Option<DesignBoundaryRegion>> {
        let r = &mut face.region;
        if !r.upper || r.axis != if tall { 1 } else { 2 } {
            return Ok(None);
        }
        let gap = if tall { self.end } else { self.half };
        let lo = if tall { self.contact } else { Ratio::zero() };
        require(
            r.domain[1] == [lo, Ratio::one()],
            "unexpected split of treated face",
        )?;
        r.domain[1][0] = gap;
        let mut part = face.clone();
        part.region.domain[1] = [lo, gap];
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
        .find(|f| f.feature == floor && f.region.axis == 2 && f.region.upper)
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
            && heights
                .values()
                .all(|v| v[0] == base && (v[1] == z || v[1] == top)),
        "incompatible levels or depth",
    )?;
    let frac = |t: Q| stored_ratio((t - &base) / (&top - &base)).map_err(|_| "knot overflow");
    let edit = Edit {
        frame,
        contact: frac(z.clone())?,
        end: frac(&z + &r)?,
        base,
        floor: z,
        top,
        radius: r,
        half: Ratio::new(1, 2)?,
    };
    let (low, high) = supports(body, &edit, &heights)?;
    require(
        heights
            .iter()
            .all(|(id, h)| h[1] != edit.top || high.contains(id)),
        "additional raised regions",
    )?;
    let mut out = body.clone();
    for p in &mut out.parents {
        if low.contains(&p.id) || high.contains(&p.id) {
            *p = edit.construct(p, high.contains(&p.id))?;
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
        if !low.contains(&id) && !high.contains(&id) {
            continue;
        }
        if let Some(piece) = edit.divide(f, high.contains(&id), op)? {
            require(
                !low.contains(&id) || f.feature == floor,
                "different floor lineage",
            )?;
            extra.push(piece);
            seen.insert(id);
        }
    }
    require(
        seen.len() == low.len() + high.len(),
        "missing boundary support",
    )?;
    out.boundary_regions.extend(extra);
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    certify(&out)?;
    Ok(out)
}

fn supports(
    body: &WideNurbsBody,
    e: &Edit,
    h: &BTreeMap<String, [Q; 2]>,
) -> Result<(BTreeSet<String>, BTreeSet<String>)> {
    let mut low = BTreeSet::new();
    let mut high = BTreeSet::new();
    let unit = [Ratio::zero(), Ratio::one()];
    let mut next = BTreeMap::new();
    for j in &body.interfaces {
        let (mut a, mut b) = (&j.first, &j.second);
        if h[&a.parent_id][1] > h[&b.parent_id][1] {
            std::mem::swap(&mut a, &mut b);
        }
        if h[&a.parent_id][1] != h[&b.parent_id][1] {
            require(
                a.axis == 1
                    && !a.upper
                    && b.axis == 1
                    && b.upper
                    && a.domain == [unit; 2]
                    && b.domain[1] == [Ratio::zero(), e.contact]
                    && !j.orientation.swap
                    && !j.orientation.flip_second,
                "wall is not a full incident strip",
            )?;
            low.insert(a.parent_id.clone());
            high.insert(b.parent_id.clone());
        } else if a.axis == 0
            && b.axis == 0
            && a.upper != b.upper
            && a.domain == [unit; 2]
            && b.domain == [unit; 2]
        {
            if !a.upper {
                std::mem::swap(&mut a, &mut b);
            }
            next.insert(a.parent_id.clone(), b.parent_id.clone());
        }
    }
    for ids in [&low, &high] {
        let start = ids.first().ok_or("no wall")?;
        let mut id = start;
        for i in 0..ids.len() {
            require(
                ids.contains(id) && (i == 0 || id != start),
                "multiple or open loops",
            )?;
            id = next.get(id).ok_or("unsupported transverse adjacency")?;
        }
        require(id == start, "open chain")?;
    }
    Ok((low, high))
}

fn certify(body: &WideNurbsBody) -> Result<()> {
    for p in &body.parents {
        for cell in p.extract_bezier().map_err(|_| "span extraction")? {
            let b = cell.block;
            let controls = b
                .controls
                .iter()
                .map(|h| {
                    let mut row = [0i64; 4];
                    for (o, &v) in row.iter_mut().zip(h) {
                        *o = v.try_into().map_err(|_| "certificate width")?;
                    }
                    Ok(row)
                })
                .collect::<Result<Vec<_>>>()?;
            require(
                jacobian3::verdict(b.degrees, &controls, &[]) == jacobian3::Verdict::Certified,
                "strict span orientation unproved",
            )?;
        }
    }
    Ok(())
}
