//! A rolling corner between two straight floor fillets. The three
//! surviving parent sides share one stereographic octant. The pole is
//! interior to the cap chart instead of a collapsed radial interface.
use super::*;
mod meridian;
use meridian::Sweep;

pub(super) struct Corner {
    pub origin: XY,
    pub axes: [XY; 2],
    pub ops: [Finish; 2],
    pub floor: String,
}

fn mix<const N: usize>(a: &[Q; N], b: &[Q; N], s: &Q) -> [Q; N] {
    std::array::from_fn(|i| &a[i] + s * (&b[i] - &a[i]))
}

fn coords(p: &Parent, e: &Edit, t: &XY) -> XY {
    let [u, v] = t;
    let at = |i: usize| affine(&e.frame.xy(p.controls[i * p.shape[2]]));
    mix(&mix(&at(0), &at(1), v), &mix(&at(2), &at(3), v), u)
}

impl Corner {
    fn local(&self, x: &XY) -> XY {
        std::array::from_fn(|i| {
            (0..2)
                .map(|d| (&x[d] - &self.origin[d]) * &self.axes[i][d])
                .sum()
        })
    }
    fn global(&self, e: &Edit, h: &Point) -> Point {
        let mut a = [q(0), q(0), h[3].clone()];
        for d in 0..2 {
            a[d] = &self.origin[d] * &h[3] + &self.axes[0][d] * &h[0] + &self.axes[1][d] * &h[1];
        }
        let mut result = e.frame.point(&a, &e.floor);
        result[e.frame.axes[2]] += q(e.frame.sign) * &h[2];
        result
    }
}

// Unit coordinates on a quarter disk. The two equatorial pieces meet at
// (3/5,4/5). End weights are normalized at their common node. The
// lower square lies strictly inside the disk and shares two radial
// lines with the ruled upper pieces.
fn disk(x: &XY, r: &Q) -> H {
    let mut uv = [q(0), q(0), q(1)];
    for i in 0..2 {
        uv[i] = (q(1) - &x[i] / r).max(q(0)) / q(3);
    }
    uv
}
fn outer(i: usize, t: &Q) -> H {
    let a = if i == 0 { q(2) } else { q(3) };
    let w = &a * &a + q(1);
    let mut uv = [q(0), q(0), (&a * &a + t * t) / &w];
    uv[i] = (&a * &a - t * t) / &w;
    uv[1 - i] = q(2) * a * t / w;
    uv
}
fn surface(x: &XY, r: &Q, [u, v, w]: H) -> Point {
    let m = &u * &u + &v * &v;
    let d = &m + &w * &w;
    let xy = |i: usize, t: &Q| std::cmp::max(&x[i], r) * &d - q(2) * r * t * &w;
    [xy(0, &u), xy(1, &v), q(2) * r * m, d]
}

fn bottom(x: &XY, r: &Q) -> Point {
    surface(x, r, disk(x, r))
}

// A straight return stays in its original plane. Interpolate the actual
// meridian controls at its end to an affine height on the untouched side.
fn band(x: &XY, r: &Q, wall: Option<usize>, s: &Q) -> Point {
    if let Some(i) = wall {
        let t = (q(1) - &x[1 - i] / r).max(q(0));
        return surface(x, r, mix(&disk(x, r), &outer(i, &t), s));
    }
    let flat = [x[0].clone(), x[1].clone(), s * r, q(1)];
    let Some(i) = (0..2).find(|&i| x[i] < *r) else {
        return flat;
    };
    let mut end = x.clone();
    end[i] = q(0);
    let c = outer(i, &q(0));
    let a = bottom(&end, r);
    let b = surface(&end, r, c.clone());
    let h = surface(&end, r, mix(&disk(&end, r), &c, &(q(1) / q(2))));
    let mid: Point = std::array::from_fn(|d| q(2) * &h[d] - (&a[d] + &b[d]) / q(2));
    let mut last = [x[0].clone(), x[1].clone(), r.clone(), q(1)];
    last[i] = r.clone();
    let t = &x[i] / r;
    let top = mix(&b, &last, &t);
    last[2] /= q(2);
    let mid = mix(&mid, &last, &t);
    mix(&mix(&bottom(x, r), &mid, s), &mix(&mid, &top, s), s)
}

struct Chart<'a> {
    corner: &'a Corner,
    edit: &'a Edit,
    parent: &'a Parent,
    side: Option<Side>,
    wall: Option<usize>,
    sweep: Sweep,
    breaks: [Vec<Q>; 3],
    degrees: [usize; 3],
}
impl Chart<'_> {
    fn position(&self, t: &XY) -> XY {
        self.corner.local(&coords(self.parent, self.edit, t))
    }
    fn inner(&self, x: &XY, z: &Q) -> Point {
        let e = self.edit;
        let (lo, hi) = (rational(e.contact), rational(e.end));
        if z <= &lo {
            return mix(
                &[x[0].clone(), x[1].clone(), &e.base - &e.floor, q(1)],
                &self.sweep.bottom(x),
                &(z / &lo),
            );
        }
        if z <= &hi {
            return self.sweep.band(x, self.wall, &((z - &lo) / (&hi - &lo)));
        }
        let base = self.sweep.band(x, self.wall, &q(1));
        let top = self.sweep.top(x, self.wall, &(&e.top - &e.floor));
        mix(&base, &top, &((z - &hi) / (q(1) - &hi)))
    }
    fn eval(&self, [u, v, z]: [Q; 3]) -> Point {
        let e = self.edit;
        let mut t = [u, v];
        let h = if let Some(side) = self.side {
            let k = side.axis;
            let one = q(i128::from(side.upper));
            let s = (&t[k] - &one).abs();
            t[k] = one;
            let p = self.inner(&self.position(&t), &z);
            t[k] = q(i128::from(!side.upper));
            let [x, y] = self.position(&t);
            mix(
                &p,
                &[x, y, &e.base - &e.floor + (&e.top - &e.base) * z, q(1)],
                &s,
            )
        } else {
            self.inner(&self.position(&t), &(z * rational(e.contact)))
        };
        self.corner.global(e, &h)
    }
    fn build(&self) -> Result<Parent> {
        let (shape, controls) =
            crate::exact::spline_tensor::interpolate_pieces(self.degrees, &self.breaks, |t| {
                Ok(self.eval(t))
            })?;
        let mut knots: [Vec<Ratio>; 3] = std::array::from_fn(|_| vec![Ratio::zero()]);
        for a in 0..3 {
            for t in &self.breaks[a] {
                let b = stored_ratio(t.clone()).map_err(|_| "rolling corner station overflow")?;
                knots[a].extend(std::iter::repeat_n(b, self.degrees[a]));
            }
            knots[a].push(Ratio::one());
        }
        Parent::from_exact(
            self.parent.id.clone(),
            self.degrees,
            knots,
            shape,
            &controls,
        )
        .map_err(|_| "rolling corner storage")
    }
}

fn chart<'a>(
    parent: &'a Parent,
    corner: &'a Corner,
    edit: &'a Edit,
    side: Option<Side>,
) -> Result<Chart<'a>> {
    require(
        parent.shape == [2; 3]
            && parent
                .controls
                .iter()
                .all(|h| h[3] == parent.controls[0][3]),
        "expected bilinear strip with affine height",
    )?;
    let mut c = Chart {
        corner,
        edit,
        parent,
        side,
        wall: None,
        sweep: Sweep {
            size: corner.ops.each_ref().map(|op| rational(op.size)),
            bevel: corner.ops[1].bevel,
        },
        breaks: std::array::from_fn(|_| vec![q(0), q(1)]),
        degrees: [2, 2, 1],
    };
    if let Some(s) = side {
        c.breaks[2] = vec![q(0), rational(edit.contact), rational(edit.end), q(1)];
        c.degrees[s.axis] = 1;
        c.degrees[2] = 2;
    }
    for j in 0..2 {
        if side.is_some_and(|s| s.axis == j) {
            continue;
        }
        let at = |t: Q, l: Q| {
            let mut u = [l.clone(), l];
            u[j] = t;
            c.position(&u)
        };
        let l = q(i128::from(side.is_some_and(|s| s.upper)));
        let (a, b) = (at(q(0), l.clone()), at(q(1), l));
        let i = (0..2).find(|&i| a[i] != b[i]).ok_or("collapsed wall")?;
        require(
            a[1 - i] == b[1 - i] && a.iter().chain(&b).all(|x| !x.is_negative()),
            "expected orthogonal floor strips",
        )?;
        if side.is_none() {
            require(
                at(q(0), q(1))[i] == a[i] && at(q(1), q(1))[i] == b[i],
                "non-tensor floor strip",
            )?;
        } else if a[1 - i].is_zero() {
            c.wall = Some(1 - i);
            c.degrees[j] = 4;
        } else {
            require(
                a[1 - i] > c.sweep.size[1 - i],
                "insufficient return clearance",
            )?;
        }
        let mut lines = vec![c.sweep.size[i].clone()];
        if c.wall.is_some() && !c.sweep.spherical() {
            c.degrees[2] = 4;
            if c.wall == Some(1) {
                lines.push(&c.sweep.size[i] / q(2))
            }
        }
        for line in lines {
            let k = (line - &a[i]) / (&b[i] - &a[i]);
            if k > q(0) && k < q(1) {
                c.breaks[j].push(k)
            }
        }
        c.breaks[j].sort();
    }
    Ok(c)
}

fn stamp(mut face: DesignBoundaryRegion, f: &Finish, role: &str) -> DesignBoundaryRegion {
    face.metadata = object([("source_face", Json::String(face.feature))]);
    face.lineage = object([
        ("operation_id", Json::String(f.operation.clone())),
        ("role", Json::String(role.into())),
    ]);
    face.feature = format!("feature/{}/{}", f.operation, role.replace('_', "-"));
    face
}
fn sections(w: &DesignBoundaryRegion, c: &Chart) -> Result<Vec<DesignBoundaryRegion>> {
    let mut out = vec![];
    let r = &w.region;
    let a = if r.axis == 0 { 1 } else { 0 };
    let b = if r.axis == 2 { 1 } else { 2 };
    let split = |i: usize, d: usize| {
        let [lo, hi] = r.domain[d].map(rational);
        let mut points = vec![lo.clone()];
        points.extend(c.breaks[i].iter().filter(|x| *x > &lo && *x < &hi).cloned());
        points.push(hi);
        points
    };
    for u in split(a, 0).windows(2) {
        for v in split(b, 1).windows(2) {
            let mut cell = w.clone();
            for (j, h) in [u, v].iter().enumerate() {
                for i in 0..2 {
                    cell.region.domain[j][i] =
                        stored_ratio(h[i].clone()).map_err(|_| "region overflow")?;
                }
            }
            let mut t = [q(i128::from(r.upper)), q(i128::from(r.upper))];
            t[a] = (&u[0] + &u[1]) / q(2);
            if b == 1 {
                t[b] = (&v[0] + &v[1]) / q(2)
            }
            let [x, y] = c.position(&t);
            let e = c.edit;
            let turn = x < c.sweep.size[0] && y < c.sweep.size[1];
            let kind = if b == 2 && v[0] >= rational(e.end) {
                (turn && (c.sweep.spherical() || c.wall == Some(0) || x < &c.sweep.size[0] / q(2)))
                    .then_some((
                        1,
                        if c.sweep.bevel {
                            "upright_chamfer"
                        } else {
                            "upright_round"
                        },
                    ))
            } else if turn {
                Some((1, "rolling_corner"))
            } else if x < e.radius {
                Some((0, "floor_round"))
            } else if y < c.sweep.size[1] {
                Some((
                    1,
                    if c.sweep.bevel {
                        "floor_chamfer"
                    } else {
                        "floor_round"
                    },
                ))
            } else {
                None
            };
            out.push(if let Some((id, role)) = kind {
                stamp(cell, &c.corner.ops[id], role)
            } else {
                cell
            });
        }
    }
    Ok(out)
}

pub(super) fn build(
    body: &WideNurbsBody,
    e: &Edit,
    corner: &Corner,
    selected: &BTreeMap<usize, Finish>,
) -> Result<WideNurbsBody> {
    require(
        selected.values().all(|f| corner.ops.contains(f))
            && !corner.ops[0].bevel
            && rational(corner.ops[0].size) == e.radius
            && (!corner.ops[1].bevel || rational(corner.ops[1].size) < e.radius),
        "unsupported rolling corner or collapsed cone apex",
    )?;
    let ids = junction::walls(body, e, &corner.floor)?;
    let mut walls = BTreeMap::new();
    for &id in &ids {
        let r = &body.boundary_regions[id].region;
        let s = Side {
            axis: r.axis,
            upper: r.upper,
        };
        require(
            r.domain[0] == [Ratio::zero(), Ratio::one()]
                && walls.insert(r.parent_id.clone(), (s, id)).is_none(),
            "rolling corner requires complete wall strips",
        )?;
    }
    let mut out = body.clone();
    out.boundary_regions.clear();
    let mut hits = BTreeSet::new();
    for (p, dst) in body.parents.iter().zip(&mut out.parents) {
        let faces = body
            .boundary_regions
            .iter()
            .filter(|w| w.region.parent_id == p.id);
        let low = faces
            .clone()
            .any(|w| w.region.axis == 2 && w.region.upper && w.feature == corner.floor);
        let side = walls.get(&p.id).copied();
        if !low && side.is_none() {
            out.boundary_regions.extend(faces.cloned());
            continue;
        }
        let c = chart(p, corner, e, side.map(|(s, _)| s))?;
        if let Some((_, id)) = side {
            require(
                selected.get(&id) == c.wall.map(|i| &corner.ops[i]),
                "incomplete selection of rolling support",
            )?;
            if c.wall.is_some() {
                hits.insert(id);
            }
        }
        *dst = c.build()?;
        for w in faces {
            if (low && w.region.axis == 2 && w.region.upper && w.feature == corner.floor)
                || (c.wall.is_some() && side.is_some_and(|(_, id)| w == &body.boundary_regions[id]))
            {
                out.boundary_regions.extend(sections(w, &c)?);
            } else {
                out.boundary_regions.push(w.clone())
            }
        }
    }
    require(
        hits.iter().copied().eq(selected.keys().copied()),
        "missing rolling support",
    )?;
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    jacobian3::certify_vertex_spans(&out)?;
    Ok(out)
}
