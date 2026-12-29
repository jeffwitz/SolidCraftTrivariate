//! Both tools enter on the positive side of their own local coordinate.
//! Split the common projection at every floor/wall event. On each open
//! strip all signs are constant, so a rectangle is kept exactly when
//! neither tool occupies it. No bottom is extended through the other bore.
use super::*;
mod pyramid;
use crate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use crate::{exact::tensor_jacobian::TensorBernstein as B, nurbs_body::geometry::contains};
use std::collections::BTreeMap;

// The graph fitter inserts internal knots. Do not turn each span into
// a separate support or coupling constraint. Assemble only matching
// longitudinal clocks, then recheck the complete interface below.
fn follows(a: &BoundaryRegion, b: &BoundaryRegion) -> bool {
    a.axis != 0
        && a.parent_id == b.parent_id
        && a.axis == b.axis
        && a.upper == b.upper
        && a.domain[1] == b.domain[1]
        && a.domain[0][1] == b.domain[0][0]
}
fn join(mut links: Vec<VolumeInterface>) -> Vec<VolumeInterface> {
    use crate::nurbs_body::geometry::q;
    links.sort_by(|x, y| {
        (
            &x.first.parent_id,
            &x.second.parent_id,
            x.first.axis,
            x.first.upper,
            q(x.first.domain[0][0]),
        )
            .cmp(&(
                &y.first.parent_id,
                &y.second.parent_id,
                y.first.axis,
                y.first.upper,
                q(y.first.domain[0][0]),
            ))
    });
    let mut result: Vec<VolumeInterface> = vec![];
    for v in links {
        let o = &v.orientation;
        if !o.swap && !o.flip_first && !o.flip_second {
            if let Some(u) = result.last_mut().filter(|u| {
                u.orientation == *o && follows(&u.first, &v.first) && follows(&u.second, &v.second)
            }) {
                let len = |r: &BoundaryRegion| q(r.domain[0][1]) - q(r.domain[0][0]);
                if len(&u.first) * len(&v.second) == len(&v.first) * len(&u.second) {
                    u.first.domain[0][1] = v.first.domain[0][1];
                    u.second.domain[0][1] = v.second.domain[0][1];
                    continue;
                }
            }
        }
        result.push(v)
    }
    result
}

#[derive(Clone, Copy)]
enum Side<'a> {
    Stock,
    Floor(&'a Sweep),
    Wall(&'a Sweep, &'a str),
}
type FaceMap<'a> = [[Option<Side<'a>>; 2]; 3];
struct Line<'a> {
    at: Vec<Q>,
    side: Side<'a>,
}
type Band<'a, 'b> = [&'b Line<'a>; 2];
fn lines<'a>(
    s: &'a [Sweep; 2],
    strip: &'a Strip,
    b: &Bounds,
    floors: &[Q; 2],
    i: usize,
) -> Result<Vec<Line<'a>>> {
    let n = strip.x.len();
    let mut list = vec![Line {
        at: vec![floors[i].clone(); n],
        side: Side::Floor(&s[i]),
    }];
    for x in &b[i + 1] {
        list.push(Line {
            at: vec![x.clone(); n],
            side: Side::Stock,
        });
    }
    for (branch, at) in &strip.walls[1 - i] {
        list.push(Line {
            at: at.clone(),
            side: Side::Wall(&s[1 - i], &branch.id),
        });
    }
    list.sort_by(|x, y| x.at.cmp(&y.at));
    for pair in list.windows(2) {
        for (j, (lo, hi)) in pair[0].at.iter().zip(&pair[1].at).enumerate() {
            if lo > hi || (lo == hi && j != 0 && j + 1 != n) {
                return Err("unproved order of blind floor and wall");
            }
        }
    }
    Ok(list)
}

fn bands<'a, 'b>(list: &'b [Line<'a>]) -> impl Iterator<Item = (Band<'a, 'b>, bool, bool)> + 'b {
    let (mut front, mut bore) = (false, false);
    list.windows(2).map(move |w| {
        match w[0].side {
            Side::Stock => (),
            Side::Floor(_) => front = true,
            Side::Wall(_, _) => bore = !bore,
        }
        ([&w[0], &w[1]], front, bore)
    })
}

struct Chart<'a> {
    volumes: Vec<NurbsVolume>,
    sides: Vec<FaceMap<'a>>,
}
fn half(row: &[Q]) -> Vec<Q> {
    let (l, r) = crate::exact::bezier::split(
        &row.iter().map(|x| [x.clone()]).collect::<Vec<_>>(),
        &Q::new(1.into(), 2.into()),
    );
    l.into_iter()
        .chain(r.into_iter().skip(1))
        .map(|[a]| a)
        .collect()
}
fn split(row: &[Q], first: bool, last: bool) -> Vec<Q> {
    let mut a = row.to_vec();
    if first {
        a.splice(..4, half(&row[..4]));
    }
    if last {
        a.splice(a.len() - 4.., half(&row[row.len() - 4..]));
    }
    a
}

impl<'a> Chart<'a> {
    fn fill(&mut self, xs: &[Q], grid: [&[Line<'a>]; 2]) -> Result<()> {
        let n = xs.len() - 1;
        let tips = [0, n].map(|i| {
            grid.iter()
                .any(|lines| lines.windows(2).any(|w| w[0].at[i] == w[1].at[i]))
        });
        let doubled = [0, n].map(|i| {
            grid.iter()
                .all(|list| list.windows(2).any(|w| w[0].at[i] == w[1].at[i]))
        });
        for (y, fy, by) in bands(grid[0]) {
            for (z, fz, bz) in bands(grid[1]) {
                if fy && bz || fz && by {
                    continue;
                }
                let mut data = [xs, &y[0].at, &y[1].at, &z[0].at, &z[1].at].map(<[Q]>::to_vec);
                if n == 3 && tips == [true, true] {
                    data = data.map(|c| half(&c));
                }
                // An extension of a wall beyond its own floor and a floor
                // outside its cutter footprint are internal cuts. Never let
                // missing incidence silently turn one into a load surface.
                let exposed = |lane: Band<'a, '_>, front: bool, bore: bool| {
                    lane.map(|l| match l.side {
                        Side::Floor(_) if !bore => None,
                        Side::Wall(_, _) if !front => None,
                        side => Some(side),
                    })
                };
                let sides = [exposed(y, fz, bz), exposed(z, fy, by)];
                self.boxes(data, tips, sides, doubled)?;
            }
        }
        Ok(())
    }

    fn boxes(
        &mut self,
        data: [Vec<Q>; 5],
        tips: [bool; 2],
        sides: [[Option<Side<'a>>; 2]; 2],
        doubled: [bool; 2],
    ) -> Result<()> {
        let last = data[0].len() - 1;
        let mut range = [0, last];
        let mut split_at = tips;
        let mut halves = [false; 2];
        for (e, i) in [0, last].into_iter().enumerate() {
            let taper = [1, 3].map(|j| data[j][i] == data[j + 1][i]);
            if !taper.contains(&true) {
                continue;
            }
            if doubled[e] {
                for j in 0..2 {
                    halves[j] |= taper[j];
                }
            }
            if taper == [true, true] {
                self.pyramid(&data, i != 0, sides)?;
            } else {
                let dim = usize::from(taper[1]);
                self.tip(&data, dim, i != 0, sides)?;
            }
            range[e] = if e == 0 { 3 } else { last - 3 };
            split_at[e] = false;
        }
        if range[0] < range[1] {
            let rows = data.map(|c| split(&c[range[0]..=range[1]], split_at[0], split_at[1]));
            if halves == [true, true] {
                return self.continue_base(&rows, sides);
            }
            for i in 0..=usize::from(halves[0]) {
                for j in 0..=usize::from(halves[1]) {
                    let mut r = rows.clone();
                    let mut map = sides;
                    for d in 0..2 {
                        if halves[d] {
                            let at = 2 * d + 1;
                            let end = 1 - [i, j][d];
                            map[d][end] = None;
                            r[at + end] = rows[at]
                                .iter()
                                .zip(&rows[at + 1])
                                .map(|(a, b)| (a + b) / Q::from_integer(2.into()))
                                .collect();
                        }
                    }
                    let [x, l, h, b, t] = r;
                    let mut net = vec![];
                    for (n, u) in x.into_iter().enumerate() {
                        for a in [&l[n], &h[n]] {
                            for z in [&b[n], &t[n]] {
                                net.push([u.clone(), a.clone(), z.clone(), Q::one()]);
                            }
                        }
                    }
                    parent(&mut self.volumes, [3, 1, 1], net)?;
                    self.sides.push([[None; 2], map[0], map[1]]);
                }
            }
        }
        Ok(())
    }

    // Three strictly convex quads tile (0,0),(1,0),(1,1) in (s,r).
    // Only the width of the closing interval vanishes at s=0. Taking
    // r/s of that width gives a polynomial with strictly positive ratio
    // width/s. The four remaining rails keep their shared parameter s.
    fn tip(
        &mut self,
        data: &[Vec<Q>; 5],
        dim: usize,
        right: bool,
        sides: [[Option<Side<'a>>; 2]; 2],
    ) -> Result<()> {
        let row = |i: usize| if right { data[0].len() - 1 - i } else { i };
        let swap = right != (dim == 1);
        let vertices = [[0, 0], [6, 0], [6, 6]];
        let mid = |i: usize, j: usize| [0, 1].map(|k| (vertices[i][k] + vertices[j][k]) / 2);
        let edge = |i| match i {
            0 => sides[dim][0],
            2 => sides[dim][1],
            _ => None,
        };
        for i in 0..3 {
            let prev = (i + 2) % 3;
            let mut corners = [vertices[i], mid(i, prev), mid(i, (i + 1) % 3), [4, 2]];
            let mut faces = [[edge(prev), None], [edge(i), None], sides[1 - dim]];
            if swap {
                corners.swap(1, 2);
                faces.swap(0, 1);
            }
            let bi = |k: usize, inv: bool| {
                B::new(
                    [1, 1, 0],
                    corners
                        .map(|p| Q::new(if inv { 6 - p[k] } else { p[k] }.into(), 6.into()))
                        .to_vec(),
                )
            };
            let (c, r) = wedge::triangle_basis(bi(0, false)?, bi(0, true)?, bi(1, false)?)?;
            let base = 2 * dim + 1;
            let mut net = vec![];
            for k in 0..16 {
                let w = |j: usize| Q::from_integer([1, 3, 3, 1][j].into());
                let eval = |l: usize| {
                    (0..4)
                        .map(|j| &data[l][row(j)] * &c[j].values[k] * w(j))
                        .sum::<Q>()
                };
                let value = eval(base)
                    + (1..4)
                        .map(|j| {
                            (&data[base + 1][row(j)] - &data[base][row(j)])
                                * &r[j - 1].values[k]
                                * w(j)
                        })
                        .sum::<Q>();
                for a in 0..2 {
                    let mut h = [eval(0), value.clone(), eval(3 - 2 * dim + a), Q::one()];
                    if dim == 1 {
                        h.swap(1, 2);
                    }
                    net.push(h);
                }
            }
            parent(&mut self.volumes, [3, 3, 1], net)?;
            self.sides.push(faces);
        }
        Ok(())
    }

    fn finish(self, b: &Bounds, stock: &str) -> Result<NurbsBody> {
        let mut faces = vec![];
        let mut tags = BTreeMap::new();
        for (v, map) in self.volumes.iter().zip(self.sides) {
            tags.insert(v.id.clone(), map);
            faces.extend(pieces(v)?);
        }
        let interfaces = incidence(&self.volumes, &faces)?;
        let mut regions: Vec<DesignBoundaryRegion> = vec![];
        for f in faces {
            let r = f.region;
            if interfaces
                .iter()
                .flat_map(|i| [&i.first, &i.second])
                .any(|a| contains(&r, a))
            {
                continue;
            }
            let side = tags[&r.parent_id][r.axis][r.upper as usize];
            let side = match side {
                Some(a) => a,
                None if b[0].iter().any(|x| f.corners.iter().all(|p| &p[0] == x)) => Side::Stock,
                None => return Err("unmatched interior blind seam"),
            };
            let (op, role, edge) = match side {
                Side::Stock => (stock, "stock", None),
                Side::Floor(a) => (a.op.as_str(), "pocket_floor", None),
                Side::Wall(a, e) => (a.op.as_str(), "pocket_wall", Some(e)),
            };
            let mut lineage = object([
                ("operation_id", Json::String(op.into())),
                ("role", Json::String(role.into())),
            ]);
            if let (Some(e), Json::Object(l)) = (edge, &mut lineage) {
                l.insert("sketch_entity_id".into(), Json::String(e.into()));
            }
            if let Some(old) = regions
                .iter_mut()
                .rev()
                .take_while(|v| v.region.parent_id == r.parent_id)
                .find(|v| follows(&v.region, &r) && v.lineage == lineage)
            {
                old.region.domain[0][1] = r.domain[0][1];
                continue;
            }
            regions.push(DesignBoundaryRegion {
                region: r,
                feature: format!("feature/{op}/{role}"),
                lineage,
                metadata: object([]),
            });
        }
        let body = NurbsBody {
            parents: self.volumes,
            interfaces: join(interfaces),
            boundary_regions: regions,
            embedded_edges: vec![],
        };
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        Ok(body)
    }
}

pub(in crate::section_patches) fn blind_pair(
    b: &Bounds,
    floors: &[Q; 2],
    compact: bool,
    profiles: [(Loop, String); 2],
    stock: &str,
) -> Result<NurbsBody> {
    let [a, c] = profiles;
    let mut s = [
        sweep(a.0, a.1, None, Some(&floors[1]))?,
        sweep(c.0, c.1, None, Some(&floors[0]))?,
    ];
    if s[0].ends[1] == s[1].ends[0] || s[1].ends[1] == s[0].ends[0] {
        return Err("unresolved tangency of blind drill projections");
    }
    s[0].compact = compact;
    let strips = strips::<false, true, false>(&s, b, &b[2][0])?;
    let mut chart = Chart {
        volumes: vec![],
        sides: vec![],
    };
    for strip in &strips {
        let y = lines(&s, strip, b, floors, 0)?;
        let z = lines(&s, strip, b, floors, 1)?;
        chart.fill(&strip.x, [&y, &z])?;
    }
    chart.finish(b, stock)
}
