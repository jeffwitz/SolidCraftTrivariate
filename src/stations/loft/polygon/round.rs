//! A rational circular correspondence chosen from one ordered polygon.
//! Each side has the same positive gauge at all heights. No projected
//! corner, approximate arc, collapsed centre or triangulated end cap.
use super::*;
use crate::exact::{
    planar::{clip, cross2, dot, orient, sub},
    sweep,
};

type Net = Vec<[Q; 3]>;

// A point inside the polygon's strict visibility kernel must exist for
// the collar construction. Compute the kernel even for non-convex outlines.
fn centre(p: &[Point]) -> Result<Point> {
    let limits: [[Q; 2]; 2] = from_fn(|i| {
        let values = p.iter().map(|q| q[i].clone());
        [values.clone().min().unwrap(), values.max().unwrap()]
    });
    let rect = [[0, 0], [1, 0], [1, 1], [0, 1]].map(|ij| from_fn(|i| limits[i][ij[i]].clone()));
    let region = clip(&rect, p);
    if signed_area(&region) <= Q::zero() {
        return Err("no open polygon visibility kernel".into());
    }
    let c = from_fn(|i| region.iter().map(|q| &q[i]).sum::<Q>() / n(region.len() as i64));
    if (0..p.len()).any(|i| orient(&p[i], &p[(i + 1) % p.len()], &c) <= Q::zero()) {
        return Err("unproved polygon visibility".into());
    }
    Ok(c)
}

// Only the angular correspondence is free. Choose nodes on a dyadic
// half-tangent grid to keep the common primitive gauge small. Each maps
// exactly to the requested circle. The strict arc test rejects collisions.
fn direction(mut v: Point, grid: &Q) -> Point {
    // The strict centre test excludes the zero vector.
    let mut turns = 0;
    while v[0] <= Q::zero() || v[1].is_negative() {
        v = [v[1].clone(), -v[0].clone()];
        turns += 1;
    }
    let [x, y] = v;
    let support = x.clone().max(y.clone()) + x.clone().min(y.clone()) / n(2);
    let t = (grid * y / (x + support)).round() / grid;
    let w = Q::one() + t.pow(2);
    let mut u = [(Q::one() - t.pow(2)) / &w, n(2) * t / w];
    for _ in 0..turns {
        u = [-u[1].clone(), u[0].clone()]
    }
    u
}

pub(super) fn arc(a: &Point, b: &Point) -> Result<Net> {
    let cross = cross2(a, b);
    if !cross.is_positive() {
        return Err("unproved minor circular arc".into());
    }
    let t = cross / (Q::one() + dot(a, b));
    let w = Q::one() + t.pow(2);
    let out = vec![
        [a[0].clone(), a[1].clone(), Q::one()],
        [&a[0] - &t * &a[1], &a[1] + &t * &a[0], Q::one()],
        [&b[0] * &w, &b[1] * &w, w],
    ];
    Ok(bezier::elevate(&out, 3)?)
}

struct Section {
    c: Point,
    rim: Ring,
    radius: Option<Q>,
}
impl Section {
    fn make(outline: Outline, directions: &[Point]) -> Result<Self> {
        let round = match outline {
            Outline::Linear(rim) => {
                if rim.points.len() != directions.len() {
                    return Err("loft corner count changed".into());
                }
                return Ok(Self {
                    c: centre(&rim.points)?,
                    rim,
                    radius: None,
                });
            }
            Outline::Circle(p) => p,
        };
        let c = round.centre();
        let radius = &round.bounds[1][0] - &c[0];
        let points = directions
            .iter()
            .map(|u| from_fn(|i| &c[i] + &radius * &u[i]))
            .collect();
        let rim = Ring {
            points,
            labels: vec![round.ids[0].clone(); directions.len()],
        };
        Ok(Self {
            c,
            rim,
            radius: Some(radius),
        })
    }
    fn core(&self) -> Ring {
        let mut r = self.rim.clone();
        for p in &mut r.points {
            *p = lerp(&self.c, p, &(Q::one() / n(2)))
        }
        r
    }
    fn rail(&self, k: usize, unit: &Net) -> Result<Net> {
        let p = &self.rim.points;
        let Some(r) = &self.radius else {
            return Ok(sweep::aligned_line(unit, &p[k], &p[(k + 1) % p.len()])?);
        };
        Ok(unit
            .iter()
            .map(|[x, y, w]| [r * x + &self.c[0] * w, r * y + &self.c[1] * w, w.clone()])
            .collect())
    }
}

// For i<j, B_i B'_j - B_j B'_i is nonnegative. Ordered control rays
// therefore prove strict polar advance of the rational curve. Common
// weights make the Euclidean controls linear in the physical height.
fn winding(sections: &[Section], outer: &[Net]) -> Result<()> {
    let points: Vec<Vec<Point>> = outer
        .iter()
        .map(|net| net.iter().map(|h| from_fn(|i| &h[i] / &h[2])).collect())
        .collect();
    for i in 0..points[0].len() {
        for j in i + 1..points[0].len() {
            let triple = |l: usize| [&sections[l].c, &points[l][i], &points[l][j]];
            if !(1..points.len()).all(|l| moving::left(triple(l - 1), triple(l))) {
                return Err("unproved moving collar winding".into());
            }
        }
    }
    Ok(())
}

fn wrap(sections: &[Section], rows: &[Ring], unit: &[Net]) -> Result<Vec<Chart>> {
    let mut out = vec![];
    for (k, curve) in unit.iter().enumerate() {
        let rails = sections
            .iter()
            .map(|s| s.rail(k, curve))
            .collect::<Result<Vec<_>>>()?;
        winding(sections, &rails)?;
        // Propagate an optional core midpoint to the collar by restriction,
        // even on a nonplanar interface. It is not a new design corner.
        let count = sections[0].rim.points.len();
        let end = lerp(
            &sections[0].c,
            &sections[0].rim.points[(k + 1) % count],
            &(Q::one() / n(2)),
        );
        let m = rows[0].labels.len();
        let split = rows[0].points[(out.len() + 1) % m] != end;
        let mut edges = rails
            .into_iter()
            .map(|rail| {
                if split {
                    let (l, r) = bezier::split(&rail, &(Q::one() / n(2)));
                    vec![l, r]
                } else {
                    vec![rail]
                }
            })
            .collect::<Vec<_>>();
        for _ in 0..edges[0].len() {
            let i = out.len();
            let mut planes = vec![];
            for (r, side) in rows.iter().zip(&mut edges) {
                let rail = side.remove(0);
                let mut plane = sweep::aligned_line(&rail, &r.points[i], &r.points[(i + 1) % m])?;
                plane.extend(rail);
                planes.push(plane);
            }
            out.push(Chart {
                planes,
                edges: vec![(0, true, rows.iter().map(|r| r.labels[i].clone()).collect())],
            });
        }
    }
    Ok(out)
}

pub(super) fn directions(ring: &Ring, c: &Point) -> Vec<Point> {
    let grid = n(2 * ring.points.len().next_power_of_two() as i64);
    ring.points
        .iter()
        .map(|v| direction(sub(v, c), &grid))
        .collect()
}

pub(super) fn charts(outlines: Vec<Outline>) -> Result<Vec<Chart>> {
    let ring = outlines
        .iter()
        .find_map(|r| match r {
            Outline::Linear(rim) => Some(rim),
            Outline::Circle(_) => None,
        })
        .ok_or("missing reference polygon")?;
    let c = centre(&ring.points)?;
    let rays = directions(ring, &c);
    let unit = (0..rays.len())
        .map(|i| arc(&rays[i], &rays[(i + 1) % rays.len()]))
        .collect::<Result<Vec<_>>>()?;
    let sections = outlines
        .into_iter()
        .map(|l| Section::make(l, &rays))
        .collect::<Result<Vec<_>>>()?;
    let (rows, quads) = plan(sections.iter().map(Section::core).collect())?;
    let mut out = wrap(&sections, &rows, &unit)?;
    for q in quads {
        let mut map = chart(&rows, q);
        map.edges.clear();
        out.push(map);
    }
    Ok(out)
}
