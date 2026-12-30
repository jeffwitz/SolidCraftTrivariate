//! Corner charts for orthogonal round bands. One common stereographic
//! disk, as in floor_round::rolling, expressed in the three support normals.
//! A square and two ruled returns cover the quarter disk without a pole
//! on an interface. No corner volume is inserted.
use super::{profiles::Profiles, tensor::Axis, *};
use crate::exact::spline_tensor;

const DEGREE: usize = 5;

#[derive(Clone)]
struct Tile {
    centre: Point3,
    axes: [Point3; 3],
    along: [usize; 2],
    side: usize,
    gauge: [Q; 4],
}

fn mix(x: &Q, y: &Q, t: &Q) -> Q {
    x + t * (y - x)
}

impl Tile {
    fn new(v: usize, axes: [Point3; 3], s: &Stock, to: [usize; 2]) -> Result<Self> {
        let origin = &s.view.points[v];
        let mut centre = origin.clone();
        for n in &axes {
            centre = difference(&centre, n);
        }
        let mut along = [0; 2];
        for i in 0..2 {
            let d = difference(&s.view.points[to[i]], origin);
            along[i] = axes
                .iter()
                .position(|a| dot(a, &d).is_negative() && cross(a, &d).iter().all(Zero::is_zero))
                .ok_or("corner needs three inward orthogonal rails")?;
        }
        if along[0] == along[1] {
            return Err("parallel cap directions");
        }
        let mut t = Self {
            centre,
            axes,
            along,
            side: 3 - along[0] - along[1],
            gauge: from_fn(|_| Q::one()),
        };
        t.gauge = from_fn(|i| {
            t.raw([fraction((i & 1) as i64, 1), fraction((i >> 1) as i64, 1)])[3]
                .clone()
                .recip()
        });
        Ok(t)
    }

    fn raw(&self, uv: [Q; 2]) -> H {
        let mut d = from_fn::<_, 3, _>(|_| Q::zero());
        for (i, u) in self.along.into_iter().zip(uv) {
            d[i] = u;
        }
        let mut disk = [
            (Q::one() - &d[0]) * fraction(1, 2),
            (Q::one() - &d[1]) * fraction(1, 2),
            Q::one(),
        ];
        if self.side != 2 {
            // The two arcs end at the same rational (3/5,4/5) point.
            let i = self.side;
            let k = fraction(1, 2 + i as i64);
            let z = &k * (Q::one() - &d[1 - i]);
            let scale = Q::one() + &k * &k;
            let mut rim = [Q::one() - &z * &z, &z + &z, Q::one() + &z * &z];
            rim.swap(0, i);
            disk = from_fn(|j| mix(&disk[j], &(&rim[j] / &scale), &d[2]));
        }
        let [a, b, c] = disk;
        let m = &a * &a + &b * &b;
        let w = &c * &c + &m;
        let s = [
            fraction(2, 1) * a * &c,
            fraction(2, 1) * b * &c,
            &c * &c - m,
        ];
        let mut x = mul(&self.centre, &w);
        for (n, t) in self.axes.iter().zip(s) {
            x = add(&x, &mul(n, &t));
        }
        let mut h = lift(&x);
        h[3] = w;
        h
    }

    fn eval(&self, uv: [Q; 2]) -> H {
        let [a, b, c, d] = &self.gauge;
        // A bilinear positive factor makes all four vertex weights one.
        let w = mix(&mix(a, b, &uv[0]), &mix(c, d, &uv[0]), &uv[1]);
        self.raw(uv).map(|k| k * &w)
    }
}

enum End {
    Fixed(H),
    Cap(Tile),
    Return {
        tile: Tile,
        axis: usize,
        shift: Point3,
    },
}
impl End {
    fn value(&self, mut u: [Q; 2]) -> H {
        match self {
            Self::Fixed(x) => x.clone(),
            Self::Cap(t) => t.eval(u),
            Self::Return { tile, axis, shift } => {
                u[*axis] = Q::one();
                let mut h = tile.eval(u);
                let w = h[3].clone();
                for i in 0..3 {
                    h[i] += &shift[i] * &w;
                }
                h
            }
        }
    }
}

pub(super) struct Chart {
    q: Face, // tensor order 00, 10, 01, 11
    ends: Vec<End>,
    bands: [[bool; 2]; 2],
}

impl Chart {
    fn new(s: &Stock, p: &Plan, q: Face, frames: &Map<usize, [Point3; 3]>) -> Result<Self> {
        let mut tiles = Map::new();
        let mut bands = [[false; 2]; 2];
        for (i, v) in q.into_iter().enumerate() {
            let to = [q[i ^ 1], q[i ^ 2]];
            for a in 0..2 {
                if p.sites.contains_key(&key([v, to[1 - a]])) {
                    bands[a][(i >> a) & 1] = true
                }
            }
            if let Some(frame) = frames.get(&v) {
                tiles.insert(i, Tile::new(v, frame.clone(), s, to)?);
            }
        }
        let mut ends = vec![];
        for (i, v) in q.into_iter().enumerate() {
            if let Some(t) = tiles.get(&i) {
                ends.push(End::Cap(t.clone()));
                continue;
            }
            let mut end = End::Fixed(lift(&s.view.points[v]));
            for a in 0..2 {
                if !bands[1 - a][(i >> (1 - a)) & 1] {
                    continue;
                }
                let j = i ^ (1 << a);
                let tile = tiles.get(&j).ok_or("incomplete corner boundary")?.clone();
                let d = difference(&s.view.points[v], &s.view.points[q[j]]);
                let shift = add(&d, &tile.axes[tile.along[a]]);
                if !dot(&d, &shift).is_positive() {
                    return Err("short return rail");
                }
                end = End::Return {
                    tile,
                    axis: a,
                    shift,
                };
            }
            ends.push(end);
        }
        Ok(Self { q, ends, bands })
    }

    /// Interpolate between cap ends only in the straight part of a rail.
    /// On a cap the two ruled coordinates are constant. The disk map
    /// has bidegree at most two, the inverse projection doubles it and
    /// the positive gauge adds one. Each span has bidegree at most five.
    fn value(&self, t: [Q; 2]) -> H {
        let mut u = [Q::one(), Q::one()];
        let l: [Q; 2] = from_fn(|a| {
            let x = fraction(3, 1) * &t[a];
            let left = fraction(self.bands[a][0] as i64, 1);
            let right = fraction(3 - self.bands[a][1] as i64, 1);
            if x < left {
                u[a] = x;
                Q::zero()
            } else if x > right {
                u[a] = fraction(3, 1) - x;
                Q::one()
            } else {
                (x - &left) / (right - left)
            }
        });
        let mut h: H = from_fn(|_| Q::zero());
        for i in 0..4 {
            let w = |a: usize| {
                if i & (1 << a) == 0 {
                    Q::one() - &l[a]
                } else {
                    l[a].clone()
                }
            };
            let k = w(0) * w(1);
            if k.is_zero() {
                continue;
            }
            for (p, q) in h.iter_mut().zip(self.ends[i].value(u.clone())) {
                *p += &k * q;
            }
        }
        h
    }

    fn register(&self, p: &mut Profiles) -> Result<()> {
        for (i, &v) in self.q.iter().enumerate() {
            let x: [Q; 2] = from_fn(|a| fraction(((i >> a) & 1) as i64, 1));
            p.vertices[v] = support::xyz(&self.value(x.clone()));
            for a in 0..2 {
                if !self.bands[a][(i >> a) & 1] {
                    continue;
                }
                let k = key([v, self.q[i ^ (1 << a)]]);
                let samples = (0..=DEGREE)
                    .map(|j| {
                        let mut t = x.clone();
                        t[a] = mix(
                            &x[a],
                            &(Q::one() - &x[a]),
                            &fraction(j as i64, 3 * DEGREE as i64),
                        );
                        self.value(t)
                    })
                    .collect::<Vec<_>>();
                let line = spline_tensor::interpolate_line(&samples)?;
                if p.arcs
                    .insert((k, v), line.clone())
                    .is_some_and(|prev| prev != line)
                {
                    return Err("unequal spherical seam");
                }
            }
        }
        Ok(())
    }
}

pub(super) fn prepare(
    s: &Stock,
    p: &Plan,
    ancestry: &Map<Edge, Edge>,
    specs: &Map<Edge, (Q, Finish)>,
    out: &mut Profiles,
) -> Result<Set<Edge>> {
    let mut frames = Map::new();
    let mut order: Vec<Point3> = vec![];
    let mut active = Set::new();
    for (&v, joint) in &p.joints {
        if *joint != Joint::Corner {
            continue;
        }
        let rails: Vec<_> = p.sites.keys().filter(|e| e.contains(&v)).copied().collect();
        let e = rails[0];
        let (r, kind) = &specs[&ancestry[&e]];
        if *kind != Finish::Round || rails.iter().any(|k| s.view.turns[k] != s.view.turns[&e]) {
            return Err("corner needs three equal rounds of one turn");
        }
        let mut normals = vec![];
        for f in &s.topology.at[&v] {
            if s.tube(f).is_some() {
                return Err("curved support at a triple corner");
            }
            let n = &s.normals[f];
            if !dot(n, n).is_one() {
                return Err("non-unit support at a triple corner");
            }
            if !normals.contains(&s.normals[f]) {
                normals.push(s.normals[f].clone());
            }
        }
        if normals.len() != 3 || s.topology.at[&v].len() != 3 {
            return Err("corner needs three support quads");
        }
        if order.is_empty() {
            order = normals.clone();
        }
        let mut axes = vec![];
        for a in &order {
            let n = normals
                .iter()
                .find(|b| dot(a, b).abs() == Q::one())
                .ok_or("incompatible corner frames")?;
            if axes.iter().any(|w| !dot(n, w).is_zero()) {
                return Err("nonorthogonal cap");
            }
            axes.push(mul(
                n,
                &if s.view.turns[&e] == Turn::Convex {
                    r.clone()
                } else {
                    -r
                },
            ));
        }
        frames.insert(v, from_fn(|i| axes[i].clone()));
        active.extend(rails);
    }
    let faces: Set<Face> = frames
        .keys()
        .flat_map(|v| s.topology.at[v].iter().copied())
        .collect();
    for f in faces {
        let [a, b, c, d] = s.topology.cycle[&f];
        let rails: Vec<_> = rim([a, b, c, d])
            .into_iter()
            .filter(|e| p.sites.contains_key(e))
            .collect();
        if rails.iter().any(|e| !active.contains(e)) {
            return Err("unresolved neighbouring spherical corner");
        }
        let chart = Chart::new(s, p, [a, b, d, c], &frames)?;
        chart.register(out)?;
        out.strips.insert(f, rails);
        out.charts.insert(f, chart);
    }
    Ok(active)
}

/// Replace the bilinear extension on the designated face and lift its
/// residual into the parent. The residual must vanish on all four rims.
pub(super) fn extend(
    c: Cell,
    axes: &[Axis; 3],
    p: &Profiles,
    shape: [usize; 3],
    net: &mut [H],
) -> Result<()> {
    for q in cycles(&c) {
        let Some(chart) = p.charts.get(&key(q)) else {
            continue;
        };
        let indices = chart.q.map(|v| c.iter().position(|&i| i == v).unwrap());
        let start = indices[0];
        let [a, b] = [1, 2].map(|i| (start ^ indices[i]).trailing_zeros() as usize);
        let d = 3 - a - b;
        let upper = |j: usize| start & (1usize << j) != 0;
        let knots = |j: usize| {
            axes[j]
                .breaks
                .iter()
                .map(|&i| fraction(i as i64, 3))
                .collect::<Vec<_>>()
        };
        let grid = [knots(a), knots(b), vec![Q::zero(), Q::one()]];
        let (sh, face) = spline_tensor::interpolate_pieces(
            [axes[a].degree, axes[b].degree, 1],
            &grid,
            |[x, y, _]| {
                let pos = |j, u: Q| if upper(j) { Q::one() - u } else { u };
                Ok(chart.value([pos(a, x), pos(b, y)]))
            },
        )?;
        for i in 0..shape[a] {
            for j in 0..shape[b] {
                let mut at = [0; 3];
                at[a] = i;
                at[b] = j;
                at[d] = if upper(d) { shape[d] - 1 } else { 0 };
                let h = &net[spline_tensor::index(shape, at)];
                let target = &face[spline_tensor::index(sh, [i, j, 0])];
                let delta: H = from_fn(|k| &target[k] - &h[k]);
                if delta.iter().all(Zero::is_zero) {
                    continue;
                }
                if i == 0 || j == 0 || i + 1 == shape[a] || j + 1 == shape[b] {
                    return Err("spherical trace discrepancy");
                }
                for (n, t) in axes[d].sites.iter().enumerate() {
                    let w = if upper(d) { t.clone() } else { Q::one() - t };
                    at[d] = n;
                    for (x, y) in net[spline_tensor::index(shape, at)].iter_mut().zip(&delta) {
                        *x += &w * y;
                    }
                }
            }
        }
    }
    Ok(())
}
