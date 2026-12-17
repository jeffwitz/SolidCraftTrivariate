//! Optional smooth geometric controls over a fixed mixed U-spline.
//! The cubic extraction and its parametric crease labels are unchanged.
use super::*;
use crate::bezier::path::{point, surface, D, V};
use num_traits::ToPrimitive;
use std::array::from_fn;

type X = [f64; 3];
const BAD: &str = "mixed_jet_arithmetic";
const INVALID: &str = "mixed_jet_topology";
const O: D = D::ONE;
const Z: D = D::ZERO;
const CORNER: [usize; 4] = [0, 3, 12, 15];

/// Local quadratic Bernstein controls per topological vertex. Every
/// vertex packet is supported on that vertex's material star alone.
pub struct Space {
    cells: Vec<Chart>,
    bounds: Vec<Bounds>,
    controls: Vec<X>,
}
struct Chart {
    kind: Kind,
    net: Vec<[f64; 4]>,
    origin: X,
    walls: Vec<Wall>,
    vertices: Vec<usize>,
}
struct Wall {
    axis: usize,
    high: bool,
    indices: [usize; 16],
    corners: [usize; 4],
}
#[derive(Clone, Copy)]
struct Bounds {
    min: X,
    span: X,
}

/// Position, velocity and acceleration along a specified parameter path.
#[derive(Clone, Copy, Debug)]
pub struct Path {
    pub at: X,
    pub first: X,
    pub second: X,
}
/// Index and zero through second derivatives of a scalar shape function.
pub type Entry = (usize, [f64; 3]);
pub struct Sample {
    pub reference: Path,
    pub row: Vec<Entry>,
}

fn finite(v: f64) -> Result<f64> {
    v.is_finite().then_some(v).ok_or(BAD)
}
fn project(x: &H) -> Result<X> {
    let f = |i: usize| finite((&x[i] / &x[3]).to_f64().ok_or(BAD)?);
    Ok([f(0)?, f(1)?, f(2)?])
}
fn wall(e: &Element, axis: usize, high: bool) -> Result<[usize; 16]> {
    e.face(axis, high)?
        .into_iter()
        .map(|j| j - e.first)
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| INVALID)
}
fn corners(e: &Element) -> &'static [usize] {
    if e.kind == Kind::Hex {
        &CORNERS
    } else {
        &[0, 3, 24, 27, 36, 39]
    }
}
fn sides(kind: Kind) -> impl Iterator<Item = (usize, bool)> {
    (0..3)
        .flat_map(|axis| [false, true].map(|high| (axis, high)))
        .filter(move |&(axis, high)| match kind {
            Kind::Hex => true,
            Kind::Prism { right } => axis == 1 || (axis == 0 && high != right),
        })
}

// Recheck trace identity in Q. The orientation comes from incidence,
// including the two different prism tip conventions, never point proximity.
fn vertices(s: &Spline, nets: &[Vec<H>]) -> Result<Vec<usize>> {
    let mut ids: Vec<_> = (0..s.rows.len()).collect();
    let mut occupied = BTreeSet::new();
    for f in &s.faces {
        let [l, r] = f.pair;
        if f.axis >= 3 || l == r || l >= nets.len() || r >= nets.len() {
            return Err(INVALID);
        }
        let [a, b] = [l, r].map(|i| &s.elements[i]);
        if !occupied.insert((l, f.axis, true)) || !occupied.insert((r, f.axis, false)) {
            return Err(INVALID);
        }
        let p = wall(a, f.axis, true)?;
        let q = wall(b, f.axis, false)?;
        if (0..16).any(|k| nets[l][p[k]] != nets[r][q[k]]) {
            return Err("mixed_jet_trace");
        }
        for k in CORNER {
            let i = root(&mut ids, a.first + p[k]);
            let j = root(&mut ids, b.first + q[k]);
            ids[j] = i;
        }
    }
    for k in 0..ids.len() {
        ids[k] = root(&mut ids, k)
    }
    Ok(ids)
}
fn chart(e: &Element, net: &[H], vertices: Vec<usize>) -> Result<Chart> {
    let origin = project(&net[0])?;
    let mut points = vec![];
    for h in net {
        let w = finite(h[3].to_f64().ok_or(BAD)?)?;
        if w <= 0. {
            return Err(BAD);
        }
        let x = project(h)?;
        points.push([
            (x[0] - origin[0]) * w,
            (x[1] - origin[1]) * w,
            (x[2] - origin[2]) * w,
            w,
        ]);
    }
    let mut walls = vec![];
    for (axis, high) in sides(e.kind) {
        let indices = wall(e, axis, high)?;
        let corners = CORNER.map(|i| corners(e).iter().position(|&k| k == indices[i]).unwrap());
        walls.push(Wall {
            axis,
            high,
            indices,
            corners,
        });
    }
    Ok(Chart {
        kind: e.kind,
        origin,
        net: points,
        vertices,
        walls,
    })
}

impl Space {
    /// Input must be the output of the certified sweep or sector constructors.
    /// No adjacency is reconstructed from spatial proximity.
    pub fn new(s: &Spline) -> Result<Self> {
        let mut next = 0;
        for e in &s.elements {
            if e.first != next {
                return Err(INVALID);
            }
            next += e.len();
        }
        if next == 0
            || next != s.rows.len()
            || s.rows.iter().any(|r| {
                r.is_empty()
                    || r.iter()
                        .any(|(i, w)| *i >= s.controls.len() || w <= &Q::zero())
                    || r.iter().map(|v| &v.1).sum::<Q>() != Q::one()
            })
            || s.controls.iter().any(|h| h[3] <= Q::zero())
        {
            return Err(INVALID);
        }
        let nets: Vec<_> = s.elements.iter().map(|e| s.bernstein(e)).collect();
        let ids = vertices(s, &nets)?;
        let mut names = BTreeMap::new();
        let mut cells = vec![];
        let mut hulls: Vec<(X, X)> = vec![];
        for (e, net) in s.elements.iter().zip(nets) {
            let mut verts = vec![];
            for &k in corners(e) {
                let j = *names.entry(ids[e.first + k]).or_insert_with(|| {
                    hulls.push(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]));
                    hulls.len() - 1
                });
                if verts.contains(&j) {
                    return Err(INVALID);
                }
                verts.push(j);
            }
            let c = chart(e, &net, verts)?;
            for p in &net {
                let x = project(p)?;
                for &j in &c.vertices {
                    let (lo, hi) = &mut hulls[j];
                    for d in 0..3 {
                        lo[d] = lo[d].min(x[d]);
                        hi[d] = hi[d].max(x[d]);
                    }
                }
            }
            cells.push(c)
        }
        let mut controls = vec![];
        let mut bounds = vec![];
        for (min, max) in hulls {
            let span: X = from_fn(|k| 3. * (max[k] - min[k]));
            if span.iter().any(|&v| !v.is_finite() || v <= 0.) {
                return Err(BAD);
            }
            for i in 0..4 {
                for j in i..4 {
                    controls.push(from_fn(|k| {
                        min[k] + span[k] * (f64::from(i == k) + f64::from(j == k)) / 2.
                    }));
                }
            }
            bounds.push(Bounds { min, span });
        }
        if controls.iter().flatten().any(|v| !v.is_finite()) {
            return Err(BAD);
        }
        Ok(Self {
            cells,
            bounds,
            controls,
        })
    }

    pub fn controls(&self) -> &[X] {
        &self.controls
    }

    /// Coordinates for a prism are (s,r,z), 0 <= r <= s <= 1.
    /// This evaluates derivatives of the actual functions along the path.
    pub fn sample(&self, index: usize, path: Path) -> Result<Sample> {
        let c = self.cells.get(index).ok_or(INVALID)?;
        let q: V = from_fn(|i| D(path.at[i], path.first[i], path.second[i]));
        if q.iter().any(|v| !v.finite() || !(0.0..=1.0).contains(&v.0))
            || (c.net.len() == 40 && q[1].0 > q[0].0)
        {
            return Err("mixed_jet_domain");
        }
        let x = point(&c.net, q);
        let weights = c.blend(q, x)?;
        let mut row = vec![];
        for (local, &id) in c.vertices.iter().enumerate() {
            let b = self.bounds[id];
            let mut l = [Z; 4];
            for k in 0..3 {
                l[k] = (x[k] + D::from(c.origin[k] - b.min[k])) / D::from(b.span[k]);
            }
            l[3] = O - l[0] - l[1] - l[2];
            let mut index = id * 10;
            for i in 0..4 {
                for j in i..4 {
                    let w = weights[local] * l[i] * l[j] * D::from(if i == j { 1. } else { 2. });
                    if !w.finite() {
                        return Err(BAD);
                    }
                    row.push((index, [w.0, w.1, w.2]));
                    index += 1;
                }
            }
        }
        let reference = Path {
            at: from_fn(|i| x[i].0 + c.origin[i]),
            first: x.map(|v| v.1),
            second: x.map(|v| v.2),
        };
        Ok(Sample { reference, row })
    }
}

fn dot(a: V, b: V) -> D {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sub(a: V, b: V) -> V {
    from_fn(|i| a[i] - b[i])
}
fn cross(a: V, b: V) -> V {
    from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        a[j] * b[k] - a[k] * b[j]
    })
}

// Expand the stationarity condition T^T(x-F)=0 through order two.
// The quadratic term includes the variation of the tangent plane.
// Only the actual face (never its extrapolation) is evaluated.
fn prolong(net: &[[f64; 4]], indices: &[usize; 16], x: V, uv: [D; 2], d: D) -> Result<[D; 2]> {
    let (a, [s, t], h) = surface(net, indices, uv);
    let mut r = sub(x, a);
    // At an incident side the two expansions have identical constants.
    // Avoid cancellation of their floating-point evaluations.
    if d.0 == 0. {
        for c in &mut r {
            c.0 = 0.;
        }
    }
    let n = cross(s, t);
    let det = dot(n, n);
    if det.0 <= 0. || !det.finite() {
        return Err("mixed_jet_face_rank");
    }
    let project = |v: V| [dot(cross(t, n), v) / det, dot(cross(n, s), v) / det];
    let b = project(r);
    let normal = n.map(|v| v * dot(n, r) / det);
    let dh: [V; 2] = h.map(|[u, v]| from_fn(|k| u[k] * b[0] + v[k] * b[1]));
    let bent = project(from_fn(|k| dh[0][k] * b[0] + dh[1][k] * b[1]));
    let [p, q] = dh.map(|v| dot(v, normal));
    let st = dot(s, t);
    let tilt = [
        (dot(t, t) * p - st * q) / det,
        (dot(s, s) * q - st * p) / det,
    ];
    let step: [D; 2] = from_fn(|k| b[k] + tilt[k] - D::from(0.5) * bent[k]);
    // Bounded rational extension. The change is O(d³) on regular
    // faces and the offset is at most sqrt(d) near contact.
    let scale = if d.0 == 0. {
        O
    } else {
        O / (O + ((step[0].sq() + step[1].sq()) / d).sq())
    };
    Ok(from_fn(|k| uv[k] + scale * step[k]))
}

// Normalized inverse weights. At a zero distance only the incident
// stratum contributes through second order. Incident extensions have
// the same two-jet there, so their relative weight is immaterial.
fn normalize(weights: &mut [D]) -> Result<()> {
    let zeros = weights.iter().filter(|v| v.0 == 0.).count();
    if zeros > 0 {
        for v in weights {
            *v = if v.0 == 0. {
                D::from(1. / zeros as f64)
            } else {
                Z
            }
        }
    } else {
        let min = weights.iter().map(|d| d.0).fold(f64::INFINITY, f64::min);
        let mut sum = Z;
        for v in weights.iter_mut() {
            *v = D::from(min) / *v;
            sum = sum + *v;
        }
        for v in weights {
            *v = *v / sum;
            if !v.finite() {
                return Err(BAD);
            }
        }
    }
    Ok(())
}

impl Chart {
    fn parameters(&self, f: &Wall, [s, r, z]: V) -> (D, [D; 2]) {
        match self.kind {
            Kind::Hex => {
                let d = [s, r, z][f.axis];
                let t = [[r, z], [s, z], [s, r]][f.axis];
                (if f.high { O - d } else { d }, t)
            }
            Kind::Prism { right } if f.axis == 0 => (O - s, [if right { O - r } else { r }, z]),
            Kind::Prism { right } => (
                if f.high != right { s - r } else { r },
                [if right { O - s } else { s }, z],
            ),
        }
    }
    fn blend(&self, q: V, x: V) -> Result<[D; 8]> {
        let mut weights = [Z; 8];
        let mut wall_d = [Z; 6];
        for (f, d) in self.walls.iter().zip(&mut wall_d) {
            *d = self.parameters(f, q).0.sq().sq()
        }
        normalize(&mut wall_d[..self.walls.len()])?;
        for (f, w) in self.walls.iter().zip(wall_d) {
            if w.0 == 0. {
                continue;
            }
            let (d, uv) = self.parameters(f, q);
            // On an edge the limiting two-jet is the physical endpoint
            // blend. A contact can make an incident face singular here.
            let [u, v] = if d.0 == 0. && uv.iter().any(|a| a.0 == 0. || a.0 == 1.) {
                uv
            } else {
                prolong(&self.net, &f.indices, x, uv, d)?
            };
            let mut distances = [u, O - u, v, O - v].map(|a| a.sq().sq() + d.sq().sq());
            normalize(&mut distances)?;
            for ([i, j], b) in [[0, 1], [2, 3], [0, 2], [1, 3]].into_iter().zip(distances) {
                if b.0 == 0. {
                    continue;
                }
                let mut ends = [i, j].map(|k| {
                    let p = self.net[f.indices[CORNER[k]]];
                    let delta = sub(x, from_fn(|l| D::from(p[l] / p[3])));
                    dot(delta, delta).sq()
                });
                normalize(&mut ends)?;
                for (id, m) in [i, j].map(|k| f.corners[k]).into_iter().zip(ends) {
                    weights[id] = weights[id] + w * b * m;
                }
            }
        }
        Ok(weights)
    }
}
