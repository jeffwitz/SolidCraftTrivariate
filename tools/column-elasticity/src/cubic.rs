//! Open, optionally graded cubic splines. A span owns its interior coefficients.
//! A trace piece owns one oriented spline, regardless of either interior grid.
use super::*;
use element::{physical, rational, shape, Sample};
use shoulder::{Knots, Shoulder};
use traces::{Segment, Traces};

pub(crate) fn knot(grid: Knots, i: usize) -> f64 {
    grid.at(i.saturating_sub(3).min(grid.spans()))
}

#[cfg(test)]
pub fn basis(n: usize, x: f64) -> Vec<[f64; 2]> {
    values(Knots::new(n, [false; 2]), x)
}
pub fn values(grid: Knots, x: f64) -> Vec<[f64; 2]> {
    let n = grid.spans();
    on_span(n, grid.span(x), x, |j| knot(grid, j))
}
pub(super) fn on_span(n: usize, span: usize, x: f64, at: impl Fn(usize) -> f64) -> Vec<[f64; 2]> {
    basis_on_span(3, n + 6, span, x, at)
}

/// Recursion on a chosen nonempty knot interval. Endpoints use that
/// interval's limit even if the native surface has a multiple knot.
pub(super) fn basis_on_span(
    p: usize,
    count: usize,
    span: usize,
    x: f64,
    at: impl Fn(usize) -> f64,
) -> Vec<[f64; 2]> {
    let mut b = vec![[0.; 2]; count];
    fill_span(&mut b, p, span, x, at);
    b.truncate(count - p);
    b
}

/// Run the recurrence in a zeroed slice. An interval needs only its
/// supporting knots when the caller uses local indices.
pub(super) fn fill_span(
    b: &mut [[f64; 2]],
    p: usize,
    span: usize,
    x: f64,
    at: impl Fn(usize) -> f64,
) {
    let count = b.len();
    b[p + span][0] = 1.;
    for d in 1..=p {
        for i in 0..count - d {
            let mut a = [0.; 2];
            for (j, upper) in [(i, false), (i + 1, true)] {
                let l = at(j);
                let r = at(j + d);
                if r > l {
                    let (v, dv) = if upper { (r - x, -1.) } else { (x - l, 1.) };
                    a[0] += v * b[j][0] / (r - l);
                    a[1] += (v * b[j][1] + dv * b[j][0]) / (r - l);
                }
            }
            b[i] = a;
        }
    }
}

// Blossom of the cubic Lagrange polynomials sampled at 0,1/3,2/3,1.
fn lift(grid: Knots) -> Vec<[f64; 4]> {
    let n = grid.spans();
    (0..n + 3)
        .map(|i| {
            let [x, y, z] = [1, 2, 3].map(|j| 3. * knot(grid, i + j));
            std::array::from_fn(|k| {
                let mut row = 0.;
                for a in 0..4 {
                    for b in 0..4 {
                        if a == b || a == k || b == k {
                            continue;
                        }
                        let c = 6 - a - b - k;
                        let l = |v: f64, j: usize| (v - j as f64) / (k as f64 - j as f64);
                        row += l(x, a) * l(y, b) * l(z, c);
                    }
                }
                row / 6.
            })
        })
        .collect()
}
fn combine(data: &[[f64; 3]], weights: &[f64; 4]) -> [f64; 3] {
    std::array::from_fn(|i| data.iter().zip(weights).map(|(r, w)| r[i] * w).sum())
}
fn xy(h: [f64; 3]) -> Result<[f64; 2]> {
    if h[2] <= 0. || !h.iter().all(|v| v.is_finite()) {
        return Err("invalid cubic weights".into());
    }
    Ok([h[0] / h[2], h[1] / h[2]])
}
fn length(at: impl Fn(f64) -> [f64; 3]) -> Result<f64> {
    let mut last = xy(at(0.))?;
    let mut len = 0.;
    for k in 1..=8 {
        let v = xy(at(k as f64 / 8.))?;
        len += (v[0] - last[0]).hypot(v[1] - last[1]);
        last = v;
    }
    Ok(len)
}
fn lag(t: f64) -> [f64; 4] {
    let b = shape(3, t);
    std::array::from_fn(|i| b[i][0])
}

struct Edge {
    grid: Knots,
    range: [f64; 2],
    ids: Vec<usize>,
    w: Vec<f64>,
}

pub struct Registry {
    pub shoulder: Shoulder,
    pub points: Vec<[f64; 2]>,
    nodes: Vec<[f64; 2]>,
    corners: BTreeMap<usize, usize>,
    refined: BTreeSet<usize>,
    chains: BTreeMap<usize, (Vec<usize>, Vec<f64>, Knots)>,
}
impl Registry {
    pub fn new(tr: &Traces, marked: &BTreeSet<usize>) -> Self {
        let mut nodes = vec![[0.; 2]; tr.nodes.len()];
        for (p, &i) in &tr.nodes {
            nodes[i] = p.each_ref().map(real);
        }
        Self {
            shoulder: Shoulder::default(),
            refined: marked
                .iter()
                .flat_map(|i| tr.edges[4 * i..4 * i + 4].iter().flatten().map(|s| s.root))
                .collect(),
            points: vec![],
            nodes,
            corners: BTreeMap::new(),
            chains: BTreeMap::new(),
        }
    }
    fn add(&mut self, v: [f64; 2]) -> usize {
        self.points.push(v);
        self.points.len() - 1
    }
    fn edge(&mut self, s: &Segment, h: f64) -> Result<Edge> {
        if !self.chains.contains_key(&s.root) {
            let mut data = s
                .ids
                .iter()
                .zip(&s.weights)
                .map(|(&id, &w)| {
                    let [x, y] = self.nodes[id];
                    [x * w, y * w, w]
                })
                .collect::<Vec<_>>();
            let mut ends = [s.ids[0], s.ids[3]];
            if s.reverse {
                data.reverse();
                ends.reverse();
            }
            let n = count(length(|x| combine(&data, &lag(x)))?, h)?
                * if self.refined.contains(&s.root) { 2 } else { 1 };
            let g = self.shoulder.trace(s, n);
            let grid = if s.reverse { g.reversed() } else { g };
            let n = grid.spans();
            let mut ids = Vec::new();
            let mut w = Vec::new();
            for (i, row) in lift(grid).iter().enumerate() {
                let v = combine(&data, row);
                let p = xy(v)?;
                let id = if i == 0 || i == n + 2 {
                    let key = ends[usize::from(i > 0)];
                    if let Some(&j) = self.corners.get(&key) {
                        j
                    } else {
                        let j = self.add(p);
                        self.corners.insert(key, j);
                        j
                    }
                } else {
                    self.add(p)
                };
                ids.push(id);
                w.push(v[2]);
            }
            self.chains.insert(s.root, (ids, w, grid));
        }
        let (mut ids, mut w, mut grid) = self.chains[&s.root].clone();
        if s.reverse {
            grid = grid.reversed();
            ids.reverse();
            w.reverse();
        }
        Ok(Edge {
            grid,
            ids,
            w,
            range: s.range,
        })
    }
}

pub struct Patch {
    pub grid: [Knots; 2],
    pub ids: Vec<usize>,
    pub cuts: [Vec<f64>; 2],
    pub n: [usize; 2],
    net: Vec<[f64; 3]>,
    // Interior and corner indices. Side interiors are supplied by shared traces.
    coeff: Vec<Option<(usize, f64)>>,
    edges: Vec<Vec<Edge>>,
}

fn control(data: &[[f64; 3]], a: &[f64; 4], b: &[f64; 4]) -> [f64; 3] {
    let rows: [[f64; 3]; 4] = std::array::from_fn(|i| combine(&data[i * 4..i * 4 + 4], b));
    combine(&rows, a)
}

/// A point inside a cell.
pub fn centre(cell: &Cell) -> Result<[f64; 2]> {
    let data = cell
        .net
        .iter()
        .map(|p| p.each_ref().map(real))
        .collect::<Vec<_>>();
    xy(control(&data, &lag(0.5), &lag(0.5)))
}

impl Patch {
    pub(crate) fn trace_ids(
        &self,
        side: usize,
    ) -> impl Iterator<Item = ([f64; 2], Vec<usize>)> + '_ {
        self.edges[side]
            .iter()
            .map(|e| (e.range, e.ids.iter().map(|&i| self.ids[i]).collect()))
    }

    pub fn new(
        cell: &Cell,
        sides: &[Vec<Segment>],
        h: f64,
        refine: bool,
        reg: &mut Registry,
    ) -> Result<Self> {
        let data = cell
            .net
            .iter()
            .map(|p| p.each_ref().map(real))
            .collect::<Vec<_>>();
        let mut n = [1; 2];
        for (d, v) in n.iter_mut().enumerate() {
            for t in [0., 0.5, 1.] {
                let len = length(|x| {
                    let [a, b] = if d == 0 { [x, t] } else { [t, x] };
                    control(&data, &lag(a), &lag(b))
                })?;
                *v = (*v).max(count(len, h)?);
            }
        }
        if refine {
            n = n.map(|x| 2 * x);
        }
        let grid = reg.shoulder.planar(sides, n);
        let n = grid.map(Knots::spans);
        if (n[0] + 3) * (n[1] + 3) > 2048 {
            return Err("cubic span budget".into());
        }
        let mut cuts = grid.map(|g| (0..=g.spans()).map(|i| g.at(i)).collect::<Vec<_>>());
        let mut edges = Vec::new();
        let mut ids = BTreeSet::new();
        for (s, segments) in sides.iter().enumerate() {
            let mut side = Vec::new();
            for seg in segments {
                let e = reg.edge(seg, h)?;
                let [a, b] = e.range;
                let m = e.ids.len() - 3;
                cuts[1 - s / 2].extend((0..m).map(|i| {
                    a + if e.grid.uniform() {
                        (b - a) * i as f64 / m as f64
                    } else {
                        (b - a) * e.grid.at(i)
                    }
                }));
                ids.extend(e.ids.iter().copied());
                side.push(e)
            }
            edges.push(side);
        }
        for c in &mut cuts {
            c.sort_by(f64::total_cmp);
            c.dedup();
        }
        let mut net = Vec::new();
        let mut coeff = Vec::new();
        let [u, v] = grid.map(lift);
        for (i, a) in u.iter().enumerate() {
            for (j, b) in v.iter().enumerate() {
                let h = control(&data, a, b);
                let p = xy(h)?;
                net.push(h);
                let boundary = [i == 0 || i + 1 == u.len(), j == 0 || j + 1 == v.len()];
                let at = |s: usize, last: bool| {
                    if last {
                        *edges[s].last().unwrap().ids.last().unwrap()
                    } else {
                        edges[s][0].ids[0]
                    }
                };
                let c = match boundary {
                    [false, false] => Some((reg.add(p), 1.)),
                    [true, true] => {
                        let x = at(usize::from(i > 0), j > 0);
                        if x != at(2 + usize::from(j > 0), i > 0) {
                            return Err("cubic corner mismatch".into());
                        }
                        Some((x, -1.))
                    }
                    _ => None,
                };
                if let Some((id, _)) = c {
                    ids.insert(id);
                }
                coeff.push(c)
            }
        }
        let map = ids
            .iter()
            .enumerate()
            .map(|(i, &k)| (k, i))
            .collect::<BTreeMap<_, _>>();
        for (id, _) in coeff.iter_mut().flatten() {
            *id = map[id];
        }
        for e in edges.iter_mut().flatten() {
            for id in &mut e.ids {
                *id = map[id];
            }
        }
        Ok(Self {
            ids: ids.into_iter().collect(),
            cuts,
            grid,
            n,
            net,
            coeff,
            edges,
        })
    }

    /// The box of the positive-weight control net, which holds the chart.
    pub fn bounds(&self) -> [[f64; 2]; 2] {
        [0, 1].map(|d| {
            self.net
                .iter()
                .map(|h| h[d] / h[2])
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
                    [a.min(x), b.max(x)]
                })
        })
    }

    fn place(&self, uv: [f64; 2]) -> ([f64; 2], [[f64; 2]; 2]) {
        let [u, v] = [0, 1].map(|d| values(self.grid[d], uv[d]));
        let mut g = [[0.; 3]; 3];
        for (i, &[a, da]) in u.iter().enumerate() {
            for (j, &[b, db]) in v.iter().enumerate() {
                let net = &self.net[i * v.len() + j];
                for (r, t) in [a * b, da * b, a * db].into_iter().enumerate() {
                    for d in 0..3 {
                        g[r][d] += t * net[d];
                    }
                }
            }
        }
        let w = g[0][2];
        let x = [g[0][0] / w, g[0][1] / w];
        // j[d][r]: derivative of coordinate d along parameter r.
        let j = [0, 1].map(|d| [1, 2].map(|r| (g[r][d] - x[d] * g[r][2]) / w));
        (x, j)
    }

    /// The closest point of the chart to `x`: its distance and parameters.
    pub fn nearest(&self, x: [f64; 2]) -> Option<(f64, [f64; 2])> {
        let gap = |p: [f64; 2]| (p[0] - x[0]).hypot(p[1] - x[1]);
        let mut best: Option<(f64, [f64; 2])> = None;
        for start in [
            [0.5, 0.5],
            [0.15, 0.15],
            [0.85, 0.15],
            [0.15, 0.85],
            [0.85, 0.85],
        ] {
            let mut uv: [f64; 2] = start;
            for _ in 0..25 {
                let (p, j) = self.place(uv);
                let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
                let r = [x[0] - p[0], x[1] - p[1]];
                if !(det.abs() > 0.) {
                    break;
                }
                let step = [
                    (j[1][1] * r[0] - j[0][1] * r[1]) / det,
                    (j[0][0] * r[1] - j[1][0] * r[0]) / det,
                ];
                let next = [0, 1].map(|d| (uv[d] + step[d]).clamp(0., 1.));
                let moved = (next[0] - uv[0]).abs().max((next[1] - uv[1]).abs());
                uv = next;
                if moved < 1e-13 {
                    break;
                }
            }
            let g = gap(self.place(uv).0);
            if g.is_finite() && best.is_none_or(|(b, _)| g < b) {
                best = Some((g, uv));
            }
            if best.is_some_and(|(b, _)| b < 1e-9) {
                break;
            }
        }
        best
    }

    pub fn sample(&self, uv: [f64; 2]) -> Result<Sample> {
        let [u, v] = [0, 1].map(|d| values(self.grid[d], uv[d]));
        let mut f = vec![[0.; 3]; self.ids.len()];
        let mut geom = [[0.; 3]; 3];
        let mut sides = [[0.; 3]; 4];
        for (i, &[a, da]) in u.iter().enumerate() {
            for (j, &[b, db]) in v.iter().enumerate() {
                let k = i * v.len() + j;
                for (r, t) in [a * b, da * b, a * db].into_iter().enumerate() {
                    if t == 0. {
                        continue;
                    }
                    for d in 0..3 {
                        geom[r][d] += t * self.net[k][d];
                    }
                    let w = t * self.net[k][2];
                    if let Some((l, sign)) = self.coeff[k] {
                        f[l][r] += sign * w;
                    }
                    for (s, yes) in [i == 0, i + 1 == u.len(), j == 0, j + 1 == v.len()]
                        .into_iter()
                        .enumerate()
                    {
                        if yes {
                            sides[s][r] += w;
                        }
                    }
                }
            }
        }
        for (s, edge) in self.edges.iter().enumerate() {
            let d = 1 - s / 2;
            let e = edge
                .iter()
                .find(|e| uv[d] >= e.range[0] && (uv[d] < e.range[1] || e.range[1] == 1.))
                .ok_or("cubic trace gap")?;
            let [a, b] = e.range;
            let mut t = values(e.grid, (uv[d] - a) / (b - a));
            rational(&mut t, e.w.iter().copied())?;
            for (&k, [val, der]) in e.ids.iter().zip(t) {
                for r in 0..3 {
                    f[k][r] += sides[s][r] * val;
                }
                f[k][1 + d] += sides[s][0] * der / (b - a);
            }
        }
        let w = geom[0][2];
        let quotient = |a: &mut [f64; 3]| {
            a[0] /= w;
            for i in 1..3 {
                a[i] = (a[i] - a[0] * geom[i][2]) / w;
            }
        };
        for a in &mut f {
            quotient(a);
        }
        let mut g = [[0.; 2]; 3];
        for d in 0..2 {
            let mut r = geom.map(|row| row[d]);
            quotient(&mut r);
            for j in 0..3 {
                g[j][d] = r[j];
            }
        }
        physical(g, f)
    }
}

pub fn axial(
    grid: Knots,
    k: usize,
    audit: &mut integration::Audit,
) -> Result<integration::Axial<4>> {
    let mut ax = integration::Axial::default();
    for (t, w) in solidcraft_trivariate::elasticity::gauss(4)? {
        let n = grid.spans();
        let v = if grid.uniform() {
            (k as f64 + t) / n as f64
        } else {
            grid.at(k) + t * grid.step(k)
        };
        let b = values(grid, v);
        let mut err = [-1., 0., -v, -1., -v * v, -2. * v];
        for i in 0..4 {
            let [x, y, z] = [1, 2, 3].map(|j| knot(grid, k + i + j));
            for (p, c) in [1., (x + y + z) / 3., (x * y + y * z + z * x) / 3.]
                .into_iter()
                .enumerate()
            {
                for r in 0..2 {
                    err[2 * p + r] += c * b[k + i][r];
                }
            }
            ax.load[i] += w * b[k + i][0];
            for j in 0..4 {
                for r in 0..2 {
                    for c in 0..2 {
                        ax.moment[i][j][r][c] += w * b[k + i][r] * b[k + j][c]
                            / (if grid.uniform() {
                                n as f64
                            } else {
                                1. / grid.step(k)
                            })
                            .powi((r + c) as i32);
                    }
                }
            }
        }
        for v in err {
            if !v.is_finite() {
                return Err("invalid cubic height".into());
            }
            audit.affine = audit.affine.max(v.abs());
        }
    }
    Ok(ax)
}
