mod gram;
use super::*;
use gram::Gram;
type Matrix = [Vector; 3];
pub(super) type Basis = [[f64; 2]; MAX_DEGREE + 1];
type Point = [f64; 4];
type Rule = Vec<(Basis, f64)>;

pub(super) struct Span {
    pub ids: Vec<usize>,
    pub degrees: [usize; 3],
    pub origin: Vector,
    pub points: Vec<Point>,
    pub start: [usize; 3],
}
impl Span {
    pub(super) fn new(
        shape: [usize; 3],
        degrees: [usize; 3],
        start: [usize; 3],
        net: &[Point],
    ) -> Self {
        let ids: Vec<_> = coordinates(degrees.map(|d| d + 1))
            .map(|d| index(shape, std::array::from_fn(|i| start[i] + d[i])))
            .collect();
        let origin = std::array::from_fn(|i| net[ids[0]][i]);
        let points = ids
            .iter()
            .map(|&id| {
                let mut p = net[id];
                for i in 0..3 {
                    p[i] -= origin[i]
                }
                p
            })
            .collect();
        Self {
            degrees,
            ids,
            origin,
            points,
            start,
        }
    }
    pub(super) fn sample(&self, uv: [Basis; 3]) -> Result<Sample> {
        let mut s = self.map(uv)?;
        let (det, cof) = (s.det, s.cof);
        if det <= 0. {
            return Err("nonpositive numerical Jacobian".into());
        }
        for g in &mut s.grad {
            *g = std::array::from_fn(|i| {
                (g[0] * cof[0][i] + g[1] * cof[1][i] + g[2] * cof[2][i]) / det
            })
        }
        Ok(s)
    }
    // Position and oriented area witnesses do not need an inverse Jacobian.
    pub(super) fn map(&self, uv: [Basis; 3]) -> Result<Sample> {
        let mut values = vec![0.; self.ids.len()];
        let mut grad = vec![[0.; 3]; self.ids.len()];
        let mut total = 0.;
        let mut dx = [0.; 3];
        let mut x = [0.; 3];
        for (i, p) in self.points.iter().enumerate() {
            let [_, b, c] = self.degrees.map(|p| p + 1);
            let [u, v, w] = [uv[0][i / (b * c)], uv[1][i / c % b], uv[2][i % c]];
            values[i] = u[0] * v[0] * w[0] * p[3];
            grad[i] = [
                u[1] * v[0] * w[0] * p[3],
                u[0] * v[1] * w[0] * p[3],
                u[0] * v[0] * w[1] * p[3],
            ];
            total += values[i];
            for k in 0..3 {
                dx[k] += grad[i][k];
                x[k] += values[i] * p[k];
            }
        }
        let mut jac = [[0.; 3]; 3];
        for i in 0..self.ids.len() {
            values[i] /= total;
            for k in 0..3 {
                grad[i][k] = (grad[i][k] - values[i] * dx[k]) / total;
                for l in 0..3 {
                    jac[k][l] += grad[i][k] * self.points[i][l]
                }
            }
        }
        let cof: Matrix = std::array::from_fn(|i| cross(jac[(i + 1) % 3], jac[(i + 2) % 3]));
        let det = dot(jac[0], cof[0]);
        if !det.is_finite() || !(total > 0.) {
            return Err("invalid rational map".into());
        }
        Ok(Sample {
            values,
            grad,
            jac,
            cof,
            det,
            x: std::array::from_fn(|i| self.origin[i] + x[i] / total),
        })
    }
}
pub(super) struct Sample {
    pub values: Vec<f64>,
    pub grad: Vec<Vector>,
    pub jac: Matrix,
    pub cof: Matrix,
    pub det: f64,
    pub x: Vector,
}

pub(super) fn basis(k: &[f64], p: usize, start: usize, t: f64) -> Basis {
    // Only the p+1 active functions and their 2p+2 supporting knots.
    // The full-vector recursion is identical after shifting by start.
    let mut work = [[0.; 2]; 2 * MAX_DEGREE + 1];
    cubic::fill_span(&mut work[..=2 * p], p, 0, t, |j| k[start + j]);
    let mut values = [[0.; 2]; MAX_DEGREE + 1];
    values[..=p].copy_from_slice(&work[..=p]);
    values
}
fn rule(
    k: &[f64],
    p: usize,
    i: usize,
    quad: &[(f64, f64)],
    face: Option<(&BoundaryRegion, usize)>,
) -> Rule {
    let (mut l, mut r) = (k[i + p], k[i + p + 1]);
    if let Some((f, a)) = face {
        if f.axis == a {
            if (f.upper && r == 1.) || (!f.upper && l == 0.) {
                return vec![(basis(k, p, i, if f.upper { r } else { l }), 1.)];
            }
            return vec![];
        }
        let j = usize::from(tangent_axes(f.axis)[1] == a);
        let [lo, hi] = f.domain[j].map(|s| real(&q(s)));
        l = l.max(lo);
        r = r.min(hi);
    }
    if r <= l {
        return vec![];
    }
    quad.iter()
        .map(|&(t, w)| (basis(k, p, i, l + t * (r - l)), w * (r - l)))
        .collect()
}

pub(super) fn integrate(
    span: &Span,
    grid: &[Vec<f64>; 3],
    quad: &[(f64, f64)],
    face: Option<&BoundaryRegion>,
    mut visit: impl FnMut(Sample, f64),
) -> Result<()> {
    let [u, v, w] = std::array::from_fn(|i| {
        rule(
            &grid[i],
            span.degrees[i],
            span.start[i],
            quad,
            face.map(|f| (f, i)),
        )
    });
    for &(a, r) in &u {
        for &(b, s) in &v {
            for &(c, t) in &w {
                let weight = r * s * t;
                let uv = [a, b, c];
                let sample = if weight == 0. {
                    span.map(uv)?
                } else {
                    span.sample(uv)?
                };
                visit(sample, weight);
            }
        }
    }
    Ok(())
}

// A refined span touches a zero only on its certified one-sided domain.
fn apex(
    degrees: [usize; 3],
    start: [usize; 3],
    grid: &[Vec<Q>; 3],
    v: &SimpleVertex,
) -> Option<[bool; 3]> {
    let mut upper = [false; 3];
    for a in 0..3 {
        upper[a] = v.point[a] == v.domain[a][1];
        if grid[a][start[a] + degrees[a] + usize::from(upper[a])] != q(v.point[a]) {
            return None;
        }
    }
    Some(upper)
}

// Duffy map on three pyramids. The simple zero makes the stiffness
// density O(1/r), which becomes O(r) after multiplication by r^2.
fn bulk(
    span: &Span,
    grid: &[Vec<f64>; 3],
    quad: &[(f64, f64)],
    corner: Option<[bool; 3]>,
    mut visit: impl FnMut(Sample, f64),
) -> Result<()> {
    let Some(upper) = corner else {
        return integrate(span, grid, quad, None, visit);
    };
    let width: Vector = std::array::from_fn(|i| {
        grid[i][span.start[i] + span.degrees[i] + 1] - grid[i][span.start[i] + span.degrees[i]]
    });
    let jac = width.iter().product::<f64>();
    for axis in 0..3 {
        for &(r, a) in quad {
            for &(s, b) in quad {
                for &(t, c) in quad {
                    let uv = std::array::from_fn(|i| {
                        let d = [r, r * s, r * t][(i + 3 - axis) % 3];
                        let j = span.start[i] + span.degrees[i];
                        let x = if upper[i] {
                            grid[i][j + 1] - d * width[i]
                        } else {
                            grid[i][j] + d * width[i]
                        };
                        basis(&grid[i], span.degrees[i], span.start[i], x)
                    });
                    visit(span.sample(uv)?, a * b * c * jac * r * r);
                }
            }
        }
    }
    Ok(())
}

// Integrate in the native span first. Apply the sparse trace change of basis
// only once per stiffness block. Store one triangle in the existing solver.
fn stiffness(
    sys: &mut System,
    span: &Span,
    grid: &[Vec<f64>; 3],
    quad: &[(f64, f64)],
    rows: &[Map],
    corner: Option<[bool; 3]>,
    body_force: Vector,
) -> Result<()> {
    let [mu, lambda] = sys.lame;
    let count = span.ids.len();
    let mut m = Gram::new(count);
    let mut volume = vec![0.; count];
    bulk(span, grid, quad, corner, |s, w| {
        let dv = w * s.det;
        sys.volume += dv;
        if body_force != [0.; 3] {
            for (v, b) in volume.iter_mut().zip(s.values) {
                *v += dv * b;
            }
        }
        m.extend(&s.grad, dv);
    })?;
    let m = m.finish();
    for (i, &u) in span.ids.iter().enumerate() {
        if body_force != [0.; 3] {
            loads::scatter(sys, &rows[u], body_force.map(|b| b * volume[i]));
        }
        for (j, &v) in span.ids.iter().enumerate() {
            let tensor = |a: usize, b: usize| {
                let (r, c) = (3 * i + a, 3 * j + b);
                m[(r.max(c), r.min(c))]
            };
            let lap = mu * (tensor(0, 0) + tensor(1, 1) + tensor(2, 2));
            for &(a, x) in &rows[u] {
                for &(b, y) in &rows[v] {
                    if a < b {
                        continue;
                    }
                    let block = std::array::from_fn(|r| {
                        std::array::from_fn(|c| {
                            x[r] * y[c]
                                * (lambda * tensor(r, c)
                                    + mu * tensor(c, r)
                                    + if r == c { lap } else { 0. })
                        })
                    });
                    if sys.entries.len() >= MAX_TRIPLETS {
                        sys.compact()?
                    }
                    sys.entries.push(Triplet::new(
                        (3 * a).try_into()?,
                        (3 * b).try_into()?,
                        block,
                    ));
                }
            }
        }
    }
    Ok(())
}

fn recover(s: &Space, rows: &[Map], displacement: &[f64]) -> Vec<Vec<Vector>> {
    s.patches
        .iter()
        .map(|a| {
            rows[a.offset..a.offset + a.controls.len()]
                .iter()
                .map(|r| {
                    std::array::from_fn(|j| {
                        r.iter().map(|&(i, w)| w[j] * displacement[3 * i + j]).sum()
                    })
                })
                .collect()
        })
        .collect()
}

pub(super) fn run(
    body: &WideNurbsBody,
    p: &Study,
    s: &Space,
    transform: &Transform,
    corners: &[SimpleVertex],
    boundary: BoundaryMap,
    orders: Vec<usize>,
) -> Result<(Field, BTreeMap<usize, loads::Surface>)> {
    let mu = p.young / (2. * (1. + p.poisson));
    let lame = [mu, 2. * mu * p.poisson / (1. - 2. * p.poisson)];
    let mut sys = System::new(lame);
    let rows = &transform.rows;
    sys.rhs.resize(3 * transform.slots, 0.);
    sys.fixed.clone_from(&transform.fixed);
    let mut surfaces: BTreeMap<_, loads::Surface> = p
        .loads
        .iter()
        .flat_map(|(set, _)| set.iter().map(|&i| (i, Default::default())))
        .collect();
    let mut pending = BTreeMap::<_, Vec<_>>::new();
    for &region in surfaces.keys() {
        let t = &boundary.traces[&region];
        for &start in &t.spans {
            pending.entry((t.parent, start)).or_default().push(region);
        }
    }
    let mut spans = 0;
    let mut knots = vec![];
    let mut geometry = vec![];
    for (parent, (v, a)) in body.parents.iter().zip(&s.patches).enumerate() {
        let quad = gauss(orders[parent])?;
        let (net, k) = a.numeric();
        for i in 0..3 {
            if a.knots[i]
                .windows(2)
                .zip(k[i].windows(2))
                .any(|(s, t)| s[0] < s[1] && t[0] >= t[1])
            {
                return Err("unresolved analysis knot".into());
            }
        }
        let maps = &rows[a.offset..a.offset + net.len()];
        for ijk in coordinates(std::array::from_fn(|i| a.shape[i] - a.degrees[i])) {
            if (0..3).any(|i| k[i][ijk[i] + a.degrees[i]] == k[i][ijk[i] + a.degrees[i] + 1]) {
                continue;
            }
            let span = Span::new(a.shape, a.degrees, ijk, &net);
            let corner = corners
                .iter()
                .filter(|z| z.parent == v.id)
                .find_map(|z| apex(a.degrees, ijk, &a.knots, z));
            stiffness(&mut sys, &span, &k, &quad, maps, corner, p.body_force)?;
            if let Some(regions) = pending.remove(&(parent, ijk)) {
                for i in regions {
                    let face = &boundary.traces[&i].region;
                    let surface = surfaces.get_mut(&i).ok_or("missing loaded region")?;
                    integrate(&span, &k, &quad, Some(face), |sample, w| {
                        surface.add(face.axis, face.upper, w, sample, a.offset, &span.ids)
                    })?;
                }
            }
            spans += 1;
        }
        knots.push(k);
        geometry.push(net);
    }
    if !pending.is_empty() {
        return Err("loaded knot span was not visited".into());
    }
    sys.load = dot(p.body_force, p.body_force).sqrt() * sys.volume;
    let resultants = loads::apply(&mut sys, p, &surfaces, rows, &geometry)?;
    let mut reactions = vec![[0.; 3]; p.fixed.len()];
    let sol = sys.solve_reactions(Audit::default(), Traces::default(), &mut reactions)?;
    Ok((
        Field {
            skin: extrema::windows(body, s),
            boundary,
            quadrature_orders: orders,
            degrees: s.patches.iter().map(|a| a.degrees).collect(),
            parents: s.patches.len(),
            singular_vertices: corners
                .iter()
                .map(|z| (s.ids[&z.parent], z.point.map(|t| real(&q(t)))))
                .collect(),
            spans,
            redundant_edges: false,
            free: 3 * transform.slots - transform.fixed.len(),
            reactions,
            resultants,
            volume: sol.volume,
            energy: sol.work / 2.,
            applied: sol.applied,
            reaction: sol.total_reaction,
            residual: sol.residual,
            coefficients: recover(s, rows, &sol.displacement),
            knots,
            geometry,
            lame,
        },
        surfaces,
    ))
}

impl Patch {
    pub(super) fn numeric(&self) -> (Vec<Point>, [Vec<f64>; 3]) {
        let net: Vec<_> = self
            .controls
            .iter()
            .map(|h| {
                [
                    real(&(&h[0] / &h[3])),
                    real(&(&h[1] / &h[3])),
                    real(&(&h[2] / &h[3])),
                    real(&h[3]),
                ]
            })
            .collect();
        let k: [Vec<f64>; 3] = std::array::from_fn(|i| self.knots[i].iter().map(real).collect());
        (net, k)
    }
}

#[test]
fn active_basis_matches_the_full_recursion_on_repeated_knots() {
    for p in 1..=MAX_DEGREE {
        for repeat in 1..=p {
            let k: Vec<_> = [(0., p + 1), (0.25, repeat), (0.4, 1), (0.9, p), (1., p + 1)]
                .into_iter()
                .flat_map(|(x, n)| std::iter::repeat_n(x, n))
                .collect();
            for j in p..k.len() - p - 1 {
                if k[j] == k[j + 1] {
                    continue;
                }
                let s = j - p;
                for u in [k[j], (k[j] + k[j + 1]) / 2., k[j + 1]] {
                    let b = cubic::basis_on_span(p, k.len() - 1, s, u, |i| k[i]);
                    let active = basis(&k, p, s, u);
                    assert_eq!(active[..=p], b[s..=s + p]);
                    assert!(active[p + 1..].iter().all(|v| *v == [0.; 2]));
                }
            }
        }
    }
}
