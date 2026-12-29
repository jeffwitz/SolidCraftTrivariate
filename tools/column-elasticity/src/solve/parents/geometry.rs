//! Host checks and inverse probes on the original parametric spans.
//! Display triangles never contribute to a support or to quadrature.
use super::*;
mod seams;
use integrate::{basis, Span};

#[derive(Default)]
pub struct Face {
    pub area: f64,
    pub vector: Vector,
    pub first: Vector,
    /// Integral of position cross outward unit normal, in mm³.
    pub normal_moment: Vector,
    /// Interior witnesses and oriented differential area on each span.
    pub samples: Vec<(Vector, Vector)>,
}

struct Cell {
    parent: usize,
    span: Span,
    limits: [[f64; 2]; 3],
    bounds: [[f64; 2]; 3],
}

pub struct Geometry {
    pub volume: f64,
    pub faces: Vec<Face>,
    pub boundary: Vec<Vector>,
    cells: Vec<Cell>,
    knots: Vec<[Vec<f64>; 3]>,
}

impl Geometry {
    pub fn new(body: &WideNurbsBody, order: usize) -> Result<Self> {
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        let orders = integration_orders(body, order)?;
        certify_vertex_spans(body)?;
        let mut g = Self {
            volume: 0.,
            faces: body
                .boundary_regions
                .iter()
                .map(|_| Face::default())
                .collect(),
            boundary: vec![],
            cells: vec![],
            knots: vec![],
        };
        for (parent, p) in body.parents.iter().enumerate() {
            let quad = gauss(orders[parent])?;
            let a = grid::patch(p, &Default::default(), 0)?;
            let (net, k) = a.numeric();
            for ijk in coordinates(std::array::from_fn(|i| a.shape[i] - a.degrees[i])) {
                let limits = std::array::from_fn(|i| {
                    [k[i][ijk[i] + a.degrees[i]], k[i][ijk[i] + a.degrees[i] + 1]]
                });
                if limits.iter().any(|w| w[0] >= w[1]) {
                    continue;
                }
                let span = Span::new(a.shape, a.degrees, ijk, &net);
                let bounds = std::array::from_fn(|i| {
                    span.points
                        .iter()
                        .fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], c| {
                            let x = c[i] + span.origin[i];
                            [l.min(x), h.max(x)]
                        })
                });
                integrate::integrate(&span, &k, &quad, None, |s, w| g.volume += s.det * w)?;
                for (id, f) in body
                    .boundary_regions
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.region.parent_id == p.id)
                {
                    let r = &f.region;
                    let sign = if r.upper { 1. } else { -1. };
                    let face = &mut g.faces[id];
                    integrate::integrate(&span, &k, &quad, Some(r), |s, w| {
                        let n = s.cof[r.axis];
                        let area = dot(n, n).sqrt() * w;
                        face.area += area;
                        let moment = cross(s.x, n);
                        for d in 0..3 {
                            face.vector[d] += sign * n[d] * w;
                            face.first[d] += s.x[d] * area;
                            face.normal_moment[d] += moment[d] * sign * w;
                        }
                    })?;
                    integrate::integrate(
                        &span,
                        &k,
                        &[(0.25, 0.), (0.5, 0.), (0.75, 0.)],
                        Some(r),
                        |s, _| {
                            face.samples.push((s.x, s.cof[r.axis].map(|x| sign * x)));
                        },
                    )?;
                    integrate::integrate(
                        &span,
                        &k,
                        &[(0., 0.), (0.5, 0.), (1., 0.)],
                        Some(r),
                        |s, _| g.boundary.push(s.x),
                    )?;
                }
                g.cells.push(Cell {
                    parent,
                    limits,
                    bounds,
                    span,
                });
            }
            g.knots.push(k);
        }
        Ok(g)
    }

    /// Find a preimage on a closed span. Only a physical residual inside
    /// the caller's envelope can pass. Visit every overlapping hull.
    pub fn locate(&self, x: Vector, reach: f64) -> Option<(usize, Vector)> {
        if !(reach.is_finite() && reach >= 0. && x.iter().all(|v| v.is_finite())) {
            return None;
        }
        let mut best = None;
        let mut limit = reach * reach;
        for c in &self.cells {
            if (0..3).any(|i| x[i] < c.bounds[i][0] - reach || x[i] > c.bounds[i][1] + reach) {
                continue;
            }
            let mut u = c.limits.map(|[a, b]| (a + b) * 0.5);
            let mut prev = f64::INFINITY;
            for _ in 0..24 {
                let b = std::array::from_fn(|i| {
                    basis(
                        &self.knots[c.parent][i],
                        c.span.degrees[i],
                        c.span.start[i],
                        u[i],
                    )
                });
                let Ok(s) = c.span.sample(b) else { break };
                let r = std::array::from_fn(|i| x[i] - s.x[i]);
                let d = dot(r, r);
                if d >= prev {
                    break;
                }
                prev = d;
                if d <= limit && (best.is_none() || d < limit) {
                    limit = d;
                    best = Some((c.parent, u));
                    if d == 0. {
                        return best;
                    }
                }
                u = std::array::from_fn(|i| {
                    (u[i] + dot(r, s.cof[i]) / s.det).clamp(c.limits[i][0], c.limits[i][1])
                });
            }
        }
        best
    }
}
