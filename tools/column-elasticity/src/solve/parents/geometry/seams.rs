//! Recover only isoparametric boundary stations. Host topology supplies each
//! connected seam; inverse mapping never decides which CAD face owns it.
use super::*;
use solidcraft_trivariate::constraint_system::Ratio;

impl Cell {
    fn surface_box(&self, r: &BoundaryRegion) -> Option<[[f64; 2]; 3]> {
        let mut b = self.limits;
        let side = usize::from(r.upper);
        if b[r.axis][side] != side as f64 {
            return None;
        }
        b[r.axis] = [side as f64; 2];
        for (i, u) in tangent_axes(r.axis).into_iter().enumerate() {
            let [lo, hi] = r.domain[i].map(|x| real(&q(x)));
            b[u] = [b[u][0].max(lo), b[u][1].min(hi)];
            if b[u][0] >= b[u][1] {
                return None;
            }
        }
        Some(b)
    }

    /// The two-dimensional pullback stays usable at a contact rail
    /// where the inverse of the three-dimensional map need not exist.
    fn project(
        &self,
        k: &[Vec<f64>; 3],
        b: [[f64; 2]; 3],
        axes: [usize; 2],
        target: Vector,
        reach: f64,
    ) -> Option<(f64, [f64; 2])> {
        if (0..3)
            .any(|i| target[i] < self.bounds[i][0] - reach || target[i] > self.bounds[i][1] + reach)
        {
            return None;
        }
        let mut uv = b.map(|[lo, hi]| (lo + hi) * 0.5);
        let mut best = None;
        let mut error = f64::INFINITY;
        for _ in 0..24 {
            let s = self
                .span
                .map(std::array::from_fn(|i| {
                    basis(&k[i], self.span.degrees[i], self.span.start[i], uv[i])
                }))
                .ok()?;
            let residual = std::array::from_fn(|i| target[i] - s.x[i]);
            let d = dot(residual, residual);
            if !(d < error) {
                break;
            }
            error = d;
            if d <= reach * reach {
                best = Some((d, axes.map(|a| uv[a])));
                if d == 0. {
                    break;
                }
            }
            let [du, dv] = axes.map(|i| s.jac[i]);
            let n = cross(du, dv);
            let scale = dot(n, n);
            if !(scale > 0.) {
                break;
            }
            for (a, dual) in axes.into_iter().zip([cross(dv, n), cross(n, du)]) {
                uv[a] = (uv[a] + dot(residual, dual) / scale).clamp(b[a][0], b[a][1]);
            }
        }
        best
    }
}

impl Geometry {
    /// Propose a station for a connected CAD seam in a named region's
    /// parameter square. Require distinct witnesses and exactly one
    /// constant tangent coordinate. The caller must still check orientation
    /// and the integrals of the resulting windows against each named face.
    pub fn seam_station(
        &self,
        parent: usize,
        r: &BoundaryRegion,
        points: &[Vector],
        reach: f64,
    ) -> Option<(usize, Ratio)> {
        if r.axis >= 3
            || !(reach.is_finite() && reach > 0.)
            || points.len() < 2
            || !points.iter().flatten().all(|v| v.is_finite())
        {
            return None;
        }
        let axes = tangent_axes(r.axis);
        let k = self.knots.get(parent)?;
        let cells = self
            .cells
            .iter()
            .filter(|c| c.parent == parent)
            .filter_map(|c| Some((c, c.surface_box(r)?)))
            .collect::<Vec<_>>();
        let mut range = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for &x in points {
            let Some((_, u)) = cells
                .iter()
                .filter_map(|(c, b)| c.project(k, *b, axes, x, reach))
                .min_by(|a, b| a.0.total_cmp(&b.0))
            else {
                continue;
            };
            for i in 0..2 {
                range[i][0] = range[i][0].min(u[i]);
                range[i][1] = range[i][1].max(u[i]);
            }
        }
        let roundoff = f64::EPSILON.sqrt();
        let dim = match range.map(|[a, b]| a <= b && b - a <= roundoff) {
            [true, false] => 0,
            [false, true] => 1,
            _ => return None,
        };
        let [lo, hi] = r.domain[dim].map(|x| real(&q(x)));
        let x = (range[dim][0] + range[dim][1]) * 0.5;
        if x - lo <= roundoff || hi - x <= roundoff {
            return None;
        }
        let d = 1i128 << 48;
        let station = Ratio::new((x * d as f64).round() as i128, d).ok()?;
        Some((dim, station))
    }
}
