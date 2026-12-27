//! Exact clipping in the parameter domain. Integrate both ds and n ds
//! on the active cubic trace, then tensor with each intersecting height span.
use super::*;

pub struct Wall {
    pub operation: Option<String>,
    pub area: f64,
    pub centre: [f64; 3],
    pub vector_area: [f64; 3],
    /// Interior witnesses and outward normals for the host identity check.
    pub samples: Vec<([f64; 3], [f64; 3])>,
    pub(crate) z: [Q; 2],
    pub(crate) line: BTreeMap<usize, [f64; 3]>,
    pub(crate) aligned: bool,
}

impl Wall {
    pub(super) fn integrate(
        patch: &cubic::Patch,
        operation: Option<String>,
        axis: usize,
        upper: bool,
        span: [f64; 2],
        z: [Q; 2],
    ) -> Result<Self> {
        let [lo, hi] = span;
        let edge = usize::from(upper);
        let side = 2 * axis + edge;
        let height = real(&(&z[1] - &z[0]));
        let mid = real(&z[0]) + height / 2.;
        let mut line = BTreeMap::<usize, [f64; 3]>::new();
        let mut aligned = true;
        for (domain, ids) in patch.trace_ids(side) {
            if domain[0] >= hi || domain[1] <= lo {
                continue;
            }
            aligned &= domain[0] >= lo && domain[1] <= hi;
            for id in ids {
                line.insert(id, [0.; 3]);
            }
        }
        let eval = |t| {
            let mut uv = [0.; 2];
            uv[axis] = edge as f64;
            uv[1 - axis] = t;
            let sample = patch.sample(uv)?;
            let [x, y] = sample.tangent[1 - axis];
            let sign = if upper == (axis == 0) { 1. } else { -1. };
            let speed = x.hypot(y);
            if !(speed > 0. && speed.is_finite()) {
                return Err("invalid wall tangent".into());
            }
            Ok::<_, Box<dyn std::error::Error>>((sample, [speed, sign * y, -sign * x]))
        };
        let mut samples = vec![];
        for fraction in [0.125, 0.5, 0.875] {
            let (s, [ds, nx, ny]) = eval(lo + fraction * (hi - lo))?;
            samples.push(([s.xy[0], s.xy[1], mid], [nx / ds, ny / ds, 0.]));
        }
        let mut integral = [0.; 5];
        let rule = solidcraft_trivariate::elasticity::gauss(12)?;
        for range in patch.cuts[1 - axis].windows(2) {
            let (a, b) = (lo.max(range[0]), hi.min(range[1]));
            if b <= a {
                continue;
            }
            for &(t, w) in &rule {
                let (s, g) = eval(a + t * (b - a))?;
                let q = g.map(|v| v * w * (b - a));
                for d in 0..3 {
                    integral[d] += q[d];
                }
                for d in 0..2 {
                    integral[3 + d] += q[0] * s.xy[d];
                }
                for (&id, n) in patch.ids.iter().zip(s.basis) {
                    if let Some(v) = line.get_mut(&id) {
                        for d in 0..3 {
                            v[d] += q[d] * n[2];
                        }
                    }
                }
            }
        }
        let [ds, nx, ny, x, y] = integral;
        if !(ds > 0. && height > 0.) || line.is_empty() {
            return Err("empty wall region".into());
        }
        Ok(Self {
            operation,
            area: ds * height,
            centre: [x / ds, y / ds, mid],
            vector_area: [nx * height, ny * height, 0.],
            samples,
            z,
            line,
            aligned,
        })
    }
}
