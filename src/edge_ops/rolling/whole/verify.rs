//! Uniform a posteriori certification on the entire parameter rectangle.
use super::*;
use crate::{
    exact::outward::{bicubic, bisect_cubic, half_matrices, tensor_hull},
    tolerance::APPROX,
};
use std::sync::OnceLock;
type Patch = [X<B>; 16];
const S: usize = 15;
const DOMAIN: B = B(-0.125, 1.125);
struct Matrix {
    nodes: [f64; S],
    transform: Vec<[B; S]>,
}
fn matrix() -> Result<&'static Matrix> {
    static M: OnceLock<Result<Matrix>> = OnceLock::new();
    M.get_or_init(|| {
        // Cosine spacing controls intermediate growth only. The exact
        // abscissae are the rational values of the binary64 nodes.
        let nodes =
            from_fn(|i| ((std::f64::consts::PI * i as f64 / (S - 1) as f64).cos() + 1.) * 0.5);
        Ok(Matrix {
            nodes,
            transform: half_matrices(nodes)?,
        })
    })
    .as_ref()
    .map_err(|e| *e)
}

fn magnitude(g: B) -> f64 {
    g.1.sqrt().next_up()
}
fn speed(m: &Map<B>, i: usize) -> f64 {
    let t = m.tangent(i, [DOMAIN; 3]);
    magnitude(m.dot(t, t))
}

// For a quadratic map every secant is its midpoint derivative times
// the parameter increment. On each support bound ||J h||² - d·H[h,h]
// below by a positive definite form for every unit vector d.
fn clearance(m: &Map<B>, axis: usize) -> Result<()> {
    let t: [_; 3] = from_fn(|i| m.tangent(i, [DOMAIN; 3]));
    for i in 0..3 {
        let k = (axis + i) % 3;
        let v = t.map(|x| B::point(x[k].abs()));
        let margin =
            B::point(t[i][k].0.abs().min(t[i][k].1.abs())) - v[(i + 1) % 3] - v[(i + 2) % 3];
        let slope = B::point(m.metric[k].0.sqrt().next_down());
        if !margin.valid() || t[i][k].0 <= 0. && t[i][k].1 >= 0. || (margin * slope).0 <= 2. {
            return Err("unproved extended chart or opposite-wall clearance");
        }
    }
    for i in 1..=2 {
        let mut p = [DOMAIN; 3];
        p[3 - i] = B::point(0.);
        let t = [m.tangent(0, p), m.tangent(i, p)];
        let bound = |a: usize, b: usize| {
            let h = m.hess[a * i][b * i];
            m.dot(t[a], t[b]).widen(magnitude(m.dot(h, h)))
        };
        let (a, b, d) = (bound(0, 0), bound(0, 1), bound(1, 1));
        if !(a.0 > 0. && (a * d - b * b).0 > 0.) {
            return Err("unproved global rolling support clearance");
        }
    }
    Ok(())
}
struct Proof<'a> {
    model: &'a Map<B>,
    widths: X<f64>,
    residual: X<B>,
}
struct Box2 {
    net: Patch,
    domain: [[B; 2]; 2],
}
impl Proof<'_> {
    fn local(&self, b: &Box2) -> Result<f64> {
        let [u, z] = b.domain.map(|[a, b]| a.hull(b));
        let x: X<_> = from_fn(|i| {
            b.net
                .iter()
                .fold(b.net[0][i], |s, row| s.hull(row[i]))
                .widen(self.widths[i])
        });
        for a in [u + x[0], u + x[2], x[8], x[9]] {
            if a.0 < DOMAIN.0 || a.1 > DOMAIN.1 {
                return Err("rolling solution leaves extended source");
            }
        }
        if x[8].1 >= 1.
            || x[9].1 >= 1.
            || [x[1], x[3], x[7]].iter().any(|a| a.0 <= 0. || a.1 >= 1.)
            || self.model.inward(u, x).iter().any(|a| a.0 <= 0.)
        {
            return Err("unproved inward minor arc");
        }
        let (_, j) = self.model.jac(u, z, x);
        let inv = system::inverse(j.map(|r| r.map(B::mid)))?;
        let (mut rho, mut q) = (0f64, 0f64);
        for i in 0..N {
            let action =
                |col: X<B>| (0..N).fold(B::point(0.), |s, k| s + B::point(inv[i][k]) * col[k]);
            let mut defect = B::point(0.);
            for k in 0..N {
                let v = B::point(f64::from(i == k)) - action(from_fn(|h| j[h][k]));
                defect = defect + B::point(v.abs()) * B::point(self.widths[k]);
            }
            let r = action(self.residual);
            if !defect.valid() || !r.valid() {
                return Err("nonfinite rolling certificate");
            }
            rho = rho.max((r.abs() / self.widths[i]).next_up());
            q = q.max((defect.1 / self.widths[i]).next_up());
        }
        if q >= 1. {
            return Err("noncontracting full rolling system");
        }
        let ratio = (rho / (1. - q).next_down()).next_up();
        if ratio >= 1. {
            return Err("whole fillet needs a finer proposal");
        }
        Ok(ratio)
    }
    fn cover(&self, b: Box2, depth: usize) -> Result<f64> {
        let err = match self.local(&b) {
            Ok(x) => return Ok(x),
            Err(e) => e,
        };
        if depth == 0 {
            return Err(err);
        }
        let a = depth % 2;
        let [l, h] = b.domain[a];
        let m = (l + h) * B::point(0.5);
        let mut worst = 0f64;
        for (i, net) in bisect_cubic(&b.net, a).into_iter().enumerate() {
            let mut domain = b.domain;
            domain[a][1 - i] = m;
            let child = Box2 { net, domain };
            worst = worst.max(self.cover(child, depth - 1)?);
        }
        Ok(worst)
    }
}

// Degrees of the six contact and weight residuals are at most (12,12).
// The three denominator-cleared arc equations reach (12,14).
fn patch(
    m: &Map<B>,
    net: &Patch,
    uv: [usize; 2],
    spans: [usize; 2],
    widths: X<f64>,
) -> Result<f64> {
    let table = matrix()?;
    let at = |axis: usize, t: f64| {
        let den = spans[axis] as f64;
        let inv = den.recip();
        (B::point(uv[axis] as f64) + B::point(t)) * B(inv.next_down(), inv.next_up())
    };
    let samples = from_fn(|i| {
        from_fn(|j| {
            let (u, z) = (table.nodes[i], table.nodes[j]);
            let x = bicubic(net, B::point(u), B::point(z));
            m.equations(at(0, u), at(1, z), x)
        })
    });
    let residual = tensor_hull(&table.transform, &samples);
    let domain = from_fn(|k| [at(k, 0.), at(k, 1.)]);
    Proof {
        model: m,
        widths,
        residual,
    }
    .cover(Box2 { domain, net: *net }, 10)
}

pub(super) fn check(
    m: &Map<B>,
    nets: &[Net],
    spans: [usize; 2],
    radius: &Q,
    axis: usize,
) -> Result<Q> {
    clearance(m, axis)?;
    let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into());
    let budget = B::rational(&(&limit / radius)).0;
    let speeds: [_; 3] = from_fn(|i| speed(m, i));
    let mut widths = [0, 1, 0, 2, 3, 3, 3, 3, 1, 2].map(|i| {
        if i == 3 {
            budget
        } else {
            budget * 0.5 / speeds[i]
        }
    });
    // Use a narrower tube for the auxiliary contact and weight unknowns.
    for w in &mut widths[..8] {
        *w *= 0.125;
    }
    if widths.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err("invalid rolling error units");
    }
    let mut worst = 0f64;
    for (i, p) in nets.iter().enumerate() {
        let net = p.map(|row| row.map(B::point));
        let ratio = patch(m, &net, [i / spans[1], i % spans[1]], spans, widths)?;
        worst = worst.max(ratio);
    }
    let distance =
        B::point(speeds[1]) * B::point(widths[8]) + B::point(speeds[2]) * B::point(widths[9]);
    let bound = (distance * B::point(worst)).1;
    let error = Q::from_float(bound).ok_or("unbounded rolling error")? * radius;
    if error > limit {
        return Err("rolling fillet exceeds the physical distance budget");
    }
    Ok(error)
}
