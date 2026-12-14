//! Test-only compatible normal derivative lifts with a common transverse axis.
use super::super::{index, Result, Space, Vector};

#[derive(Clone, Copy)]
struct Rail {
    a: usize,
    high: bool,
    // X_b = X_a / P(t) + Q(t) X_t in inward coordinates.
    p: [f64; 4],
    q: [f64; 2],
}

pub(crate) struct Network {
    b: usize,
    high: bool,
    edges: Vec<Rail>,
}

pub(super) fn install(space: &mut Space) -> Result<()> {
    let Some(path) = std::env::var_os("SCT_NETWORK") else {
        return Ok(());
    };
    for line in std::fs::read_to_string(path).unwrap().lines() {
        let mut it = line.split_whitespace();
        let id = it.next().unwrap().parse::<usize>().unwrap();
        let c = &mut space.cells[id];
        if c.network.is_some() || c.lifting.is_some() || !(1..=2).contains(&c.rails.len()) {
            return Err("invalid network");
        }
        let (b, high) = c.rails[0][1];
        let mut edges = Vec::new();
        for &[(a, ha), end] in &c.rails {
            if end != (b, high) || edges.iter().any(|e: &Rail| e.a == a) {
                return Err("incompatible axes");
            }
            let mut read = || it.next().unwrap().parse::<f64>().unwrap();
            let p = std::array::from_fn(|_| read());
            let q = std::array::from_fn(|_| read());
            edges.push(Rail { a, high: ha, p, q });
        }
        if it.next().is_some() {
            return Err("extra coefficients");
        }
        for (i, w) in c.shaft_weights.as_ref().unwrap().iter().enumerate() {
            let k = index(i)[b];
            let j = if high { k } else { 2 - k };
            if super::Ratio::new((4 + j * j) as i128, 4)? != *w {
                return Err("network requires oriented rational layer");
            }
        }
        c.network = Some(Network { b, high, edges });
    }
    Ok(())
}

#[derive(Clone, Copy, Default)]
struct Trace {
    value: f64,
    grad: Vector,
}
impl Network {
    fn trace(&self, r: Rail, x: Vector) -> [Trace; 27] {
        let t_axis = 3 - r.a - self.b;
        let t = x[t_axis];
        let [c, d, e, f] = r.p;
        let p = c + t * (d + t * (e + t * f));
        let dp = d + t * (2. * e + 3. * t * f);
        let q = r.q[0] + t * r.q[1];
        let l = [
            (1. - t) * (1. - 2. * t),
            4. * t * (1. - t),
            t * (2. * t - 1.),
        ];
        let dl = [4. * t - 3., 4. - 8. * t, 4. * t - 1.];
        std::array::from_fn(|n| {
            let at = index(n);
            let i = at[t_axis];
            let j = if r.high { 2 - at[r.a] } else { at[r.a] };
            let k = if self.high {
                2 - at[self.b]
            } else {
                at[self.b]
            };
            let da = if k == 0 { [-3., 4., -1.][j] } else { 0. };
            let db = if j == 0 { [-2., 2.5, -0.5][k] } else { 0. };
            let dt = if j == 0 && k == 0 { 1. } else { 0. };
            let mut grad = [0.; 3];
            grad[t_axis] = dl[i] * (da / p - db) - l[i] * da * dp / (p * p)
                + dt * (r.q[1] * dl[i] + q * [4., -8., 4.][i]);
            Trace {
                value: l[i] * (da / p - db) + q * dt * dl[i],
                grad,
            }
        })
    }

    pub(crate) fn apply(&self, x: Vector, values: &mut [f64], grad: &mut [Vector]) {
        let mut total = [Trace::default(); 27];
        for (i, &edge) in self.edges.iter().enumerate() {
            let s = if edge.high { -1. } else { 1. };
            let a = if edge.high { 1. - x[edge.a] } else { x[edge.a] };
            let w = (1. - a).powi(2);
            let line = self.trace(edge, x);
            // Extend the second residual minus the first extension at their corner.
            let shared = if i == 1 {
                let prev = self.edges[0];
                let mut point = x;
                point[edge.a] = if edge.high { 1. } else { 0. };
                let corner = self.trace(prev, point);
                let dist = if prev.high { x[prev.a] } else { 1. - x[prev.a] };
                Some((corner, prev, dist))
            } else {
                None
            };
            for n in 0..27 {
                let mut term = line[n];
                if let Some((corner, prev, dist)) = &shared {
                    term.value -= corner[n].value * dist * dist;
                    term.grad[prev.a] -=
                        corner[n].value * 2. * dist * if prev.high { 1. } else { -1. };
                }
                total[n].value += w * term.value;
                for j in 0..3 {
                    total[n].grad[j] += w * term.grad[j];
                }
                total[n].grad[edge.a] -= 2. * s * (1. - a) * term.value;
            }
        }
        let b = if self.high { 1. - x[self.b] } else { x[self.b] };
        let h = b * (1. - 2. * b) * (1. - b).powi(2);
        let dh = ((1. - 4. * b) * (1. - b).powi(2) - 2. * b * (1. - 2. * b) * (1. - b))
            * if self.high { -1. } else { 1. };
        for n in 0..27 {
            values[n] += h * total[n].value;
            for j in 0..3 {
                grad[n][j] += h * total[n].grad[j];
            }
            grad[n][self.b] += dh * total[n].value;
        }
    }
}
