//! Differentiate rational cubic charts along a path. Derivatives are
//! ordinary derivatives, including the acceleration of the input path.
use std::array::from_fn;
use std::ops::{Add, Div, Mul, Sub};

#[derive(Clone, Copy, Default, Debug)]
pub(crate) struct D(pub f64, pub f64, pub f64);
impl D {
    pub const ONE: Self = Self(1., 0., 0.);
    pub const ZERO: Self = Self(0., 0., 0.);
    pub fn finite(self) -> bool {
        self.0.is_finite() && self.1.is_finite() && self.2.is_finite()
    }
    pub fn sq(self) -> Self {
        self * self
    }
}
impl From<f64> for D {
    fn from(x: f64) -> Self {
        Self(x, 0., 0.)
    }
}
impl Add for D {
    type Output = Self;
    fn add(self, v: Self) -> Self {
        Self(self.0 + v.0, self.1 + v.1, self.2 + v.2)
    }
}
impl Sub for D {
    type Output = Self;
    fn sub(self, v: Self) -> Self {
        Self(self.0 - v.0, self.1 - v.1, self.2 - v.2)
    }
}
impl Mul for D {
    type Output = Self;
    fn mul(self, v: Self) -> Self {
        Self(
            self.0 * v.0,
            self.1 * v.0 + self.0 * v.1,
            self.2 * v.0 + 2. * self.1 * v.1 + self.0 * v.2,
        )
    }
}
impl Div for D {
    type Output = Self;
    fn div(self, v: Self) -> Self {
        let x = self.0 / v.0;
        let dx = (self.1 - x * v.1) / v.0;
        Self(x, dx, (self.2 - 2. * dx * v.1 - x * v.2) / v.0)
    }
}

pub(crate) type V = [D; 3];
pub(crate) type Net = [[f64; 4]];
fn cubic(t: D) -> [D; 4] {
    let u = D::ONE - t;
    [
        u.sq() * u,
        D::from(3.) * t * u.sq(),
        D::from(3.) * t.sq() * u,
        t.sq() * t,
    ]
}
fn add(h: &mut [D; 4], p: &[f64; 4], w: D) {
    for (a, b) in h.iter_mut().zip(p) {
        *a = *a + D::from(*b) * w;
    }
}
pub(crate) fn point(net: &Net, [s, r, z]: V) -> V {
    let w = cubic(z);
    let mut h = [D::ZERO; 4];
    let mut row = net.chunks_exact(4);
    let mut accumulate = |c: D| {
        for (p, t) in row.next().unwrap().iter().zip(w) {
            add(&mut h, p, c * t)
        }
    };
    if net.len() == 64 {
        for a in cubic(s) {
            for b in cubic(r) {
                accumulate(a * b)
            }
        }
    } else {
        // Triangular Bernstein order (3-i,i-j,j), 0 <= r <= s <= 1.
        let [u, v, t] = [D::ONE - s, s - r, r];
        let p = |x: D| [D::ONE, x, x.sq(), x.sq() * x];
        let fact = [1., 1., 2., 6.];
        for i in 0..4 {
            for j in 0..=i {
                let c = 6. / (fact[3 - i] * fact[i - j] * fact[j]);
                accumulate(D::from(c) * p(u)[3 - i] * p(v)[i - j] * p(t)[j]);
            }
        }
    }
    from_fn(|k| h[k] / h[3])
}

/// A bicubic trace and its first and second partials, themselves path jets.
pub(crate) fn surface(net: &Net, indices: &[usize; 16], uv: [D; 2]) -> (V, [V; 2], [[V; 2]; 2]) {
    let mut h = [[D::ZERO; 4]; 6];
    let [s, t] = uv.map(cubic);
    let [ds, dt] = uv.map(|x| {
        let u = D::ONE - x;
        let [a, b, c] = [u.sq(), D::from(2.) * u * x, x.sq()];
        [D::ZERO - a, a - b, b - c, c].map(|v| D::from(3.) * v)
    });
    let [dds, ddt] = uv.map(|x| {
        let u = D::ONE - x;
        [u, x - u - u, u - x - x, x].map(|v| D::from(6.) * v)
    });
    for i in 0..4 {
        for j in 0..4 {
            let p = &net[indices[4 * i + j]];
            add(&mut h[0], p, s[i] * t[j]);
            add(&mut h[1], p, ds[i] * t[j]);
            add(&mut h[2], p, s[i] * dt[j]);
            add(&mut h[3], p, dds[i] * t[j]);
            add(&mut h[4], p, ds[i] * dt[j]);
            add(&mut h[5], p, s[i] * ddt[j]);
        }
    }
    let x: V = from_fn(|k| h[0][k] / h[0][3]);
    let j: [V; 2] = from_fn(|i| from_fn(|k| (h[1 + i][k] - x[k] * h[1 + i][3]) / h[0][3]));
    let second = from_fn(|a| {
        from_fn(|b| {
            from_fn(|k| {
                let p = h[3 + a + b];
                (p[k] - x[k] * p[3] - j[a][k] * h[b + 1][3] - j[b][k] * h[a + 1][3]) / h[0][3]
            })
        })
    });
    (x, j, second)
}
